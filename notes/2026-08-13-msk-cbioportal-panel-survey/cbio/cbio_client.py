"""
Minimal, dependency-light client for the public cBioPortal REST API.

Docs / interactive schema: https://www.cbioportal.org/api/swagger-ui/index.html

This wraps just the endpoints this project needs, with:
  - retry/backoff on transient errors,
  - GET pagination handled transparently (cBioPortal's default page size is
    small; we page through with a large `pageSize` until a short page comes
    back),
  - POST "fetch" helpers for the bulk endpoints (clinical data, gene panel
    data) that need a request body.

Runs against the *real* cBioPortal API - it needs a normal, unrestricted
internet connection. It will NOT work from network-sandboxed environments
that block arbitrary outbound HTTPS (see README "Environment notes").
"""
from __future__ import annotations

import logging
import time
from collections.abc import Iterable
from typing import Any

import requests

logger = logging.getLogger("cbio_client")

DEFAULT_TIMEOUT = 60
PAGE_SIZE = 5000  # comfortably under cBioPortal's server-side max page size
MAX_RETRIES = 4
RETRY_BACKOFF_SEC = 2.0


class CBioPortalClient:
    def __init__(self, base_url: str = "https://www.cbioportal.org/api", polite_delay: float = 0.15):
        self.base_url = base_url.rstrip("/")
        self.session = requests.Session()
        self.session.headers.update({"Accept": "application/json"})
        # Small delay between requests so we don't hammer the public server.
        self.polite_delay = polite_delay

    # ------------------------------------------------------------------
    # low-level helpers
    # ------------------------------------------------------------------
    def _request(self, method: str, path: str, **kwargs) -> requests.Response:
        url = f"{self.base_url}{path}"
        last_exc = None
        for attempt in range(1, MAX_RETRIES + 1):
            try:
                resp = self.session.request(method, url, timeout=DEFAULT_TIMEOUT, **kwargs)
                if resp.status_code == 404:
                    resp.raise_for_status()  # let caller decide what to do with 404s
                if resp.status_code >= 500 or resp.status_code == 429:
                    raise requests.HTTPError(f"{resp.status_code} for {url}", response=resp)
                resp.raise_for_status()
                time.sleep(self.polite_delay)
                return resp
            except requests.HTTPError as e:
                if e.response is not None and e.response.status_code == 404:
                    raise
                last_exc = e
                wait = RETRY_BACKOFF_SEC * attempt
                logger.warning("Request failed (%s), retrying in %.1fs: %s", attempt, wait, e)
                time.sleep(wait)
            except requests.RequestException as e:
                last_exc = e
                wait = RETRY_BACKOFF_SEC * attempt
                logger.warning("Request error (%s), retrying in %.1fs: %s", attempt, wait, e)
                time.sleep(wait)
        raise RuntimeError(f"Giving up on {method} {url} after {MAX_RETRIES} attempts") from last_exc

    def get(self, path: str, params: dict | None = None) -> Any:
        return self._request("GET", path, params=params or {}).json()

    def post(self, path: str, body: Any, params: dict | None = None) -> Any:
        return self._request("POST", path, params=params or {}, json=body).json()

    def get_paginated(self, path: str, params: dict | None = None) -> list[dict]:
        """GET endpoints that return a JSON array, paged with pageSize/pageNumber."""
        params = dict(params or {})
        params.setdefault("pageSize", PAGE_SIZE)
        page = 0
        out: list[dict] = []
        while True:
            params["pageNumber"] = page
            batch = self.get(path, params=params)
            if not isinstance(batch, list):
                raise TypeError(f"Expected a list from {path}, got {type(batch)}")
            out.extend(batch)
            if len(batch) < params["pageSize"]:
                break
            page += 1
        return out

    # ------------------------------------------------------------------
    # study-level
    # ------------------------------------------------------------------
    def get_study(self, study_id: str) -> dict:
        return self.get(f"/studies/{study_id}")

    def get_clinical_attributes(self, study_id: str) -> list[dict]:
        return self.get_paginated(f"/studies/{study_id}/clinical-attributes")

    def get_samples(self, study_id: str) -> list[dict]:
        """Sample objects, including cBioPortal's normalized `sampleType`."""
        return self.get_paginated(f"/studies/{study_id}/samples")

    def get_sample_lists(self, study_id: str) -> list[dict]:
        return self.get_paginated(f"/studies/{study_id}/sample-lists", params={"projection": "SUMMARY"})

    def get_sample_list_detail(self, sample_list_id: str) -> dict:
        """Includes the full `sampleIds` array for this case list."""
        return self.get(f"/sample-lists/{sample_list_id}")

    def get_molecular_profiles(self, study_id: str) -> list[dict]:
        return self.get_paginated(f"/studies/{study_id}/molecular-profiles")

    # ------------------------------------------------------------------
    # bulk clinical data (POST /fetch)
    # ------------------------------------------------------------------
    def fetch_clinical_data(
        self,
        study_id: str,
        sample_ids: Iterable[str],
        attribute_ids: Iterable[str] | None = None,
        clinical_data_type: str = "SAMPLE",
    ) -> list[dict]:
        """
        POST /studies/{studyId}/clinical-data/fetch

        Body: ClinicalDataSingleStudyFilter {attributeIds, ids}
        `ids` = sample IDs (clinical_data_type=SAMPLE) or patient IDs
        (clinical_data_type=PATIENT).

        Returns one row per (sample/patient, attribute) - i.e. long format:
        [{"uniqueSampleKey", "uniquePatientKey", "sampleId", "patientId",
          "studyId", "clinicalAttributeId", "value"}, ...]
        """
        sample_ids = list(sample_ids)
        out: list[dict] = []
        # Chunk the `ids` list to keep individual request bodies reasonable.
        chunk = 2000
        for i in range(0, len(sample_ids), chunk):
            body = {"ids": sample_ids[i : i + chunk]}
            if attribute_ids:
                body["attributeIds"] = list(attribute_ids)
            out.extend(
                self.post(
                    f"/studies/{study_id}/clinical-data/fetch",
                    body=body,
                    params={"clinicalDataType": clinical_data_type, "projection": "SUMMARY"},
                )
            )
        return out

    # ------------------------------------------------------------------
    # gene panel assignment per sample (the authoritative source of
    # "which sequencing assay was this sample run on")
    # ------------------------------------------------------------------
    def fetch_gene_panel_data(self, molecular_profile_id: str, sample_ids: Iterable[str]) -> list[dict]:
        """
        POST /molecular-profiles/{molecularProfileId}/gene-panel-data/fetch

        Body: GenePanelDataFilter {sampleIds: [...]}

        Returns: [{"molecularProfileId", "sampleId", "patientId", "studyId",
                    "genePanelId" (str or None), "profiled" (bool)}, ...]
        `genePanelId` is None when the sample was profiled with no discrete
        panel restriction (i.e. WES/WGS rather than a targeted panel).
        """
        sample_ids = list(sample_ids)
        out: list[dict] = []
        chunk = 2000
        for i in range(0, len(sample_ids), chunk):
            body = {"sampleIds": sample_ids[i : i + chunk]}
            out.extend(
                self.post(f"/molecular-profiles/{molecular_profile_id}/gene-panel-data/fetch", body=body)
            )
        return out
