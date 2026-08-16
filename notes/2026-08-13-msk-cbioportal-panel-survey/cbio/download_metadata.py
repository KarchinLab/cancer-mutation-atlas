#!/usr/bin/env python3
"""
Step 1: download raw metadata for every study in config/studies.py into
metadata/<study_id>/.

For each study this pulls:
  - study.json                    study-level info (from /studies/{id})
  - clinical_attributes.csv       which clinical attributes this study has
  - samples.csv                   one row per sample incl. cBioPortal's
                                   normalized `sampleType`
  - sample_lists.csv              every case list defined for the study,
                                   with its category and (parsed) sample count
  - sequenced_sample_ids.txt      sample IDs in the "samples with mutation
                                   data" case list (step 1 of the analysis)
  - all_sample_ids.txt            sample IDs in the "all samples" case list
  - molecular_profiles.json       molecular profiles (used to find the
                                   mutation profile ID for gene-panel lookup)
  - clinical_data_sample_long.csv sample-level values for
                                   CLINICAL_ATTRS_OF_INTEREST (long format)
  - gene_panel_data.csv           per-sample gene panel assignment for every
                                   sequenced sample (authoritative sequencing
                                   assay/strategy source)

Also writes metadata/_download_manifest.csv summarizing what worked / failed
per study, and metadata/_studies_info.csv combining every study.json.

Usage (from this note's directory):
    uv run --extra test python -m cbio.download_metadata
"""
from __future__ import annotations

import csv
import json
import logging
import re
from pathlib import Path
from typing import Any

import requests

from cbio.cbio_client import CBioPortalClient
from cbio.config import BASE_URL, CLINICAL_ATTRS_OF_INTEREST, METADATA_DIR, STUDIES

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger("download_metadata")

SAMPLE_COUNT_RE = re.compile(r"\(([\d,]+)\s+samples?\)")


def write_csv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    fieldnames = fieldnames or sorted({k for r in rows for k in r})
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def parse_sample_count_from_description(description: str) -> int | None:
    m = SAMPLE_COUNT_RE.search(description or "")
    if not m:
        return None
    return int(m.group(1).replace(",", ""))


def pick_mutation_sample_list_id(sample_lists: list[dict], study_id: str) -> str | None:
    for sl in sample_lists:
        if sl.get("category") == "all_cases_with_mutation_data":
            return sl["sampleListId"]
    # fall back to the conventional naming
    guess = f"{study_id}_sequenced"
    if any(sl.get("sampleListId") == guess for sl in sample_lists):
        return guess
    return None


def pick_all_sample_list_id(sample_lists: list[dict], study_id: str) -> str | None:
    for sl in sample_lists:
        if sl.get("category") == "all_cases_in_study":
            return sl["sampleListId"]
    guess = f"{study_id}_all"
    if any(sl.get("sampleListId") == guess for sl in sample_lists):
        return guess
    return None


def download_study(client: CBioPortalClient, study_id: str) -> dict:
    """Returns a manifest row describing what succeeded for this study."""
    study_dir = METADATA_DIR / study_id
    study_dir.mkdir(parents=True, exist_ok=True)
    # Mixed value types: str for status/error, int for the various counts.
    manifest: dict[str, Any] = {"study_id": study_id, "status": "ok", "error": ""}

    # 1. study info -----------------------------------------------------
    try:
        study_info = client.get_study(study_id)
        (study_dir / "study.json").write_text(json.dumps(study_info, indent=2))
        manifest["study_name"] = study_info.get("name", "")
        manifest["all_sample_count_reported"] = study_info.get("allSampleCount")
    except requests.HTTPError as e:
        logger.error("[%s] study lookup failed: %s", study_id, e)
        manifest["status"] = "failed"
        manifest["error"] = f"study lookup: {e}"
        return manifest  # nothing else will work without this

    # 2. clinical attributes ---------------------------------------------
    try:
        attrs = client.get_clinical_attributes(study_id)
        write_csv(study_dir / "clinical_attributes.csv", attrs)
        available_attr_ids = {a["clinicalAttributeId"] for a in attrs if not a.get("patientAttribute")}
    except requests.HTTPError as e:
        logger.warning("[%s] clinical-attributes failed: %s", study_id, e)
        available_attr_ids = set()
        manifest["error"] += f" | clinical-attributes: {e}"

    # 3. samples (incl. normalized sampleType) ----------------------------
    try:
        samples = client.get_samples(study_id)
        write_csv(
            study_dir / "samples.csv",
            samples,
            fieldnames=["sampleId", "patientId", "sampleType", "studyId", "uniqueSampleKey", "uniquePatientKey"],
        )
        manifest["n_samples_downloaded"] = len(samples)
        sample_ids_all = [s["sampleId"] for s in samples]
    except requests.HTTPError as e:
        logger.error("[%s] samples failed: %s", study_id, e)
        manifest["status"] = "failed"
        manifest["error"] += f" | samples: {e}"
        return manifest

    # 4. sample (case) lists ----------------------------------------------
    sequenced_ids: list[str] = []
    try:
        sample_lists = client.get_sample_lists(study_id)
        for sl in sample_lists:
            sl["parsed_sample_count"] = parse_sample_count_from_description(sl.get("description", ""))
        write_csv(study_dir / "sample_lists.csv", sample_lists)

        mut_list_id = pick_mutation_sample_list_id(sample_lists, study_id)
        if mut_list_id:
            detail = client.get_sample_list_detail(mut_list_id)
            sequenced_ids = detail.get("sampleIds", [])
            (study_dir / "sequenced_sample_ids.txt").write_text("\n".join(sequenced_ids))
        manifest["n_samples_with_mutation_data"] = len(sequenced_ids)

        all_list_id = pick_all_sample_list_id(sample_lists, study_id)
        if all_list_id:
            detail = client.get_sample_list_detail(all_list_id)
            (study_dir / "all_sample_ids.txt").write_text("\n".join(detail.get("sampleIds", [])))
    except requests.HTTPError as e:
        logger.warning("[%s] sample-lists failed: %s", study_id, e)
        manifest["error"] += f" | sample-lists: {e}"

    # 5. molecular profiles (need the mutation profile ID) -----------------
    mutation_profile_id = None
    try:
        profiles = client.get_molecular_profiles(study_id)
        (study_dir / "molecular_profiles.json").write_text(json.dumps(profiles, indent=2))
        for p in profiles:
            if p.get("molecularAlterationType") == "MUTATION_EXTENDED":
                mutation_profile_id = p["molecularProfileId"]
                break
    except requests.HTTPError as e:
        logger.warning("[%s] molecular-profiles failed: %s", study_id, e)
        manifest["error"] += f" | molecular-profiles: {e}"

    # 6. sample-level clinical data of interest -----------------------------
    attrs_to_fetch = [a for a in CLINICAL_ATTRS_OF_INTEREST if a in available_attr_ids]
    manifest["clinical_attrs_available"] = ";".join(attrs_to_fetch)
    if attrs_to_fetch and sample_ids_all:
        try:
            clin_long = client.fetch_clinical_data(study_id, sample_ids_all, attribute_ids=attrs_to_fetch)
            write_csv(
                study_dir / "clinical_data_sample_long.csv",
                clin_long,
                fieldnames=["studyId", "sampleId", "patientId", "clinicalAttributeId", "value"],
            )
            manifest["n_clinical_data_rows"] = len(clin_long)
        except requests.HTTPError as e:
            logger.warning("[%s] clinical-data/fetch failed: %s", study_id, e)
            manifest["error"] += f" | clinical-data/fetch: {e}"

    # 7. gene panel assignment per sequenced sample -------------------------
    if mutation_profile_id and sequenced_ids:
        try:
            gpd = client.fetch_gene_panel_data(mutation_profile_id, sequenced_ids)
            write_csv(
                study_dir / "gene_panel_data.csv",
                gpd,
                fieldnames=["studyId", "molecularProfileId", "sampleId", "patientId", "genePanelId", "profiled"],
            )
            manifest["n_gene_panel_rows"] = len(gpd)
        except requests.HTTPError as e:
            logger.warning("[%s] gene-panel-data/fetch failed: %s", study_id, e)
            manifest["error"] += f" | gene-panel-data/fetch: {e}"
    else:
        manifest["error"] += " | gene-panel-data: skipped (no mutation profile or no sequenced samples)"

    return manifest


def main() -> None:
    METADATA_DIR.mkdir(parents=True, exist_ok=True)
    client = CBioPortalClient(BASE_URL)

    manifest_rows = []
    study_info_rows = []
    for study_id in STUDIES:
        logger.info("=== %s ===", study_id)
        row = download_study(client, study_id)
        manifest_rows.append(row)
        info_path = METADATA_DIR / study_id / "study.json"
        if info_path.exists():
            study_info_rows.append(json.loads(info_path.read_text()))

    write_csv(
        METADATA_DIR / "_download_manifest.csv",
        manifest_rows,
        fieldnames=[
            "study_id",
            "status",
            "study_name",
            "all_sample_count_reported",
            "n_samples_downloaded",
            "n_samples_with_mutation_data",
            "n_gene_panel_rows",
            "n_clinical_data_rows",
            "clinical_attrs_available",
            "error",
        ],
    )
    write_csv(METADATA_DIR / "_studies_info.csv", study_info_rows)
    logger.info("Done. Manifest written to %s", METADATA_DIR / "_download_manifest.csv")


if __name__ == "__main__":
    main()
