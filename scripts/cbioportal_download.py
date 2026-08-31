#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from cancer_mutation_atlas.cbioportal_prep import (
    mutation_record_to_maf_row,
    write_data_clinical_sample,
    write_data_mutations,
)

DEFAULT_API_BASE = "https://www.cbioportal.org/api"
UA = {"User-Agent": "Mozilla/5.0 AppleWebKit/537.36 Chrome/120 Safari/537.36"}
PAGE = 10000


def _get(api_base: str, path: str, **params) -> Any:
    r = requests.get(f"{api_base}{path}", params=params, headers=UA, timeout=120)
    r.raise_for_status()
    return r.json()


def _post(api_base: str, path: str, body: dict, **params) -> Any:
    r = requests.post(f"{api_base}{path}", params=params, json=body, headers=UA, timeout=300)
    r.raise_for_status()
    return r.json()


def discover_mutation_profile(api_base: str, study_id: str) -> str:
    profiles = _get(api_base, f"/studies/{study_id}/molecular-profiles")
    mutation_profiles = [
        p["molecularProfileId"] for p in profiles
        if p.get("molecularAlterationType") == "MUTATION_EXTENDED"
    ]
    if len(mutation_profiles) != 1:
        sys.exit(
            f"ERROR: expected exactly one MUTATION_EXTENDED molecular profile for "
            f"{study_id}, found {mutation_profiles}"
        )
    return mutation_profiles[0]


def discover_sample_list(
    api_base: str, study_id: str, category: str | None = None,
) -> str:
    lists = _get(api_base, f"/studies/{study_id}/sample-lists")
    by_category = {sl["category"]: sl["sampleListId"] for sl in lists}
    if category is not None:
        if category not in by_category:
            sys.exit(
                f"ERROR: sample-list category {category!r} is absent for {study_id} "
                f"(categories present: {sorted(by_category)})"
            )
        return by_category[category]
    for candidate in ("all_cases_in_study", "all_cases_with_mutation_data"):
        if candidate in by_category:
            return by_category[candidate]
    sys.exit(
        f"ERROR: no 'all samples' sample list found for {study_id} "
        f"(categories present: {sorted(by_category)})"
    )


def fetch_sample_list_ids(api_base: str, sample_list_id: str) -> list[str]:
    return _get(api_base, f"/sample-lists/{sample_list_id}/sample-ids")


def fetch_samples(api_base: str, study_id: str) -> list[dict]:
    rows: list[dict] = []
    page = 0
    while True:
        batch = _get(
            api_base, f"/studies/{study_id}/samples",
            pageSize=PAGE, pageNumber=page, projection="SUMMARY",
        )
        rows.extend({"sampleId": s["sampleId"], "patientId": s["patientId"]} for s in batch)
        if len(batch) < PAGE:
            break
        page += 1
    return rows


def fetch_sample_attribute(api_base: str, study_id: str, attribute_id: str) -> dict[str, str]:
    codes: dict[str, str] = {}
    page = 0
    while True:
        rows = _get(
            api_base, f"/studies/{study_id}/clinical-data",
            clinicalDataType="SAMPLE", attributeId=attribute_id,
            projection="SUMMARY", pageSize=PAGE, pageNumber=page,
        )
        for r in rows:
            value = (r.get("value") or "").strip()
            if value:
                codes[r["sampleId"]] = value
        if len(rows) < PAGE:
            break
        page += 1
    return codes


def fetch_mutations(api_base: str, profile_id: str, sample_list_id: str) -> list[dict]:
    return _post(
        api_base, f"/molecular-profiles/{profile_id}/mutations/fetch",
        {"sampleListId": sample_list_id}, projection="DETAILED",
    )


def fetch_gene_panel_data(
    api_base: str, profile_id: str, sample_ids: list[str], *, chunk_size: int = 2000,
) -> list[dict]:
    rows: list[dict] = []
    for start in range(0, len(sample_ids), chunk_size):
        rows.extend(_post(
            api_base,
            f"/molecular-profiles/{profile_id}/gene-panel-data/fetch",
            {"sampleIds": sample_ids[start:start + chunk_size]},
        ))
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("study_id", help="cBioPortal study id, e.g. prad_p1000")
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--api-base", default=DEFAULT_API_BASE)
    parser.add_argument("--manifest", type=Path, default=None)
    parser.add_argument(
        "--clinical-attribute", action="append", default=[], metavar="ID",
        help="additional SAMPLE clinical attribute to include (repeatable)",
    )
    parser.add_argument(
        "--sample-list-category", default=None, metavar="CATEGORY",
        help=(
            "restrict mutations and clinical rows to this cBioPortal sample-list "
            "category (for example all_cases_with_mutation_data); by default the "
            "usual all-cases preference is used"
        ),
    )
    parser.add_argument(
        "--require-gene-panel", default=None, metavar="PANEL_ID",
        help=(
            "keep only samples authoritatively assigned this genePanelId by the "
            "molecular profile's gene-panel-data endpoint; samples with no or a "
            "different assignment are explicitly excluded"
        ),
    )
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)

    print(f"[{args.study_id}] study info", file=sys.stderr)
    study = _get(args.api_base, f"/studies/{args.study_id}")

    print(f"[{args.study_id}] resolving molecular profile + sample list", file=sys.stderr)
    profile_id = discover_mutation_profile(args.api_base, args.study_id)
    sample_list_id = discover_sample_list(
        args.api_base, args.study_id, args.sample_list_category,
    )

    print(f"[{args.study_id}] fetching samples", file=sys.stderr)
    samples = fetch_samples(args.api_base, args.study_id)
    n_samples_before_selection = len(samples)
    selected_ids = {s["sampleId"] for s in samples}
    if args.sample_list_category is not None:
        selected_ids = set(fetch_sample_list_ids(args.api_base, sample_list_id))
        fetched_ids = {s["sampleId"] for s in samples}
        if missing := selected_ids - fetched_ids:
            sys.exit(
                f"ERROR: {len(missing)} sample(s) in {sample_list_id} were absent "
                "from the study sample endpoint"
            )
    n_samples_excluded_sample_list = sum(
        1 for sample in samples if sample["sampleId"] not in selected_ids
    )

    gene_panel_census: dict[str, int] = {}
    n_dropped_gene_panel = 0
    if args.require_gene_panel is not None:
        print(
            f"[{args.study_id}] fetching gene-panel assignments ({args.require_gene_panel})",
            file=sys.stderr,
        )
        panel_rows = fetch_gene_panel_data(
            args.api_base, profile_id, [s["sampleId"] for s in samples],
        )
        by_sample = {row["sampleId"]: row.get("genePanelId") for row in panel_rows}
        if len(by_sample) != len(panel_rows):
            sys.exit("ERROR: gene-panel-data returned duplicate sample assignments")
        for sample in samples:
            panel = by_sample.get(sample["sampleId"])
            label = panel or "<unassigned>"
            gene_panel_census[label] = gene_panel_census.get(label, 0) + 1
        keep_ids = {
            sample_id for sample_id, panel in by_sample.items()
            if panel == args.require_gene_panel
        }
        n_dropped_gene_panel = len(samples) - len(keep_ids)
        selected_ids &= keep_ids
        if not selected_ids:
            sys.exit(
                f"ERROR: no samples were assigned required panel {args.require_gene_panel!r}; "
                f"assignments returned: {gene_panel_census}"
            )
    samples = [s for s in samples if s["sampleId"] in selected_ids]

    print(f"[{args.study_id}] fetching ONCOTREE_CODE", file=sys.stderr)
    oncotree = fetch_sample_attribute(args.api_base, args.study_id, "ONCOTREE_CODE")
    n_no_oncotree = sum(1 for s in samples if s["sampleId"] not in oncotree)
    if n_no_oncotree:
        print(
            f"WARNING [{args.study_id}]: {n_no_oncotree}/{len(samples)} sample(s) have no "
            "ONCOTREE_CODE clinical attribute", file=sys.stderr,
        )

    print(f"[{args.study_id}] fetching mutations ({profile_id}, {sample_list_id})", file=sys.stderr)
    mutations = fetch_mutations(args.api_base, profile_id, sample_list_id)
    retained_sample_ids = {s["sampleId"] for s in samples}
    mutations = [m for m in mutations if m["sampleId"] in retained_sample_ids]

    build_census: dict[str, int] = {}
    maf_rows = []
    for m in mutations:
        build_census[m.get("ncbiBuild", "NA")] = build_census.get(m.get("ncbiBuild", "NA"), 0) + 1
        maf_rows.append(mutation_record_to_maf_row(m))

    extra_clinical = {}
    for attribute_id in args.clinical_attribute:
        print(f"[{args.study_id}] fetching {attribute_id}", file=sys.stderr)
        extra_clinical[attribute_id] = fetch_sample_attribute(
            args.api_base, args.study_id, attribute_id,
        )

    clinical_rows = []
    selected_sample_ids = retained_sample_ids
    for s in samples:
        row = {
            "SAMPLE_ID": s["sampleId"],
            "PATIENT_ID": s["patientId"],
            "ONCOTREE_CODE": oncotree.get(s["sampleId"], ""),
        }
        row.update({key: values.get(s["sampleId"], "") for key, values in extra_clinical.items()})
        clinical_rows.append(row)

    mutations_path = args.output_dir / "data_mutations.txt"
    clinical_path = args.output_dir / "data_clinical_sample.txt"
    write_data_mutations(maf_rows, mutations_path)
    write_data_clinical_sample(clinical_rows, clinical_path)

    manifest = {
        "generated_by": "scripts/cbioportal_download.py",
        "study_id": args.study_id,
        "api_base": args.api_base,
        "reference_genome": study.get("referenceGenome"),
        "molecular_profile_id": profile_id,
        "sample_list_id": sample_list_id,
        "sample_list_category": args.sample_list_category,
        "n_samples_before_selection": n_samples_before_selection,
        "n_samples_excluded_sample_list": n_samples_excluded_sample_list,
        "n_samples": len(samples),
        "required_gene_panel_id": args.require_gene_panel,
        "gene_panel_census": gene_panel_census,
        "n_samples_dropped_gene_panel": n_dropped_gene_panel,
        "n_samples_without_oncotree_code": n_no_oncotree,
        "additional_clinical_attributes": {
            key: {
                "n_present": len(selected_sample_ids & values.keys()),
                "n_missing": len(selected_sample_ids - values.keys()),
            }
            for key, values in extra_clinical.items()
        },
        "n_mutations": len(mutations),
        "ncbi_build_census": build_census,
        "fetched_at": datetime.now(timezone.utc).isoformat(),
    }
    manifest_path = args.manifest or (args.output_dir / "download_manifest.json")
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    print(
        f"[{args.study_id}] wrote {len(maf_rows)} mutation row(s), "
        f"{len(clinical_rows)} sample row(s) -> {args.output_dir}\n"
        f"  NCBI_Build census: {build_census}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
