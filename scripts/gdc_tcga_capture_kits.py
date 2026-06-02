#!/usr/bin/env python3
"""
Query GDC API for WXS capture kit assignments for TCGA cases.

Capture kit metadata is attached to the source BAM files (Aligned Reads),
not the derived MAF files.  This script looks up WXS Aligned Reads for each
case and extracts target_capture_kit_name from their read groups.

Usage:
    # From a GDC manifest (gdc_manifest.TCGA.txt) — standalone, no pipeline needed:
    uv run scripts/gdc_tcga_capture_kits.py Manifests/gdc_manifest.TCGA.txt output.csv

    # From metadata produced by gdc-uuid-oncotree.py (used by the Snakefile):
    uv run scripts/gdc_tcga_capture_kits.py prepared/metadata/metadata.TCGA.txt output.csv

Input:  Either a GDC manifest (tab-separated, must have an 'id' column) or a
        metadata CSV from gdc-uuid-oncotree.py (must have 'submitter_id').
        The manifest path is auto-detected by the presence of the 'id' column.
Output: CSV with columns: submitter_id, kit_name, kit_url, kit_safe_name

kit_safe_name is a filesystem-safe version of kit_name; the Snakefile expects
one hg38 BED file per kit at:
    data/TCGA_capture_kits/<kit_safe_name>.bed
"""

import re
import sys

import pandas as pd
import requests

GDC_FILES_URL = "https://api.gdc.cancer.gov/files"
CASE_BATCH = 500     # cases per API request
FILE_BATCH = 500     # file IDs per manifest-lookup request
BAM_PAGE_SIZE = 5000  # generous upper bound on BAMs returned per case batch

BAM_FIELDS = ",".join([
    "cases.submitter_id",
    "analysis.metadata.read_groups.target_capture_kit_name",
    "analysis.metadata.read_groups.target_capture_kit_target_region",
])

MAF_FIELDS = "file_id,cases.submitter_id"


def _safe_name(kit_name: str) -> str:
    """Convert a capture kit name to a filesystem-safe identifier."""
    s = kit_name.lower()
    s = re.sub(r"[^a-z0-9]+", "_", s)
    s = s.strip("_")
    return s


def fetch_submitter_ids(file_ids: list[str]) -> list[str]:
    """Resolve MAF file UUIDs → case submitter_ids via the GDC files API."""
    submitter_ids = []
    for i in range(0, len(file_ids), FILE_BATCH):
        batch = file_ids[i : i + FILE_BATCH]
        resp = requests.post(
            GDC_FILES_URL,
            json={
                "filters": {"op": "in", "content": {"field": "file_id", "value": batch}},
                "fields": MAF_FIELDS,
                "format": "json",
                "size": FILE_BATCH,
            },
            timeout=60,
        )
        resp.raise_for_status()
        for hit in resp.json()["data"]["hits"]:
            for case in hit.get("cases", []):
                sid = case.get("submitter_id")
                if sid:
                    submitter_ids.append(sid)
        print(
            f"  resolved {min(i + FILE_BATCH, len(file_ids))}/{len(file_ids)} file IDs",
            file=sys.stderr,
        )
    return list(dict.fromkeys(submitter_ids))  # deduplicate, preserve order


def fetch_kit_by_case(case_ids: list[str]) -> dict[str, tuple[str, str]]:
    """Return {submitter_id: (kit_name, kit_url)} for as many cases as GDC has data."""
    kit_by_case: dict[str, tuple[str, str]] = {}

    for i in range(0, len(case_ids), CASE_BATCH):
        batch = case_ids[i : i + CASE_BATCH]
        resp = requests.post(
            GDC_FILES_URL,
            json={
                "filters": {
                    "op": "and",
                    "content": [
                        {"op": "in", "content": {"field": "cases.submitter_id", "value": batch}},
                        {"op": "=", "content": {"field": "data_type", "value": "Aligned Reads"}},
                        {"op": "=", "content": {"field": "experimental_strategy", "value": "WXS"}},
                    ],
                },
                "fields": BAM_FIELDS,
                "format": "json",
                "size": BAM_PAGE_SIZE,
            },
            timeout=120,
        )
        resp.raise_for_status()

        for hit in resp.json()["data"]["hits"]:
            for case in hit.get("cases", []):
                sid = case.get("submitter_id")
                if not sid or sid in kit_by_case:
                    continue
                for rg in (
                    hit.get("analysis", {})
                    .get("metadata", {})
                    .get("read_groups", [])
                ):
                    name = rg.get("target_capture_kit_name")
                    url = rg.get("target_capture_kit_target_region") or ""
                    if name:
                        kit_by_case[sid] = (name, url)
                        break

        n_done = min(i + CASE_BATCH, len(case_ids))
        n_found = sum(1 for sid in batch if sid in kit_by_case)
        print(
            f"  {n_done}/{len(case_ids)} cases queried, {len(kit_by_case)} kits found so far",
            file=sys.stderr,
        )

    return kit_by_case


def main() -> None:
    input_path = sys.argv[1]
    output_path = sys.argv[2]

    df_in = pd.read_csv(input_path, sep=None, engine="python")

    if "submitter_id" in df_in.columns:
        # metadata CSV from gdc-uuid-oncotree.py
        case_ids = df_in["submitter_id"].dropna().unique().tolist()
        print(
            f"Input: metadata CSV — {len(case_ids)} unique cases",
            file=sys.stderr,
        )
    elif "id" in df_in.columns:
        # GDC manifest (tab-separated, 'id' column = file UUID)
        file_ids = df_in["id"].dropna().tolist()
        print(
            f"Input: GDC manifest — resolving {len(file_ids)} file IDs to case submitter_ids...",
            file=sys.stderr,
        )
        case_ids = fetch_submitter_ids(file_ids)
        print(f"  → {len(case_ids)} unique cases", file=sys.stderr)
    else:
        print(
            "ERROR: input file must have either a 'submitter_id' column (metadata CSV) "
            "or an 'id' column (GDC manifest).",
            file=sys.stderr,
        )
        sys.exit(1)

    print(f"Querying {len(case_ids)} TCGA cases for capture kit info...", file=sys.stderr)

    kit_by_case = fetch_kit_by_case(case_ids)

    rows = []
    for sid in case_ids:
        if sid in kit_by_case:
            name, url = kit_by_case[sid]
            safe = _safe_name(name)
        else:
            name = url = safe = None
        rows.append(
            {"submitter_id": sid, "kit_name": name, "kit_url": url, "kit_safe_name": safe}
        )

    df = pd.DataFrame(rows)
    df.to_csv(output_path, index=False)

    print(f"\nCapture kit summary ({len(df)} cases):", file=sys.stderr)
    counts = df["kit_name"].value_counts(dropna=False)
    for kit, count in counts.items():
        safe = _safe_name(str(kit)) if pd.notna(kit) else "N/A"
        sample_url = df.loc[df["kit_name"] == kit, "kit_url"].iloc[0] if pd.notna(kit) else ""
        print(f"  {count:5d}  {kit}", file=sys.stderr)
        print(f"         safe name : {safe}", file=sys.stderr)
        print(f"         ref URL   : {sample_url}", file=sys.stderr)

    null_count = df["kit_name"].isna().sum()
    if null_count:
        print(
            f"\nWARNING: {null_count} cases have no capture kit info in GDC — "
            "they will be assigned to panel 'unknown'.",
            file=sys.stderr,
        )

    print(f"\nBED files expected in data/TCGA_capture_kits/ (hg38):", file=sys.stderr)
    for safe in df["kit_safe_name"].dropna().unique():
        print(f"  {safe}.bed", file=sys.stderr)
    if null_count:
        print("  unknown.bed  (fallback for cases with no kit info)", file=sys.stderr)

    print(f"\nWrote {len(df)} rows to {output_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
