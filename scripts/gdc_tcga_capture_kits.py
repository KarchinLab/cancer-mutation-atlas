#!/usr/bin/env python3
"""
Query GDC API for WXS capture kit assignments for TCGA cases.

Capture kit metadata is attached to the source BAM files (Aligned Reads),
not the derived MAF files.  This script looks up WXS Aligned Reads for each
case in the TCGA metadata and extracts target_capture_kit_name from their
read groups.

Usage:
    uv run scripts/gdc_tcga_capture_kits.py <metadata.TCGA.txt> <output.csv>

Input:  metadata CSV produced by gdc-uuid-oncotree.py (must have submitter_id)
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
BAM_PAGE_SIZE = 5000  # generous upper bound on BAMs returned per case batch

FIELDS = ",".join([
    "cases.submitter_id",
    "analysis.metadata.read_groups.target_capture_kit_name",
    "analysis.metadata.read_groups.target_capture_kit_target_region",
])


def _safe_name(kit_name: str) -> str:
    """Convert a capture kit name to a filesystem-safe identifier."""
    s = kit_name.lower()
    s = re.sub(r"[^a-z0-9]+", "_", s)
    s = s.strip("_")
    return s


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
                "fields": FIELDS,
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
    meta_path = sys.argv[1]
    output_path = sys.argv[2]

    meta = pd.read_csv(meta_path)
    case_ids = meta["submitter_id"].dropna().unique().tolist()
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
