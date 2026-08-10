#!/usr/bin/env python3
"""
Query the GDC API for all open-access CPTAC ensemble masked somatic MAF
files and write a manifest suitable for gdc-client / gdc_parallel_download.sh.

CPTAC's GDC-harmonized WXS somatic calls go through the same "Aliquot
Ensemble Somatic Variant Merging and Masking" pipeline as TCGA, producing an
open-access, germline-masked MAF per case (data_type = Masked Somatic
Mutation).  A small Targeted Sequencing subset of the same data_type is
controlled-access and excluded by the `access=open` filter; restricting to
WXS achieves the same effect and is kept explicit for clarity.

This is a separate CMA study, CPTAC_open, from the existing (controlled-
access) CPTAC download set up via CPTAC_run.sh / gdc_manifest.CPTAC.txt --
kept side by side rather than replacing it.

Output columns (tab-separated): id, filename, md5, size, state

Usage:
    uv run --extra workflow scripts/gdc_cptac_open_maf_manifest.py [Manifests/gdc_manifest.CPTAC_open.txt]

Output defaults to stdout if no path is given.
"""

import sys

import requests

GDC_FILES_URL = "https://api.gdc.cancer.gov/files"
PAGE_SIZE = 500

FILTERS = {
    "op": "and",
    "content": [
        {"op": "=", "content": {"field": "cases.project.program.name", "value": "CPTAC"}},
        {"op": "=", "content": {"field": "data_category", "value": "Simple Nucleotide Variation"}},
        {"op": "=", "content": {"field": "data_type", "value": "Masked Somatic Mutation"}},
        {"op": "=", "content": {"field": "access", "value": "open"}},
        {"op": "=", "content": {"field": "experimental_strategy", "value": "WXS"}},
    ],
}

FIELDS = "file_id,file_name,md5sum,file_size,state"


def fetch_all_files():
    rows = []
    offset = 0
    total = None

    while True:
        resp = requests.post(
            GDC_FILES_URL,
            json={
                "filters": FILTERS,
                "fields": FIELDS,
                "format": "json",
                "size": PAGE_SIZE,
                "from": offset,
            },
            timeout=60,
        )
        resp.raise_for_status()
        data = resp.json()["data"]

        if total is None:
            total = data["pagination"]["total"]
            print(f"Total files: {total}", file=sys.stderr)

        hits = data["hits"]
        if not hits:
            break

        for h in hits:
            rows.append(
                {
                    "id": h["file_id"],
                    "filename": h["file_name"],
                    "md5": h.get("md5sum", ""),
                    "size": h.get("file_size", 0),
                    "state": h.get("state", ""),
                }
            )

        offset += len(hits)
        print(f"  fetched {offset}/{total}", file=sys.stderr)

        if offset >= total:
            break

    return rows


def main():
    out_path = sys.argv[1] if len(sys.argv) > 1 else None

    rows = fetch_all_files()

    header = "id\tfilename\tmd5\tsize\tstate"
    lines = [header] + [
        f"{r['id']}\t{r['filename']}\t{r['md5']}\t{r['size']}\t{r['state']}"
        for r in rows
    ]
    output = "\n".join(lines) + "\n"

    if out_path:
        with open(out_path, "w") as f:
            f.write(output)
        print(f"Wrote {len(rows)} files to {out_path}", file=sys.stderr)
    else:
        sys.stdout.write(output)


if __name__ == "__main__":
    main()
