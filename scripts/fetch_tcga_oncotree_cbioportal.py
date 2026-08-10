#!/usr/bin/env python3
"""
Fetch authoritative per-case OncoTree codes for TCGA from cBioPortal.

cBioPortal's TCGA PanCancer Atlas studies carry MSK-curated per-sample
ONCOTREE_CODE values keyed by TCGA barcode.  GDC does not populate
diagnoses.oncotree_id for TCGA, so this is the authoritative source.  Run this
on a networked host and vendor the output CSV so the workflow can run on
secure/air-gapped hosts (same pattern as workflow/resources/oncotree.json).

Output CSV columns: submitter_id, oncotree_code
  submitter_id = case-level TCGA barcode (e.g. TCGA-P7-A5NX), matching the
  submitter_id produced by gdc-uuid-oncotree.py.

Usage:
    uv run scripts/fetch_tcga_oncotree_cbioportal.py \\
        workflow/resources/tcga_oncotree_cbioportal.csv \\
        [workflow/resources/oncotree.json]   # optional, for code validation
"""

import csv
import sys
from collections import Counter, defaultdict

import requests

CBIO = "https://www.cbioportal.org/api"
UA = {"User-Agent": "Mozilla/5.0 AppleWebKit/537.36 Chrome/120 Safari/537.36"}
PAGE = 10000

# cBioPortal's PanCancer Atlas 2018 data was coded against an older OncoTree
# release; a few codes were renamed/retired in later versions.  Remap them to
# their current equivalents so the vendored CSV validates against the current
# oncotree.json.  Extend this if a future refresh flags more missing codes.
SUPERSEDED = {
    "GBM": "GB",       # renamed "Glioblastoma, IDH-Wildtype"
    "OAST": "LGGNOS",  # oligoastrocytoma retired (WHO 2016) -> Low-Grade Glioma, NOS
}


def tcga_pancan_studies():
    studies = requests.get(f"{CBIO}/studies", headers=UA, timeout=120).json()
    return sorted(
        s["studyId"] for s in studies
        if s["studyId"].endswith("_tcga_pan_can_atlas_2018")
    )


def fetch_study_codes(study_id):
    """Yield (patientId, oncotree_code) for one study."""
    page = 0
    while True:
        rows = requests.get(
            f"{CBIO}/studies/{study_id}/clinical-data",
            params={
                "clinicalDataType": "SAMPLE",
                "attributeId": "ONCOTREE_CODE",
                "projection": "SUMMARY",
                "pageSize": PAGE,
                "pageNumber": page,
            },
            headers=UA, timeout=120,
        ).json()
        if not rows:
            break
        for r in rows:
            code = (r.get("value") or "").strip()
            if code:
                yield r["patientId"], SUPERSEDED.get(code, code)
        if len(rows) < PAGE:
            break
        page += 1


def main():
    out_path = sys.argv[1]
    oncotree_path = sys.argv[2] if len(sys.argv) > 2 else None

    studies = tcga_pancan_studies()
    print(f"Fetching ONCOTREE_CODE from {len(studies)} TCGA PanCancer studies...",
          file=sys.stderr)

    by_patient = defaultdict(Counter)
    for sid in studies:
        n = 0
        for patient, code in fetch_study_codes(sid):
            by_patient[patient][code] += 1
            n += 1
        print(f"  {sid:40s} {n} samples", file=sys.stderr)

    # Resolve one code per patient (most common; deterministic tie-break).
    resolved = {}
    conflicts = []
    for patient, counts in by_patient.items():
        if len(counts) > 1:
            conflicts.append((patient, dict(counts)))
        code = min(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0]
        resolved[patient] = code

    rows = sorted(resolved.items())
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["submitter_id", "oncotree_code"])
        w.writerows(rows)

    print(f"\nWrote {len(rows)} case->oncotree rows to {out_path}", file=sys.stderr)
    print(f"Distinct OncoTree codes: {len(set(resolved.values()))}", file=sys.stderr)
    if conflicts:
        print(f"Per-patient code conflicts (resolved to most common): {len(conflicts)}",
              file=sys.stderr)
        for p, c in conflicts[:10]:
            print(f"  {p}: {c}", file=sys.stderr)

    # Optional: validate every code exists in the vendored OncoTree taxonomy.
    if oncotree_path:
        import json
        with open(oncotree_path) as fh:
            valid = {t["code"] for t in json.load(fh)}
        missing = sorted({c for c in resolved.values() if c not in valid})
        if missing:
            print(f"\nWARNING: {len(missing)} code(s) not in {oncotree_path}: {missing}",
                  file=sys.stderr)
            print("  (collation will drop samples with these codes — refresh "
                  "oncotree.json or remap)", file=sys.stderr)
        else:
            print(f"\nAll codes validated against {oncotree_path}.", file=sys.stderr)


if __name__ == "__main__":
    main()
