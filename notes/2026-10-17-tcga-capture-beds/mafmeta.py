"""Per-MAF metadata for TCGA's open masked MAFs: tumour/normal aliquots, whether
the tumour sample is in MC3, the case's capture design, and the matching
protected (controlled) MAF.

Usage (from the repository root):

    uv run --extra test python notes/2026-10-17-tcga-capture-beds/mafmeta.py \
        mc3.v0.2.8.PUBLIC.maf.gz prepared/metadata/capture_kits.TCGA.csv \
        prepared/metadata/capture_kits_by_maf.TCGA.csv > maf_master.tsv

A MAF is "in MC3" when its tumour sample (barcode to the sample vial, e.g.
TCGA-XX-XXXX-01A) appears among MC3's public tumours.  The protected MAF is the
"Aggregated Somatic Mutation" file of the same workflow with the same aliquot pair.
"""

import gzip
import sys

import pandas as pd
import requests

FILES = "https://api.gdc.cancer.gov/files"
TCGA = {"op": "=", "content": {"field": "cases.project.program.name", "value": "TCGA"}}
ENSEMBLE = "Aliquot Ensemble Somatic Variant Merging and Masking"


def hits(data_type: str, extra: list, fields: str) -> list[dict]:
    f = {"op": "and", "content": [TCGA, {"op": "=", "content": {"field": "data_type", "value": data_type}},
                                  *extra]}
    return requests.post(FILES, json={"filters": f, "fields": fields, "size": 20000},
                         timeout=600).json()["data"]["hits"]


def pair(h: dict) -> str:
    return ";".join(sorted(e["entity_submitter_id"] for e in h.get("associated_entities", [])))


mc3_maf, kits_csv, by_maf_csv = sys.argv[1:4]
with gzip.open(mc3_maf, "rt") as f:
    next(f)
    mc3 = {ln.split("\t", 16)[15][:16] for ln in f}
rows = []
for h in hits("Masked Somatic Mutation",
              [{"op": "=", "content": {"field": "access", "value": "open"}}],
              "file_id,cases.project.project_id,associated_entities.entity_submitter_id"):
    bcs = [e["entity_submitter_id"] for e in h.get("associated_entities", [])]
    tumor = ";".join(b for b in bcs if b.split("-")[3][:2] < "10")
    rows.append({"file_id": h["file_id"], "project": h["cases"][0]["project"]["project_id"],
                 "tumor": tumor, "normal": ";".join(b for b in bcs if b.split("-")[3][:2] >= "10"),
                 "pair": pair(h)})
o = pd.DataFrame(rows)
o["in_mc3"] = o.tumor.str[:16].isin(mc3)
o["center"] = o.tumor.str.split("-").str[6]
prot = pd.DataFrame([{"protected_file_id": h["file_id"], "protected_file_name": h["file_name"],
                      "protected_size": h["file_size"], "pair": pair(h)}
                     for h in hits("Aggregated Somatic Mutation",
                                   [{"op": "=", "content": {"field": "analysis.workflow_type", "value": ENSEMBLE}}],
                                   "file_id,file_name,file_size,associated_entities.entity_submitter_id")])
by_maf = pd.read_csv(by_maf_csv)[["file_id", "submitter_id", "designs", "excluded"]]
kits = pd.read_csv(kits_csv)[["submitter_id", "kit_safe_name"]]
o = o.merge(by_maf, on="file_id", how="left").merge(kits, on="submitter_id", how="left")
o = o.merge(prot, on="pair", how="left")
print(f"{len(o)} open MAFs, {o.in_mc3.sum()} in MC3, {o.protected_file_id.notna().sum()} with a protected MAF",
      file=sys.stderr)
o.to_csv(sys.stdout, sep="\t", index=False)
