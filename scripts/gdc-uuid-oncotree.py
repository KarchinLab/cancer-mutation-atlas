#!/usr/bin/env python3
# Usage: gdc-uuid-oncotree.py <manifest> <output.csv> [mapping.csv]
# mapping.csv columns: primary_diagnosis, primary_site, oncotree_code

import sys
import requests
import pandas as pd

manifest = pd.read_csv(sys.argv[1], sep=None, engine="python")
file_ids = manifest["file_id" if "file_id" in manifest.columns else "id"].tolist()

FILE_FIELDS = ",".join([
    "file_id", "file_name",
    "cases.case_id", "cases.submitter_id",
    "cases.disease_type", "cases.primary_site",
    "cases.diagnoses.primary_diagnosis",
    "cases.diagnoses.tissue_or_organ_of_origin",
    "cases.diagnoses.oncotree_id",
    "analysis.workflow_type", "data_type", "experimental_strategy", "access",
])

rows = []
for i in range(0, len(file_ids), 500):
    hits = requests.post("https://api.gdc.cancer.gov/files", json={
        "filters": {"op": "in", "content": {"field": "file_id", "value": file_ids[i:i+500]}},
        "fields": FILE_FIELDS, "format": "json", "size": 500
    }).json()["data"]["hits"]
    for h in hits:
        for c in h.get("cases", []):
            diag = c.get("diagnoses", [{}])[0]
            rows.append({
                "file_id": h["file_id"],
                "file_name": h["file_name"],
                "workflow_type": h.get("analysis", {}).get("workflow_type"),
                "data_type": h.get("data_type"),
                "experimental_strategy": h.get("experimental_strategy"),
                "access": h.get("access"),
                "case_id": c.get("case_id"),
                "submitter_id": c.get("submitter_id"),
                "disease_type": c.get("disease_type"),
                "primary_site": c.get("primary_site"),
                "primary_diagnosis": diag.get("primary_diagnosis"),
                "tissue_or_organ_of_origin": diag.get("tissue_or_organ_of_origin"),
                "oncotree_code": diag.get("oncotree_id"),
            })

df = pd.DataFrame(rows)
dropped = []

# Drop files with no case/diagnosis metadata in GDC
no_diag = df["primary_diagnosis"].isna() & df["primary_site"].isna()
if no_diag.any():
    print(f"WARNING: dropping {no_diag.sum()} file(s) with no diagnosis metadata in GDC", file=sys.stderr)
    dropped.append(df.loc[no_diag].assign(reason="no_diagnosis_metadata"))
    df = df[~no_diag]

# Drop files with no submitter_id (would produce anonymous samples downstream)
no_id = df["submitter_id"].isna()
if no_id.any():
    print(f"WARNING: dropping {no_id.sum()} file(s) with no submitter_id in GDC", file=sys.stderr)
    dropped.append(df.loc[no_id].assign(reason="no_submitter_id"))
    df = df[~no_id]

if len(sys.argv) > 4:
    log = pd.concat(dropped) if dropped else pd.DataFrame(columns=[*df.columns, "reason"])
    log.to_csv(sys.argv[4], index=False)

# Fallback 1: query GDC cases API for case_ids still missing oncotree_id
missing = df["oncotree_code"].isna()
if missing.any():
    case_ids = df.loc[missing, "case_id"].unique().tolist()
    case_oncotree = {}
    for i in range(0, len(case_ids), 500):
        for ch in requests.post("https://api.gdc.cancer.gov/cases", json={
            "filters": {"op": "in", "content": {"field": "case_id", "value": case_ids[i:i+500]}},
            "fields": "case_id,diagnoses.oncotree_id",
            "format": "json", "size": 500,
        }).json()["data"]["hits"]:
            ot = ch.get("diagnoses", [{}])[0].get("oncotree_id")
            if ot:
                case_oncotree[ch["case_id"]] = ot
    if case_oncotree:
        df.loc[missing, "oncotree_code"] = df.loc[missing, "case_id"].map(case_oncotree)

# Fallback 2: optional mapping CSV (primary_diagnosis, primary_site -> oncotree_code)
if len(sys.argv) > 3:
    lookup = (
        pd.read_csv(sys.argv[3])
        .set_index(["primary_diagnosis", "primary_site"])["oncotree_code"]
        .to_dict()
    )
    still_missing = df["oncotree_code"].isna()
    if still_missing.any():
        df.loc[still_missing, "oncotree_code"] = df.loc[still_missing].apply(
            lambda r: lookup.get((r["primary_diagnosis"], r["primary_site"])), axis=1
        )

df.to_csv(sys.argv[2], index=False)

# Fail if any sample is missing an oncotree code
unresolved = (
    df.loc[df["oncotree_code"].isna(), ["primary_diagnosis", "primary_site"]]
    .drop_duplicates()
)
if not unresolved.empty:
    print("ERROR: no oncotree_code found for:", file=sys.stderr)
    print(unresolved.to_string(index=False), file=sys.stderr)
    print(
        f"\nAdd these to a mapping CSV (primary_diagnosis,primary_site,oncotree_code)"
        f" and pass it as the third argument.",
        file=sys.stderr,
    )
    sys.exit(1)
