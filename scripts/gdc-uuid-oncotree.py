#!/usr/bin/env python3

import sys
import json
import requests
import pandas as pd

# Step 1: GDC file -> case + diagnosis
file_ids = pd.read_csv(sys.argv[1], sep="\t")["id"].tolist()

FIELDS = ",".join([
    "file_id", "file_name",
    "cases.case_id", "cases.submitter_id",
    "cases.disease_type", "cases.primary_site",
    "cases.diagnoses.primary_diagnosis",
    "cases.diagnoses.tissue_or_organ_of_origin",
    "analysis.workflow_type", "data_type", "experimental_strategy", "access",
])

rows = []
for i in range(0, len(file_ids), 500):
    hits = requests.post("https://api.gdc.cancer.gov/files", json={
        "filters": {"op": "in", "content": {"field": "file_id", "value": file_ids[i:i+500]}},
        "fields": FIELDS, "format": "json", "size": 500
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
            })

df = pd.DataFrame(rows)

# Step 2: load local OncoTree JSON and map
# fetch with curl "https://oncotree.mskcc.org/api/tumorTypes" -o oncotree.json
oncotree = json.load(open(sys.argv[3]))
oncotree_map = {t["name"].lower(): t["code"] for t in oncotree}

df["oncotree_code"] = df["disease_type"].str.lower().map(oncotree_map)

df.to_csv(sys.argv[2], index=False)
