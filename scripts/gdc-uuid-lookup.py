#!/usr/bin/env python3
import sys

import pandas as pd
import requests

file_ids = pd.read_csv(sys.argv[1], sep="\t")["id"].tolist()

FIELDS = ",".join([
    "file_id", "file_name",
    "cases.case_id", "cases.submitter_id",
    "analysis.workflow_type",
    "data_category", "data_type",
    "experimental_strategy", "access",
])

rows = [
    {"file_id": h["file_id"], "file_name": h["file_name"],
     "workflow_type": h.get("analysis", {}).get("workflow_type"),
     "data_category": h.get("data_category"),
     "data_type": h.get("data_type"),
     "experimental_strategy": h.get("experimental_strategy"),
     "access": h.get("access"),
     **c}
    for i in range(0, len(file_ids), 500)
    for h in requests.post("https://api.gdc.cancer.gov/files", json={
        "filters": {"op": "in", "content": {"field": "file_id", "value": file_ids[i:i+500]}},
        "fields": FIELDS,
        "format": "json", "size": 500
    }).json()["data"]["hits"]
    for c in h.get("cases", [])
]

pd.DataFrame(rows).to_csv(sys.argv[2], index=False)
