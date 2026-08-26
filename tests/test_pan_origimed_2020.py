"""Static checks for the human-approved pan_origimed_2020 OncoTree mapping."""

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MAPPING = ROOT / "workflow" / "oncotree_mapping.pan_origimed_2020.csv"
ONCOTREE = ROOT / "workflow" / "resources" / "oncotree.json"


def test_pan_origimed_mapping_is_complete_and_unambiguous():
    mapping = pd.read_csv(MAPPING, dtype=str)

    assert list(mapping.columns) == [
        "CANCER_TYPE",
        "CANCER_TYPE_DETAILED",
        "recommended_code",
    ]
    assert len(mapping) == 113
    assert not mapping.isna().any().any()
    assert not mapping.duplicated(["CANCER_TYPE", "CANCER_TYPE_DETAILED"]).any()


def test_pan_origimed_mapping_codes_exist_in_vendored_oncotree():
    mapping = pd.read_csv(MAPPING, dtype=str)
    valid_codes = {tumor_type["code"] for tumor_type in json.loads(ONCOTREE.read_text())}

    assert set(mapping["recommended_code"]) <= valid_codes
