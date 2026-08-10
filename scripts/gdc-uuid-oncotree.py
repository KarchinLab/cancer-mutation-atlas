#!/usr/bin/env python3
"""
Resolve OncoTree codes for the cases behind a GDC manifest.

Usage:
    gdc-uuid-oncotree.py <manifest> <output.csv> \\
        [--mapping FILE]... [--dropped FILE]

Resolution order per case:
    1. GDC files API  diagnoses.oncotree_id
    2. GDC cases API  diagnoses.oncotree_id
    3. each --mapping FILE, in the order given, applied to whatever is still
       unresolved (so list authoritative sources first, fallbacks last)

Each --mapping CSV's schema is auto-detected from its columns:
    - submitter_id, oncotree_code
        per-case (e.g. the vendored cBioPortal TCGA codes)
    - project_id, oncotree_code
        project-level default (e.g. TCGA, where GDC has no per-case oncotree_id)
    - project_id, primary_diagnosis, oncotree_code
        project-level with per-diagnosis overrides: a row with a primary_diagnosis
        wins for that (project, diagnosis); a row with a blank primary_diagnosis is
        the project-level default. Diagnosis match is case-insensitive.
    - primary_diagnosis, primary_site, oncotree_code
        e.g. REBC
"""

import argparse
import sys
from typing import cast

import pandas as pd
import requests


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("manifest")
    p.add_argument("output")
    p.add_argument("--mapping", action="append", default=[],
                   help="mapping CSV (repeatable; applied in order to unresolved cases)")
    p.add_argument("--dropped", help="write dropped files (no metadata) to this CSV")
    return p.parse_args()


def fetch_metadata(file_ids):
    FILE_FIELDS = ",".join([
        "file_id", "file_name",
        "cases.case_id", "cases.submitter_id",
        "cases.project.project_id",
        "cases.disease_type", "cases.primary_site",
        "cases.diagnoses.primary_diagnosis",
        "cases.diagnoses.tissue_or_organ_of_origin",
        "cases.diagnoses.oncotree_id",
        "cases.samples.submitter_id", "cases.samples.sample_type",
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
                tumor_barcode, tumor_type = _tumor_sample(c)
                rows.append({
                    "file_id": h["file_id"],
                    "file_name": h["file_name"],
                    "workflow_type": h.get("analysis", {}).get("workflow_type"),
                    "data_type": h.get("data_type"),
                    "experimental_strategy": h.get("experimental_strategy"),
                    "access": h.get("access"),
                    "case_id": c.get("case_id"),
                    "submitter_id": c.get("submitter_id"),
                    "project_id": c.get("project", {}).get("project_id"),
                    "disease_type": c.get("disease_type"),
                    "primary_site": c.get("primary_site"),
                    "primary_diagnosis": diag.get("primary_diagnosis"),
                    "tissue_or_organ_of_origin": diag.get("tissue_or_organ_of_origin"),
                    "oncotree_code": diag.get("oncotree_id"),
                    "tumor_sample_barcode": tumor_barcode,
                    "tumor_sample_type": tumor_type,
                })
    return pd.DataFrame(rows)


def _tumor_sample(case):
    """Return (sample_barcode, sample_type) of the case's non-normal (tumor)
    sample for this file, or (None, None).  A masked-MAF file lists its tumor
    aliquot's sample plus the matched normal; we want the tumor one."""
    for s in case.get("samples", []):
        st = s.get("sample_type") or ""
        if "Normal" not in st:
            return s.get("submitter_id"), st
    return None, None


def apply_mapping(df, mask, mapping_path):
    """Fill df.loc[mask, 'oncotree_code'] from a mapping CSV (schema auto-detected)."""
    mapping = pd.read_csv(mapping_path)
    cols = set(mapping.columns)

    if "submitter_id" in cols:
        lookup = mapping.set_index("submitter_id")["oncotree_code"].to_dict()
        df.loc[mask, "oncotree_code"] = df.loc[mask, "submitter_id"].map(lookup)

    elif "project_id" in cols and "primary_diagnosis" in cols:
        # Two-tier: specific (project_id, primary_diagnosis) rows win; a row with a
        # blank primary_diagnosis is the project-level default.
        m = mapping.copy()
        m["primary_diagnosis"] = (
            m["primary_diagnosis"].fillna("").astype(str).str.strip().str.lower()
        )
        spec = m[cast(pd.Series, m["primary_diagnosis"] != "")]
        specific = {
            (project_id, diagnosis): code
            for project_id, diagnosis, code in zip(
                spec["project_id"], spec["primary_diagnosis"], spec["oncotree_code"]
            )
        }
        default = (
            m[cast(pd.Series, m["primary_diagnosis"] == "")]
            .set_index("project_id")["oncotree_code"].to_dict()
        )

        def resolve(row):
            diag = (str(row["primary_diagnosis"]).strip().lower()
                    if pd.notna(row["primary_diagnosis"]) else "")
            return specific.get((row["project_id"], diag)) or default.get(row["project_id"])

        df.loc[mask, "oncotree_code"] = df.loc[mask].apply(resolve, axis=1)

    elif "project_id" in cols:
        lookup = mapping.set_index("project_id")["oncotree_code"].to_dict()
        df.loc[mask, "oncotree_code"] = df.loc[mask, "project_id"].map(lookup)

    else:
        lookup = mapping.set_index(["primary_diagnosis", "primary_site"])["oncotree_code"].to_dict()
        df.loc[mask, "oncotree_code"] = df.loc[mask].apply(
            lambda r: lookup.get((r["primary_diagnosis"], r["primary_site"])), axis=1
        )


def main():
    args = parse_args()

    manifest = pd.read_csv(args.manifest, sep=None, engine="python")
    id_col = "file_id" if "file_id" in manifest.columns else "id"
    df = fetch_metadata(manifest[id_col].tolist())

    dropped = []

    # Drop files with no case/diagnosis metadata in GDC
    no_diag = cast(pd.Series, df["primary_diagnosis"].isna() & df["primary_site"].isna())
    if no_diag.any():
        print(f"WARNING: dropping {no_diag.sum()} file(s) with no diagnosis metadata in GDC", file=sys.stderr)
        dropped.append(df.loc[no_diag].assign(reason="no_diagnosis_metadata"))
        df = cast(pd.DataFrame, df[~no_diag])

    # Drop files with no submitter_id (would produce anonymous samples downstream)
    no_id = cast(pd.Series, df["submitter_id"].isna())
    if no_id.any():
        print(f"WARNING: dropping {no_id.sum()} file(s) with no submitter_id in GDC", file=sys.stderr)
        dropped.append(df.loc[no_id].assign(reason="no_submitter_id"))
        df = cast(pd.DataFrame, df[~no_id])

    if args.dropped:
        log = pd.concat(dropped) if dropped else pd.DataFrame(columns=[*df.columns, "reason"])
        log.to_csv(args.dropped, index=False)

    # Fallback 1: GDC cases API for case_ids still missing oncotree_id
    missing = cast(pd.Series, df["oncotree_code"].isna())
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

    # Fallback 2: each --mapping CSV in order, applied to remaining unresolved cases.
    for mapping_path in args.mapping:
        still_missing = cast(pd.Series, df["oncotree_code"].isna())
        if not still_missing.any():
            break
        apply_mapping(df, still_missing, mapping_path)

    df.to_csv(args.output, index=False)

    # Fail if any sample is still missing an oncotree code
    unresolved = (
        df.loc[cast(pd.Series, df["oncotree_code"].isna()),
               ["project_id", "primary_diagnosis", "primary_site"]]
        .drop_duplicates()
    )
    if not unresolved.empty:
        print("ERROR: no oncotree_code found for:", file=sys.stderr)
        print(unresolved.to_string(index=False), file=sys.stderr)
        print(
            "\nAdd these to a --mapping CSV. Supported schemas:"
            "\n  submitter_id,oncotree_code"
            "\n  project_id[,primary_diagnosis],oncotree_code"
            "\n  primary_diagnosis,primary_site,oncotree_code",
            file=sys.stderr,
        )
        sys.exit(1)


if __name__ == "__main__":
    main()
