"""End-to-end test of scripts/genie_exclusion_audit.py on a synthetic GENIE run."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import cast

import pandas as pd
import pytest

from cancer_mutation_atlas.artifact_filter import compute_panel_bad_data_stats

_SPEC = importlib.util.spec_from_file_location(
    "genie_exclusion_audit",
    Path(__file__).resolve().parent.parent / "scripts" / "genie_exclusion_audit.py",
)
assert _SPEC and _SPEC.loader
gea = importlib.util.module_from_spec(_SPEC)
sys.modules["genie_exclusion_audit"] = gea
_SPEC.loader.exec_module(gea)

# chr1: ACGTACGT (1-based positions 1-8)
_FASTA_BODY = ">chr1\nACGTACGT\n"
_FAI_BODY = "chr1\t8\t6\t8\t9\n"

_MAF_COLS = ["Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2",
             "Tumor_Sample_Barcode", "t_alt_count", "t_ref_count", "t_depth"]

# Panels: P1 kept, P2 dropped.  Samples S1/S2 on P1, S3 on P2.
_MAF_ROWS = [
    ("1", "1", "A", "G", "S1", "5", "5", "10"),     # clean
    ("1", "3", "A", "C", "S1", "5", "5", "10"),     # hg19 ref mismatch (genome G)
    ("1", "1", "T", "C", "S1", "12", "0", "10"),    # revcomp + alt > depth
    ("1", "2", "C", "T", "S2", "5", "3", "10"),     # depth gap 0.2
    ("1", "4", "T", "A", "S2", "5", "5", "10"),     # clean; site-blacklisted
    ("1", "5", "A", "-", "S2", "4", "4", "10"),     # deletion, depth gap 0.2
    ("1", "1", "A", "G", "S3", "-1", "11", "10"),   # negative count; panel dropped
]


def _write(path: Path, df: pd.DataFrame) -> Path:
    df.to_csv(path, sep="\t", index=False)
    return path


@pytest.fixture()
def run(tmp_path: Path) -> dict[str, Path]:
    fa = tmp_path / "hg19.fa"
    fa.write_text(_FASTA_BODY)
    (tmp_path / "hg19.fa.fai").write_text(_FAI_BODY)

    maf = pd.DataFrame(_MAF_ROWS, columns=_MAF_COLS)
    clinical = pd.DataFrame({
        "SAMPLE_ID": ["S1", "S2", "S3"],
        "PATIENT_ID": ["PT1", "PT2", "PT3"],
        "SEQ_ASSAY_ID": ["P1", "P1", "P2"],
    })
    p = {"maf": _write(tmp_path / "maf.txt", maf),
         "clinical": _write(tmp_path / "clinical.txt", clinical)}

    maf["_panel"] = maf["Tumor_Sample_Barcode"].replace({"S1": "P1", "S2": "P1", "S3": "P2"})
    summary, rows = compute_panel_bad_data_stats(
        maf, contig_col="Chromosome", pos_col="Start_Position", ref_col="Reference_Allele",
        alt_col="Tumor_Seq_Allele2", sample_col="Tumor_Sample_Barcode", panel_col="_panel",
        alt_depth_col="t_alt_count", ref_depth_col="t_ref_count", total_depth_col="t_depth",
        fasta_path=fa, max_depth_discrepancy=0.10,
    )
    p["stats"] = _write(tmp_path / "panel_bad_data_stats.tsv", summary)
    p["rows"] = _write(tmp_path / "panel_bad_data_rows.tsv", rows)
    p["dropout"] = _write(tmp_path / "panel_dropout_list.tsv",
                          pd.DataFrame({"panel": ["P2"], "reason": ["small_no_normal"]}))
    p["site_bl"] = _write(tmp_path / "site_blacklist.tsv", pd.DataFrame(
        {"panel": ["P1"], "chrom": ["1"], "pos": ["4"], "ref": ["T"], "alt": ["A"],
         "reason": ["freq"]}))
    p["curated"] = _write(tmp_path / "curated.tsv", pd.DataFrame(
        columns=["panel", "chrom", "pos", "ref", "alt", "reason"]))

    # Artifact filter keeps P1 rows minus the blacklisted site: 5 rows.
    filtered = maf.loc[(maf["_panel"] == "P1") & (maf["Start_Position"] != "4"), _MAF_COLS]
    p["filtered"] = _write(tmp_path / "mutations_artifact_filtered.txt", filtered)
    # One S1 row fails liftover; one S2 row fails hg38 ref validation.
    p["unmapped"] = tmp_path / "mutations_unmapped.bed"
    p["unmapped"].write_text("#Deleted in new\nchr1\t0\t1\tA|G|S1|5|10\n")
    p["mutations"] = _write(tmp_path / "mutations.tsv", pd.DataFrame(
        {"sample": ["S1", "S1", "S2"]}))
    p["ref_stats"] = tmp_path / "ref_validation_stats.json"
    p["ref_stats"].write_text(json.dumps({"study": "AACR_genie", "kept": 3, "dropped": 1}))
    return p


def _main(p: dict[str, Path], tmp_path: Path, *extra: str) -> tuple[dict, pd.DataFrame]:
    out, out_panels = tmp_path / "audit.json", tmp_path / "audit_panels.tsv"
    argv = [
        "genie_exclusion_audit.py",
        "--genie-maf", str(p["maf"]), "--genie-clinical", str(p["clinical"]),
        "--bad-data-stats", str(p["stats"]), "--bad-data-rows", str(p["rows"]),
        "--dropout-list", str(p["dropout"]), "--site-blacklist", str(p["site_bl"]),
        "--curated-blacklist", str(p["curated"]), "--filtered-maf", str(p["filtered"]),
        "--unmapped", str(p["unmapped"]), "--mutations", str(p["mutations"]),
        "--ref-validation-stats", str(p["ref_stats"]),
        "--out", str(out), "--out-panels", str(out_panels), *extra,
    ]
    old = sys.argv
    sys.argv = argv
    try:
        gea.main()
    finally:
        sys.argv = old
    return json.loads(out.read_text()), pd.read_csv(out_panels, sep="\t")


def test_panel_attrition(run: dict[str, Path], tmp_path: Path) -> None:
    report, panels = _main(run, tmp_path)
    p = panels.set_index("panel")
    assert p.loc["P1", ["rows_raw", "rows_removed_panel_dropout", "rows_removed_site_blacklist",
                        "rows_liftover_unmapped", "rows_removed_hg38_ref",
                        "rows_final"]].tolist() == [6, 0, 1, 1, 1, 3]
    assert p.loc["P2", ["rows_raw", "rows_removed_panel_dropout"]].tolist() == [1, 1]
    assert bool(p.loc["P2", "dropped"]) and not bool(p.loc["P1", "dropped"])
    assert p.loc["P2", "dropout_reason"] == "small_no_normal"
    assert p.loc["P1", "n_site_blacklist_entries"] == 1
    assert report["panels"] == json.loads(cast(str, panels.to_json(orient="records")))
    assert report["study_stats"]["ref_validation_stats"]["dropped"] == 1
    assert report["study_stats"]["prep_stats"]["status"] == "skipped"
    assert report["inputs"]["genie_maf"] == "maf.txt"  # names only, no directories


def test_bad_rows(run: dict[str, Path], tmp_path: Path) -> None:
    report, _ = _main(run, tmp_path)
    b = report["bad_rows"]
    assert b["n_rows"] == 5
    assert b["depth_checks"]["negative_count"] == {
        "n_rows": 1, "n_panels": 1, "dropped_panel": 1}
    assert b["depth_checks"]["depth_sum_mismatch"] == {
        "n_rows": 3, "n_panels": 1, "reaches_atlas": 3}
    assert b["ref_status"]["mismatch"] == {
        "SNV": {"n_rows": 1, "n_panels": 1, "reaches_atlas": 1}}
    assert b["ref_status"]["revcomp"]["SNV"]["n_rows"] == 1
    assert b["snv_mismatch_substitutions"] == {"A>G": 1}
    assert b["depth_and_ref_both_flagged"] == 1
    assert b["per_panel_concentration"]["P1"] == {
        "n_flagged_rows": 4, "n_samples_with_flagged_rows": 2,
        "top_sample_share": 0.5, "top5_samples_share": 1.0}


def test_depth_gap(run: dict[str, Path], tmp_path: Path) -> None:
    report, _ = _main(run, tmp_path)
    g = report["depth_gap"]
    assert g["cohort"]["all"]["n_with_all_counts"] == 7
    assert g["cohort"]["SNV"]["n_gap_gt_0.1"] == 2   # the alt > depth row, and S2 C>T
    assert g["cohort"]["indel"]["n_gap_gt_0.1"] == 1
    assert g["per_panel"]["P1"]["indel"]["n_rows"] == 1
    assert g["per_panel"]["P2"]["SNV"]["n_gap_gt_0.02"] == 0


def test_redaction_refuses_to_write(run: dict[str, Path], tmp_path: Path) -> None:
    # A panel named like a sample id must trip the self-check.
    pd.DataFrame({"panel": ["S1"], "reason": ["x"]}).to_csv(run["dropout"], sep="\t",
                                                            index=False)
    with pytest.raises(SystemExit, match="REDACTION FAILURE"):
        _main(run, tmp_path)
    assert not (tmp_path / "audit.json").exists()


def test_everything_optional(tmp_path: Path) -> None:
    out = tmp_path / "audit.json"
    old = sys.argv
    sys.argv = ["genie_exclusion_audit.py", "--out", str(out)]
    try:
        gea.main()
    finally:
        sys.argv = old
    report = json.loads(out.read_text())
    assert report["bad_rows"]["status"] == "skipped"
    assert report["depth_gap"]["status"] == "skipped"
    assert report["panels"] == []
