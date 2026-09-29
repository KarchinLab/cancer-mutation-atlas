"""Tests for the per-panel bad-data stats: bad read counts and hg19 ref checks."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from cancer_mutation_atlas.artifact_filter import (
    BAD_READ_COUNT_CHECKS,
    bad_read_count_flags,
    compute_panel_bad_data_stats,
    ref_allele_status,
)

# chr1: ACGTACGT (1-based positions 1-8); chrM present to prove MT is skipped.
_FASTA_BODY = ">chr1\nACGTACGT\n>chrM\nACGT\n"
_FAI_BODY = "chr1\t8\t6\t8\t9\nchrM\t4\t21\t4\t5\n"


@pytest.fixture()
def fasta_path(tmp_path: Path) -> Path:
    fa = tmp_path / "hg19.fa"
    fa.write_text(_FASTA_BODY)
    (tmp_path / "hg19.fa.fai").write_text(_FAI_BODY)
    return fa


def _maf(rows: list[tuple]) -> pd.DataFrame:
    cols = ["Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2",
            "Tumor_Sample_Barcode", "_panel", "t_alt_count", "t_ref_count", "t_depth"]
    return pd.DataFrame(rows, columns=cols, dtype=str)


# ---------------------------------------------------------------------------
# bad_read_count_flags
# ---------------------------------------------------------------------------

def _flags(alt: list, ref: list, tot: list, dtype: str | None = None) -> pd.DataFrame:
    return bad_read_count_flags(
        pd.Series(alt, dtype=dtype), pd.Series(ref, dtype=dtype),
        pd.Series(tot, dtype=dtype), max_depth_discrepancy=0.10,
    )


def test_bad_read_count_flags() -> None:
    cases = [
        # alt, ref, total -> failing checks
        (("5", "5", "10"), set()),
        (("5", "4", "10"), set()),                        # 10% gap: allowed
        (("5", "3", "10"), {"depth_sum_mismatch"}),       # 20% gap
        (("5", "7", "10"), {"depth_sum_mismatch"}),       # too many reads, too
        (("-1", "11", "10"), {"negative_count"}),         # sums to depth
        (("1", "-1", "10"), {"negative_count", "depth_sum_mismatch"}),
        (("2", "8", "-2"), {"negative_count", "alt_gt_depth"}),  # sum check needs depth > 0
        (("12", "", "10"), {"alt_gt_depth"}),             # no ref: sum unchecked
        (("", "", "-3"), {"negative_count"}),             # others missing
        (("3", "0", "0"), {"alt_gt_depth", "depth_sum_mismatch"}),
        (("0", "0", "0"), set()),                         # 0/0 is not a mismatch
        (("5", "5", ""), set()),                          # no depth
        (("abc", "5", "10"), set()),                      # non-numeric
    ]
    alt, ref, tot = (list(col) for col in zip(*(c for c, _ in cases)))
    flags = _flags(alt, ref, tot)
    for n, (counts, expected) in enumerate(cases):
        got = {c for c in BAD_READ_COUNT_CHECKS if flags.loc[n, c]}
        assert got == expected, counts
        assert flags.loc[n, "bad_depth"] == bool(expected), counts


def test_bad_read_count_flags_nullable_ints() -> None:
    # pd.NA propagates through comparisons; a missing count must still be False.
    flags = _flags([pd.NA, 5, -1], [5, pd.NA, pd.NA], [10, pd.NA, pd.NA], dtype="Int64")
    assert flags["bad_depth"].tolist() == [False, False, True]


# ---------------------------------------------------------------------------
# ref_allele_status
# ---------------------------------------------------------------------------

def test_ref_allele_status(fasta_path: Path) -> None:
    df = pd.DataFrame({
        "chrom": ["1", "1", "1", "1", "1", "1", "1", "chr1", "MT", "7", "1"],
        "pos":   ["1", "1", "2", "3", "3", "2", "8", "4",    "1",  "1", "1"],
        "ref":   ["A", "T", "CG", "A", "AC", "-", "TA", "t", "A",  "A", "R"],
    })
    out = ref_allele_status(
        df, contig_col="chrom", pos_col="pos", ref_col="ref", fasta_path=fasta_path,
    )
    assert out["ref_status"].tolist() == [
        "match",      # A at 1
        "revcomp",    # T is the complement of A
        "match",      # CG at 2-3 (MNP / deleted bases)
        "mismatch",   # genome G at 3; neither A nor its complement T
        "revcomp",    # genome GT at 3-4 is revcomp(AC)
        "unchecked",  # insertion
        "unchecked",  # runs off the contig end
        "match",      # chr-prefixed contig, lowercase ref
        "unchecked",  # MT never checked (hg19 chrM is not rCRS)
        "unchecked",  # contig absent from FASTA
        "unchecked",  # non-ACGTN ref
    ]
    assert out["genome_ref"].tolist() == [
        "A", "A", "CG", "G", "GT", "", "", "T", "", "", "",
    ]


# ---------------------------------------------------------------------------
# compute_panel_bad_data_stats
# ---------------------------------------------------------------------------

def _stats(df: pd.DataFrame, fasta_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    return compute_panel_bad_data_stats(
        df,
        contig_col="Chromosome",
        pos_col="Start_Position",
        ref_col="Reference_Allele",
        alt_col="Tumor_Seq_Allele2",
        sample_col="Tumor_Sample_Barcode",
        panel_col="_panel",
        alt_depth_col="t_alt_count",
        ref_depth_col="t_ref_count",
        total_depth_col="t_depth",
        fasta_path=fasta_path,
        max_depth_discrepancy=0.10,
    )


def test_compute_panel_bad_data_stats(fasta_path: Path) -> None:
    maf = _maf([
        # chrom, pos, ref, alt, sample, panel, alt_count, ref_count, depth
        ("1", "1", "A", "G", "s1", "P1", "5", "5", "10"),     # clean
        ("1", "1", "T", "C", "s1", "P1", "12", "0", "10"),    # revcomp + alt > depth
        ("1", "3", "A", "C", "s2", "P1", "-1", "11", "10"),   # mismatch + negative
        ("1", "2", "-", "A", "s2", "P1", "3", "3", "10"),     # unchecked ref; sum 40% off
        ("1", "2", "C", "T", "s3", "P2", "", "", ""),         # clean, no depth
        ("1", "3", "A", "T", "s4", None, "-5", "0", "10"),    # no panel: skipped
    ])
    summary, detail = _stats(maf, fasta_path)

    s = summary.set_index("panel")
    assert list(summary["panel"]) == ["P1", "P2"]
    assert s.loc["P1", [
        "n_rows", "n_bad_depth", "n_negative_count", "n_alt_gt_depth",
        "n_depth_sum_mismatch", "n_ref_checked", "n_ref_mismatch", "n_ref_revcomp",
    ]].tolist() == [4, 3, 1, 1, 2, 3, 1, 1]
    assert s.loc["P1", "bad_depth_ratio"] == pytest.approx(0.75)
    assert s.loc["P1", "ref_mismatch_ratio"] == pytest.approx(1 / 3)
    assert s.loc["P1", "ref_revcomp_ratio"] == pytest.approx(1 / 3)
    assert s.loc["P2", ["n_rows", "n_bad_depth", "n_ref_mismatch"]].tolist() == [1, 0, 0]

    # Only the three flagged P1 rows reach the detail file.
    assert detail[["sample", "pos", "bad_depth_reason", "ref_status"]].values.tolist() == [
        ["s1", "1", "alt_gt_depth+depth_sum_mismatch", "revcomp"],
        ["s2", "3", "negative_count", "mismatch"],
        ["s2", "2", "depth_sum_mismatch", "unchecked"],
    ]
    assert detail.loc[0, "genome_ref"] == "A"
    assert detail.loc[0, "ref_depth"] == "0"


def test_compute_panel_bad_data_stats_nothing_checkable(fasta_path: Path) -> None:
    maf = _maf([("MT", "1", "A", "G", "s1", "P1", "1", "1", "2")])
    summary, detail = _stats(maf, fasta_path)
    assert summary.loc[0, "n_ref_checked"] == 0
    assert pd.isna(summary.loc[0, "ref_mismatch_ratio"])
    assert detail.empty
