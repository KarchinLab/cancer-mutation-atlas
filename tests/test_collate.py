"""Tests for the collation algorithm."""

import logging
from pathlib import Path

import pytest

from cancer_mutation_atlas.collate import _add_panelled_study, collate
from cancer_mutation_atlas.model import Interval, IntervalTreeCounts, Mutation, Sample


def test_collate_single_variant() -> None:
    itc = IntervalTreeCounts()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1"), Sample("S2", "LUAD", "Study1")],
        intervals=[Interval("chr1", 100, 200)],
    )
    # VCF 1-based position 150 -> BED 0-based 149, within [100, 200)
    mutations = [Mutation("chr1", 150, "A", "T", "S1")]

    rows = collate(itc, mutations)
    assert len(rows) == 1

    row = rows[0]
    assert row.contig == "chr1"
    assert row.start == 150
    assert row.oncotree_types == ["LUAD"]
    assert row.oncotree_variant_counts == [1]
    assert row.oncotree_sample_counts == [2]
    assert row.studies == ["Study1"]
    assert row.study_variant_counts == [1]
    assert row.study_sample_counts == [2]


def test_collate_multiple_carriers_grouped() -> None:
    itc = IntervalTreeCounts()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1"), Sample("S2", "LUAD", "Study1")],
        intervals=[Interval("chr1", 100, 200)],
    )
    # Same variant in two samples should be grouped
    mutations = [
        Mutation("chr1", 150, "A", "T", "S1"),
        Mutation("chr1", 150, "A", "T", "S2"),
    ]

    rows = collate(itc, mutations)
    assert len(rows) == 1
    assert rows[0].oncotree_variant_counts == [2]
    assert rows[0].oncotree_sample_counts == [2]


def test_collate_output_sorted_by_coordinate() -> None:
    itc = IntervalTreeCounts()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1")],
        intervals=[Interval("chr1", 0, 1000), Interval("chr2", 0, 1000)],
    )
    # Mutations in reverse order
    mutations = [
        Mutation("chr2", 500, "G", "A", "S1"),
        Mutation("chr1", 100, "C", "T", "S1"),
    ]

    rows = collate(itc, mutations)
    assert len(rows) == 2
    assert rows[0].contig == "chr1"
    assert rows[1].contig == "chr2"


def test_collate_skips_variant_outside_coverage() -> None:
    itc = IntervalTreeCounts()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1")],
        intervals=[Interval("chr1", 100, 200)],
    )
    # VCF position 500 -> BED 499, outside [100, 200)
    mutations = [Mutation("chr1", 500, "A", "T", "S1")]

    rows = collate(itc, mutations)
    assert len(rows) == 0


def test_collate_labels_sorted_lexicographically() -> None:
    itc = IntervalTreeCounts()
    itc.add_study(
        samples=[Sample("S1", "SKCM", "StudyB")],
        intervals=[Interval("chr1", 0, 1000)],
    )
    itc.add_study(
        samples=[Sample("S2", "LUAD", "StudyA")],
        intervals=[Interval("chr1", 0, 1000)],
    )
    mutations = [
        Mutation("chr1", 500, "A", "T", "S1"),
        Mutation("chr1", 500, "A", "T", "S2"),
    ]

    rows = collate(itc, mutations)
    assert len(rows) == 1
    # Labels should be sorted: LUAD before SKCM, StudyA before StudyB
    assert rows[0].oncotree_types == ["LUAD", "SKCM"]
    assert rows[0].studies == ["StudyA", "StudyB"]


def _write_panel_files(
    tmp_path: Path,
    samples_lines: list[str],
    coverage_lines: list[str],
) -> dict:
    """Helper to write temporary samples and coverage files for panel tests."""
    samples_path = tmp_path / "samples.tsv"
    samples_path.write_text("\n".join(samples_lines) + "\n")
    coverage_path = tmp_path / "coverage.bed"
    coverage_path.write_text("\n".join(coverage_lines) + "\n")
    return {
        "samples": samples_path,
        "coverage": coverage_path,
    }


def test_panel_unknown_panel_raises(tmp_path: Path) -> None:
    """Samples referencing a panel not in the coverage file should raise ValueError."""
    study = _write_panel_files(
        tmp_path,
        samples_lines=[
            "sample\toncotree\tstudy\tpanel",
            "S1\tLUAD\tStudyX\talpha",
            "S2\tLUAD\tStudyX\tbeta",
        ],
        coverage_lines=[
            "chr1\t100\t200\talpha",
        ],
    )
    itc = IntervalTreeCounts()
    with pytest.raises(ValueError, match="unknown panels: beta"):
        _add_panelled_study(itc, study, coverage_panel_col=3, sample_panel_col="panel")


def test_panel_unused_coverage_panel_warns(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """Coverage panels not referenced by any sample should produce a warning."""
    study = _write_panel_files(
        tmp_path,
        samples_lines=[
            "sample\toncotree\tstudy\tpanel",
            "S1\tLUAD\tStudyX\talpha",
        ],
        coverage_lines=[
            "chr1\t100\t200\talpha",
            "chr2\t300\t400\tbeta",
        ],
    )
    itc = IntervalTreeCounts()
    with caplog.at_level(logging.WARNING):
        _add_panelled_study(itc, study, coverage_panel_col=3, sample_panel_col="panel")
    assert "beta" in caplog.text
