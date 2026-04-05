"""Tests for the collation algorithm."""

from cancer_mutation_atlas.collate import collate
from cancer_mutation_atlas.model import IntervalTreeCounts


def test_collate_single_variant() -> None:
    itc = IntervalTreeCounts()
    itc.add_study(
        samples=[("S1", "LUAD", "Study1"), ("S2", "LUAD", "Study1")],
        intervals=[("chr1", 100, 200)],
    )
    # VCF 1-based position 150 -> BED 0-based 149, within [100, 200)
    mutations = [("chr1", 150, "A", "T", "S1")]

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
        samples=[("S1", "LUAD", "Study1"), ("S2", "LUAD", "Study1")],
        intervals=[("chr1", 100, 200)],
    )
    # Same variant in two samples should be grouped
    mutations = [
        ("chr1", 150, "A", "T", "S1"),
        ("chr1", 150, "A", "T", "S2"),
    ]

    rows = collate(itc, mutations)
    assert len(rows) == 1
    assert rows[0].oncotree_variant_counts == [2]
    assert rows[0].oncotree_sample_counts == [2]


def test_collate_output_sorted_by_coordinate() -> None:
    itc = IntervalTreeCounts()
    itc.add_study(
        samples=[("S1", "LUAD", "Study1")],
        intervals=[("chr1", 0, 1000), ("chr2", 0, 1000)],
    )
    # Mutations in reverse order
    mutations = [
        ("chr2", 500, "G", "A", "S1"),
        ("chr1", 100, "C", "T", "S1"),
    ]

    rows = collate(itc, mutations)
    assert len(rows) == 2
    assert rows[0].contig == "chr1"
    assert rows[1].contig == "chr2"


def test_collate_skips_variant_outside_coverage() -> None:
    itc = IntervalTreeCounts()
    itc.add_study(
        samples=[("S1", "LUAD", "Study1")],
        intervals=[("chr1", 100, 200)],
    )
    # VCF position 500 -> BED 499, outside [100, 200)
    mutations = [("chr1", 500, "A", "T", "S1")]

    rows = collate(itc, mutations)
    assert len(rows) == 0


def test_collate_labels_sorted_lexicographically() -> None:
    itc = IntervalTreeCounts()
    itc.add_study(
        samples=[("S1", "SKCM", "StudyB")],
        intervals=[("chr1", 0, 1000)],
    )
    itc.add_study(
        samples=[("S2", "LUAD", "StudyA")],
        intervals=[("chr1", 0, 1000)],
    )
    mutations = [
        ("chr1", 500, "A", "T", "S1"),
        ("chr1", 500, "A", "T", "S2"),
    ]

    rows = collate(itc, mutations)
    assert len(rows) == 1
    # Labels should be sorted: LUAD before SKCM, StudyA before StudyB
    assert rows[0].oncotree_types == ["LUAD", "SKCM"]
    assert rows[0].studies == ["StudyA", "StudyB"]
