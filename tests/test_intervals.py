"""Tests for the pure-Python BED interval algebra in cancer_mutation_atlas.intervals."""

from __future__ import annotations

from cancer_mutation_atlas.intervals import intersect_all, intersect_intervals, merge_intervals


def test_merge_intervals_overlapping_and_touching():
    merged = merge_intervals([
        ("chr1", 10, 20),
        ("chr1", 15, 25),   # overlaps prior
        ("chr1", 25, 30),   # touches prior (end == start)
        ("chr1", 40, 50),   # disjoint
    ])
    assert merged == [("chr1", 10, 30), ("chr1", 40, 50)]


def test_merge_intervals_multiple_chroms_sorted():
    merged = merge_intervals([
        ("chr2", 5, 10),
        ("chr1", 1, 2),
        ("chr1", 0, 1),
    ])
    assert merged == [("chr1", 0, 2), ("chr2", 5, 10)]


def test_merge_intervals_unsorted_input_within_chrom():
    merged = merge_intervals([("chr1", 30, 40), ("chr1", 0, 10)])
    assert merged == [("chr1", 0, 10), ("chr1", 30, 40)]


def test_intersect_intervals_partial_overlap():
    a = [("chr1", 0, 10)]
    b = [("chr1", 5, 15)]
    assert intersect_intervals(a, b) == [("chr1", 5, 10)]


def test_intersect_intervals_no_overlap_excludes_touching():
    a = [("chr1", 0, 10)]
    b = [("chr1", 10, 20)]  # touches but does not overlap
    assert intersect_intervals(a, b) == []


def test_intersect_intervals_different_chroms():
    a = [("chr1", 0, 10)]
    b = [("chr2", 0, 10)]
    assert intersect_intervals(a, b) == []


def test_intersect_intervals_unmerged_input():
    a = [("chr1", 0, 5), ("chr1", 5, 10)]  # merges to (0,10)
    b = [("chr1", 3, 8)]
    assert intersect_intervals(a, b) == [("chr1", 3, 8)]


def test_intersect_all_three_sets():
    a = [("chr1", 0, 100)]
    b = [("chr1", 20, 80)]
    c = [("chr1", 30, 200)]
    assert intersect_all([a, b, c]) == [("chr1", 30, 80)]


def test_intersect_all_empty_result_short_circuits():
    a = [("chr1", 0, 10)]
    b = [("chr1", 20, 30)]
    c = [("chr1", 0, 10)]  # would overlap a, but a & b is already empty
    assert intersect_all([a, b, c]) == []


def test_intersect_all_single_set_is_merged():
    a = [("chr1", 10, 20), ("chr1", 15, 25)]
    assert intersect_all([a]) == [("chr1", 10, 25)]


def test_intersect_all_no_sets():
    assert intersect_all([]) == []
