"""Interval algebra for BED-style (chrom, start, end) genomic regions.

Pure-Python, no bedtools/pybedtools dependency — mirrors the hand-rolled
interval subtraction already used for REBC's whole-genome-minus-gaps coverage
(see rebc_coverage in workflow/rules/REBC.smk).  Coordinates are 0-based,
half-open, matching the rest of the codebase's BED convention.
"""

from __future__ import annotations

Interval = tuple[str, int, int]
GroupedInterval = tuple[str, int, int, str]


def merge_intervals(intervals: list[Interval]) -> list[Interval]:
    """Sort and merge overlapping or touching (start <= prev_end) intervals per chrom."""
    by_chrom: dict[str, list[tuple[int, int]]] = {}
    for chrom, start, end in intervals:
        by_chrom.setdefault(chrom, []).append((start, end))

    merged: list[Interval] = []
    for chrom in sorted(by_chrom):
        spans = sorted(by_chrom[chrom])
        cur_start, cur_end = spans[0]
        for start, end in spans[1:]:
            if start <= cur_end:
                cur_end = max(cur_end, end)
            else:
                merged.append((chrom, cur_start, cur_end))
                cur_start, cur_end = start, end
        merged.append((chrom, cur_start, cur_end))
    return merged


def intersect_intervals(a: list[Interval], b: list[Interval]) -> list[Interval]:
    """Intersect two interval sets. Inputs need not be pre-merged; output is merged."""
    a = merge_intervals(a)
    b = merge_intervals(b)

    by_chrom_b: dict[str, list[tuple[int, int]]] = {}
    for chrom, start, end in b:
        by_chrom_b.setdefault(chrom, []).append((start, end))

    result: list[Interval] = []
    for chrom, a_start, a_end in a:
        for b_start, b_end in by_chrom_b.get(chrom, []):
            lo, hi = max(a_start, b_start), min(a_end, b_end)
            if lo < hi:
                result.append((chrom, lo, hi))
    return result


def intersect_all(interval_sets: list[list[Interval]]) -> list[Interval]:
    """Intersect an arbitrary number of interval sets (reduce via intersect_intervals)."""
    if not interval_sets:
        return []
    acc = merge_intervals(interval_sets[0])
    for s in interval_sets[1:]:
        acc = intersect_intervals(acc, s)
        if not acc:
            break
    return acc


def pad_intervals(intervals: list[Interval], pad: int) -> list[Interval]:
    """Extend each interval by `pad` bp per side, then merge overlaps this creates.

    Closes gaps up to 2*pad between neighbouring intervals (and extends the
    outer edges by pad); mirrors _pad_and_merge in
    scripts/prepare_tcga_capture_kits.py (same rationale: hybrid-capture reads
    routinely extend a short way past a bait/exon boundary into flanking
    sequence, so a tight exon-only region under-covers what a real assay can
    accurately call there)."""
    padded = [(chrom, max(0, start - pad), end + pad) for chrom, start, end in intervals]
    return merge_intervals(padded)


def pad_intervals_grouped(intervals: list[GroupedInterval], pad: int) -> list[GroupedInterval]:
    """Like pad_intervals, but grouped by a 4th column (e.g. panel/design name).

    Padding and merging happen independently within each group — two
    different panels' intervals must never be merged into one just because
    padding makes them overlap.  Used for multi-panel coverage BED4s (GENIE,
    TCGA); FM has a single coverage design and uses plain pad_intervals."""
    by_group: dict[str, list[Interval]] = {}
    for chrom, start, end, group in intervals:
        by_group.setdefault(group, []).append((chrom, start, end))

    result: list[GroupedInterval] = []
    for group in sorted(by_group):
        for chrom, start, end in pad_intervals(by_group[group], pad):
            result.append((chrom, start, end, group))
    return result
