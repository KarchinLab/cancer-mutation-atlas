"""Integration tests: end-to-end scenarios exercising the full pipeline and attrition paths.

Each test is self-contained and builds synthetic data in memory.  The round-trip
tests go all the way to generate_report(); the attrition tests verify that every
drop-reason counter is wired correctly through the collation pipeline.
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pytest

from cancer_mutation_atlas.collate import collate, compute_atlas_stats, load_studies
from cancer_mutation_atlas.model import CoverageIndex, Interval, Mutation, Sample
from cancer_mutation_atlas.report import generate_report


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _collate(itc: CoverageIndex, mutations: list[Mutation]):
    """Run collate; return (rows, uncovered, dropout_stats, sample_rows, sample_coverage)."""
    return collate(itc, mutations)


def _collate_with_atlas(itc: CoverageIndex, mutations: list[Mutation]):
    """Run collate + compute_atlas_stats; return (rows, uncovered, dropout_stats, atlas_stats)."""
    rows, uncovered, dropout_stats, sample_rows, sample_coverage = collate(itc, mutations)
    sample_variant_counts = Counter(r.sample for r in sample_rows)
    atlas_stats = compute_atlas_stats(
        rows=rows,
        sample_coverage=sample_coverage,
        sample_variant_counts=sample_variant_counts,
        oncotree_sample_counts=dropout_stats.oncotree_sample_counts,
        samples_below_min_tmb_coverage=dropout_stats.samples_below_min_tmb_coverage,
    )
    return rows, uncovered, dropout_stats, atlas_stats


def _write_study(
    root: Path,
    name: str,
    samples: list[tuple[str, str]],    # (sample_id, oncotree)
    mutations: list[tuple[str, int, str, str, str]],  # (contig, start, ref, alt, sample)
    intervals: list[tuple[str, int, int]],            # (contig, start, end)
) -> dict:
    """Write TSV/BED files to root/name/ and return a manifest study entry."""
    d = root / name
    d.mkdir(parents=True, exist_ok=True)

    samples_lines = ["sample\toncotree\tstudy"] + [f"{s}\t{o}\t{name}" for s, o in samples]
    (d / "samples.tsv").write_text("\n".join(samples_lines) + "\n")

    mut_lines = ["contig\tstart\tref\talt\tsample"] + [
        f"{c}\t{p}\t{r}\t{a}\t{s}" for c, p, r, a, s in mutations
    ]
    (d / "mutations.tsv").write_text("\n".join(mut_lines) + "\n")

    bed_lines = [f"{c}\t{s}\t{e}" for c, s, e in intervals]
    (d / "coverage.bed").write_text("\n".join(bed_lines) + "\n")

    return {"name": name, "coverage": f"{name}/coverage.bed",
            "mutations": f"{name}/mutations.tsv", "samples": f"{name}/samples.tsv"}


# ===========================================================================
# Round-trip tests
# ===========================================================================

def test_roundtrip_in_memory_to_report(tmp_path: Path) -> None:
    """In-memory round-trip: collate → compute_atlas_stats → generate_report."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "StudyA"), Sample("S2", "LUAD", "StudyA")],
        intervals=[Interval("chr7", 140_000_000, 141_000_000)],
    )
    mutations = [
        Mutation("chr7", 140_500_000, "A", "T", "S1"),
        Mutation("chr7", 140_700_000, "G", "C", "S1"),
        Mutation("chr7", 140_500_000, "A", "T", "S2"),
    ]
    _, _, dropout_stats, atlas_stats = _collate_with_atlas(itc, mutations)

    report = tmp_path / "report.html"
    generate_report(dropout_stats, atlas_stats, report)

    html = report.read_text()
    assert html.startswith("<!DOCTYPE html>")
    assert "</html>" in html
    assert "StudyA" in html
    assert "LUAD" in html
    # Two unique covered variants
    assert atlas_stats.covered_unique_variants == 2


def test_roundtrip_file_based_to_report(tmp_path: Path) -> None:
    """File-based round-trip: write study files → load_studies → collate → report."""
    study = _write_study(
        tmp_path, "StudyA",
        samples=[("S1", "LUAD"), ("S2", "LUAD")],
        mutations=[
            ("chr7", 140_500_000, "A", "T", "S1"),
            ("chr7", 140_500_000, "A", "T", "S2"),
            ("chr7", 140_700_000, "G", "C", "S1"),
        ],
        intervals=[("chr7", 140_000_000, 141_000_000)],
    )
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"name": "test", "studies": [study]}))

    itc, mutations = load_studies(manifest)
    rows, _, dropout_stats, sample_rows, sample_coverage = collate(itc, mutations)
    sample_variant_counts = Counter(r.sample for r in sample_rows)
    atlas_stats = compute_atlas_stats(
        rows=rows,
        sample_coverage=sample_coverage,
        sample_variant_counts=sample_variant_counts,
        oncotree_sample_counts=dropout_stats.oncotree_sample_counts,
        samples_below_min_tmb_coverage=dropout_stats.samples_below_min_tmb_coverage,
    )

    report = tmp_path / "report.html"
    generate_report(dropout_stats, atlas_stats, report)

    assert report.exists()
    assert atlas_stats.covered_unique_variants == 2
    assert dropout_stats.per_study["StudyA"].total_samples == 2


def test_roundtrip_two_studies(tmp_path: Path) -> None:
    """Two-study round-trip: shared variant appears in both oncotree types in the report."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "StudyA")],
        intervals=[Interval("chr7", 140_000_000, 141_000_000)],
    )
    itc.add_study(
        samples=[Sample("S2", "SKCM", "StudyB")],
        intervals=[Interval("chr7", 140_000_000, 141_000_000)],
    )
    # Both samples carry the same BRAF-like variant
    mutations = [
        Mutation("chr7", 140_500_000, "A", "T", "S1"),
        Mutation("chr7", 140_500_000, "A", "T", "S2"),
    ]
    rows, _, dropout_stats, atlas_stats = _collate_with_atlas(itc, mutations)

    assert atlas_stats.covered_unique_variants == 1
    row = rows[0]
    assert sorted(row.oncotree_types) == ["LUAD", "SKCM"]
    assert sorted(row.studies) == ["StudyA", "StudyB"]

    report = tmp_path / "report.html"
    generate_report(dropout_stats, atlas_stats, report)
    html = report.read_text()
    assert "StudyA" in html
    assert "StudyB" in html


# ===========================================================================
# Attrition: unknown samples
# ===========================================================================

def test_attrition_unknown_sample_records() -> None:
    """Mutations for sample IDs absent from the samples file are counted as unknown records."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "StudyA")],
        intervals=[Interval("chr1", 0, 1000)],
    )
    mutations = [
        Mutation("chr1", 500, "A", "T", "S1"),     # known
        Mutation("chr1", 600, "G", "C", "GHOST"),  # unknown
        Mutation("chr1", 700, "T", "A", "GHOST"),  # unknown — same unknown ID
    ]
    _, _, dropout_stats, _, _ = _collate(itc, mutations)

    assert dropout_stats.unknown_mutation_records == 2   # two records dropped
    assert dropout_stats.unknown_samples_in_mutations == 1  # one unique unknown ID


def test_attrition_multiple_unknown_samples() -> None:
    """Multiple distinct unknown sample IDs are each counted separately."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "StudyA")],
        intervals=[Interval("chr1", 0, 1000)],
    )
    mutations = [
        Mutation("chr1", 500, "A", "T", "GHOST1"),
        Mutation("chr1", 600, "G", "C", "GHOST2"),
        Mutation("chr1", 700, "T", "A", "GHOST3"),
    ]
    _, _, dropout_stats, _, _ = _collate(itc, mutations)

    assert dropout_stats.unknown_mutation_records == 3
    assert dropout_stats.unknown_samples_in_mutations == 3


# ===========================================================================
# Attrition: missing oncotree codes
# ===========================================================================

def test_attrition_missing_oncotree() -> None:
    """Samples with a blank oncotree code are counted in samples_missing_oncotree."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[
            Sample("S1", "LUAD", "StudyA"),
            Sample("S2", "", "StudyA"),    # blank
            Sample("S3", "LUAD", "StudyA"),
        ],
        intervals=[Interval("chr1", 0, 1000)],
    )
    _, _, dropout_stats, _, _ = _collate(itc, [])

    assert dropout_stats.samples_missing_oncotree == {"StudyA": 1}
    assert "" not in dropout_stats.oncotree_sample_counts
    assert dropout_stats.oncotree_sample_counts.get("LUAD") == 2


def test_attrition_missing_oncotree_across_studies() -> None:
    """Missing oncotree samples are tracked per study."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "", "StudyA"), Sample("S2", "LUAD", "StudyA")],
        intervals=[Interval("chr1", 0, 1000)],
    )
    itc.add_study(
        samples=[Sample("S3", "", "StudyB"), Sample("S4", "", "StudyB")],
        intervals=[Interval("chr2", 0, 1000)],
    )
    _, _, dropout_stats, _, _ = _collate(itc, [])

    assert dropout_stats.samples_missing_oncotree == {"StudyA": 1, "StudyB": 2}


# ===========================================================================
# Attrition: registered samples with no mutations
# ===========================================================================

def test_attrition_sample_no_mutations() -> None:
    """A registered sample that appears in no mutation record is counted separately."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[
            Sample("S1", "LUAD", "StudyA"),  # has a mutation
            Sample("S2", "LUAD", "StudyA"),  # registered, no mutations
        ],
        intervals=[Interval("chr1", 0, 1000)],
    )
    mutations = [Mutation("chr1", 500, "A", "T", "S1")]
    _, _, dropout_stats, _, _ = _collate(itc, mutations)

    study = dropout_stats.per_study["StudyA"]
    assert study.total_samples == 2
    assert study.samples_with_any_mutation == 1
    assert study.total_samples - study.samples_with_any_mutation == 1  # 1 with no mutations


def test_attrition_all_samples_no_mutations() -> None:
    """Study with no mutations at all: all samples counted as having no mutations."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "StudyA"), Sample("S2", "COAD", "StudyA")],
        intervals=[Interval("chr1", 0, 1000)],
    )
    _, _, dropout_stats, _, _ = _collate(itc, [])

    study = dropout_stats.per_study["StudyA"]
    assert study.total_samples == 2
    assert study.samples_with_any_mutation == 0
    assert study.covered_unique_variants == 0


# ===========================================================================
# Attrition: variants outside all panel coverage
# ===========================================================================

def test_attrition_variant_outside_coverage() -> None:
    """A mutation at a position outside all coverage intervals goes to uncovered_unique_variants."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "StudyA")],
        intervals=[Interval("chr1", 0, 1000)],
    )
    mutations = [
        Mutation("chr1", 500, "A", "T", "S1"),   # inside: VCF 500 → BED 499, within [0, 1000)
        Mutation("chr1", 5000, "G", "C", "S1"),  # outside: VCF 5000 → BED 4999
    ]
    _, uncovered, dropout_stats, _, _ = _collate(itc, mutations)

    assert dropout_stats.uncovered_unique_variants == 1
    assert dropout_stats.covered_unique_variants == 1
    assert len(uncovered) == 1
    assert uncovered[0].start == 5000
    assert uncovered[0].contig == "chr1"


def test_attrition_variant_outside_coverage_different_contig() -> None:
    """A mutation on a contig not in the coverage file is uncovered."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "StudyA")],
        intervals=[Interval("chr1", 0, 1_000_000)],
    )
    mutations = [
        Mutation("chr1", 500_000, "A", "T", "S1"),   # on covered contig
        Mutation("chr22", 500_000, "G", "C", "S1"),  # on uncovered contig
    ]
    _, uncovered, dropout_stats, _, _ = _collate(itc, mutations)

    assert dropout_stats.uncovered_unique_variants == 1
    assert uncovered[0].contig == "chr22"


# ===========================================================================
# Attrition: sample with mutations all outside its panel
# ===========================================================================

def test_attrition_sample_all_mutations_outside_coverage() -> None:
    """A sample whose every mutation is outside its study's panel contributes to samples_with_any_mutation
    but not samples_with_covered_mutation."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[
            Sample("S1", "LUAD", "StudyA"),  # mutation inside panel
            Sample("S2", "LUAD", "StudyA"),  # mutation outside panel
        ],
        intervals=[Interval("chr1", 0, 1000)],
    )
    mutations = [
        Mutation("chr1", 500, "A", "T", "S1"),    # inside
        Mutation("chr1", 9000, "G", "C", "S2"),   # outside
    ]
    _, _, dropout_stats, _, _ = _collate(itc, mutations)

    study = dropout_stats.per_study["StudyA"]
    assert study.samples_with_any_mutation == 2       # both appear in mutations
    assert study.samples_with_covered_mutation == 1   # only S1 has a covered mutation
    # The outside mutation still counts as an uncovered variant
    assert dropout_stats.uncovered_unique_variants == 1


# ===========================================================================
# Attrition: carrier/coverage mismatch
# ===========================================================================

def test_attrition_carrier_coverage_mismatch() -> None:
    """A variant position covered by StudyA but carried only by a StudyB sample is a mismatch.

    StudyA covers chr1:100-200 (sample S1).
    StudyB covers chr2 only (sample S2).
    S2 carries a variant at chr1:150 — chr1:150 is covered (by StudyA) but the
    carrier (S2) is not in StudyA, so no covered carrier exists → mismatch.
    """
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "StudyA")],
        intervals=[Interval("chr1", 100, 200)],
    )
    itc.add_study(
        samples=[Sample("S2", "LUAD", "StudyB")],
        intervals=[Interval("chr2", 0, 1000)],
    )
    # S2 carries a mutation on chr1, which StudyB does not cover
    mutations = [Mutation("chr1", 150, "A", "T", "S2")]
    _, uncovered, dropout_stats, _, _ = _collate(itc, mutations)

    assert dropout_stats.uncovered_carrier_mismatch == 1
    assert dropout_stats.covered_unique_variants == 0
    assert len(uncovered) == 1


def test_attrition_carrier_coverage_mismatch_partial() -> None:
    """When some carriers have coverage and some don't, the variant IS covered (no mismatch)."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "StudyA")],
        intervals=[Interval("chr1", 100, 200)],
    )
    itc.add_study(
        samples=[Sample("S2", "LUAD", "StudyB")],
        intervals=[Interval("chr2", 0, 1000)],
    )
    # Both S1 (covered at chr1) and S2 (not covered at chr1) carry the variant
    mutations = [
        Mutation("chr1", 150, "A", "T", "S1"),  # S1 is in StudyA which covers chr1
        Mutation("chr1", 150, "A", "T", "S2"),  # S2 is in StudyB which doesn't cover chr1
    ]
    rows, _, dropout_stats, _, _ = _collate(itc, mutations)

    # Variant is covered because S1 carries it with coverage
    assert dropout_stats.uncovered_carrier_mismatch == 0
    assert dropout_stats.covered_unique_variants == 1
    assert len(rows) == 1
    # Only S1 contributes to the variant count (S2 is not covered)
    assert rows[0].study_variant_counts == [1]


# ===========================================================================
# Attrition: combined scenario
# ===========================================================================

def test_attrition_combined_all_reasons(tmp_path: Path) -> None:
    """Single run that exercises every attrition counter simultaneously."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[
            Sample("S1", "LUAD", "StudyA"),  # normal sample with covered mutation
            Sample("S2", "LUAD", "StudyA"),  # no mutations at all
            Sample("S3", "", "StudyA"),      # blank oncotree
            Sample("S4", "LUAD", "StudyA"),  # mutations all outside panel
        ],
        intervals=[Interval("chr1", 0, 1000)],
    )
    itc.add_study(
        samples=[Sample("S5", "LUAD", "StudyB")],
        intervals=[Interval("chr2", 0, 1000)],  # StudyB only covers chr2
    )
    mutations = [
        Mutation("chr1", 500, "A", "T", "S1"),     # covered: contributes to atlas
        Mutation("chr1", 9000, "G", "C", "S4"),    # outside StudyA's panel → uncovered
        Mutation("chr1", 150, "C", "T", "S5"),     # chr1 covered by StudyA but S5 is StudyB → mismatch
        Mutation("chr3", 200, "T", "A", "GHOST"),  # unknown sample (chr3 not covered by anyone)
    ]
    _, uncovered, dropout_stats, _, _ = _collate(itc, mutations)

    # Unknown sample
    assert dropout_stats.unknown_mutation_records == 1
    assert dropout_stats.unknown_samples_in_mutations == 1

    # Missing oncotree (S3)
    assert dropout_stats.samples_missing_oncotree.get("StudyA") == 1

    # Sample with no mutations (S2)
    study_a = dropout_stats.per_study["StudyA"]
    assert study_a.total_samples == 4
    assert study_a.samples_with_any_mutation == 2   # S1 and S4 appear in mutations
    assert study_a.samples_with_covered_mutation == 1  # only S1

    # Variant outside panel (S4's mutation at chr1:9000)
    outside = [u for u in uncovered if u.start == 9000]
    assert len(outside) == 1

    # Carrier/coverage mismatch (S5 at chr1:150)
    assert dropout_stats.uncovered_carrier_mismatch == 1

    # One variant makes it through
    assert dropout_stats.covered_unique_variants == 1
