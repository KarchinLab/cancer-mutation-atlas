"""Tests for the collation algorithm."""

import logging
from collections import Counter
from pathlib import Path

import pytest

from cancer_mutation_atlas.collate import (
    _add_study,
    _tmb_distribution,
    _wilson_lower,
    collapse_to_patients,
    collate,
    compute_atlas_stats,
    partition_by_oncotree,
)
from cancer_mutation_atlas.io import read_coverage, read_samples
from cancer_mutation_atlas.model import (
    CoverageIndex,
    Interval,
    Mutation,
    Sample,
    make_unit_id,
)

#: collate() consumes mutations keyed by patient unit, not by sample -- these
#: tests name the unit the way collapse_to_patients would.
_u = make_unit_id


def _collate_with_atlas_stats(itc, mutations):
    """Helper: run collate + compute_atlas_stats, return (rows, uncovered, dropout_stats, atlas_stats)."""
    rows, uncovered, dropout_stats, patient_rows, patient_coverage = collate(itc, mutations)
    patient_variant_counts = Counter((r.patient, r.oncotree) for r in patient_rows)
    atlas_stats = compute_atlas_stats(
        rows=rows,
        patient_coverage=patient_coverage,
        patient_variant_counts=patient_variant_counts,
        oncotree_patient_counts=dropout_stats.oncotree_patient_counts,
        patients_below_min_tmb_coverage=dropout_stats.patients_below_min_tmb_coverage,
    )
    return rows, uncovered, dropout_stats, atlas_stats


def test_collate_single_variant() -> None:
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1"), Sample("S2", "LUAD", "Study1")],
        intervals=[Interval("chr1", 100, 200)],
    )
    # VCF 1-based position 150 -> BED 0-based 149, within [100, 200)
    mutations = [Mutation("chr1", 150, "A", "T", _u("S1", "LUAD"))]

    rows, *_ = collate(itc, mutations)
    assert len(rows) == 1

    row = rows[0]
    assert row.contig == "chr1"
    assert row.start == 150
    assert row.oncotree_types == ["LUAD"]
    assert row.oncotree_variant_counts == [1]
    assert row.oncotree_patient_counts == [2]
    assert row.studies == ["Study1"]
    assert row.study_variant_counts == [1]
    assert row.study_patient_counts == [2]


def test_collate_multiple_carriers_grouped() -> None:
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1"), Sample("S2", "LUAD", "Study1")],
        intervals=[Interval("chr1", 100, 200)],
    )
    # Same variant in two samples should be grouped
    mutations = [
        Mutation("chr1", 150, "A", "T", _u("S1", "LUAD")),
        Mutation("chr1", 150, "A", "T", _u("S2", "LUAD")),
    ]

    rows, *_ = collate(itc, mutations)
    assert len(rows) == 1
    assert rows[0].oncotree_variant_counts == [2]
    assert rows[0].oncotree_patient_counts == [2]


def test_collate_output_sorted_by_coordinate() -> None:
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1")],
        intervals=[Interval("chr1", 0, 1000), Interval("chr2", 0, 1000)],
    )
    # Mutations in reverse order
    mutations = [
        Mutation("chr2", 500, "G", "A", _u("S1", "LUAD")),
        Mutation("chr1", 100, "C", "T", _u("S1", "LUAD")),
    ]

    rows, *_ = collate(itc, mutations)
    assert len(rows) == 2
    assert rows[0].contig == "chr1"
    assert rows[1].contig == "chr2"


def test_collate_skips_variant_outside_coverage() -> None:
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1")],
        intervals=[Interval("chr1", 100, 200)],
    )
    # VCF position 500 -> BED 499, outside [100, 200)
    mutations = [Mutation("chr1", 500, "A", "T", _u("S1", "LUAD"))]

    rows, *_ = collate(itc, mutations)
    assert len(rows) == 0


def test_collate_labels_sorted_lexicographically() -> None:
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "SKCM", "StudyB")],
        intervals=[Interval("chr1", 0, 1000)],
    )
    itc.add_study(
        samples=[Sample("S2", "LUAD", "StudyA")],
        intervals=[Interval("chr1", 0, 1000)],
    )
    mutations = [
        Mutation("chr1", 500, "A", "T", _u("S1", "SKCM")),
        Mutation("chr1", 500, "A", "T", _u("S2", "LUAD")),
    ]

    rows, *_ = collate(itc, mutations)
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


def _panelled_study(study: dict) -> tuple[CoverageIndex, list]:
    """Read a panelled study's files the way load_studies does, up to _add_study."""
    samples = read_samples(study["samples"], panel_col="panel")
    intervals = read_coverage(study["coverage"], panel_col=3)
    units = collapse_to_patients(samples, [], "StudyX").units
    itc = CoverageIndex()
    _add_study(itc, "StudyX", units, intervals, panelled=True)
    return itc, units


def test_panel_unknown_panel_raises(tmp_path: Path) -> None:
    """Samples referencing a panel not in the coverage file should raise ValueError."""
    study = _write_panel_files(
        tmp_path,
        samples_lines=[
            "sample\tpatient\toncotree\tstudy\tpanel",
            "S1\tP1\tLUAD\tStudyX\talpha",
            "S2\tP2\tLUAD\tStudyX\tbeta",
        ],
        coverage_lines=[
            "chr1\t100\t200\talpha",
        ],
    )
    with pytest.raises(ValueError, match="unknown panels: beta"):
        _panelled_study(study)


def test_panel_unused_coverage_panel_warns(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """Coverage panels not referenced by any sample should produce a warning."""
    study = _write_panel_files(
        tmp_path,
        samples_lines=[
            "sample\tpatient\toncotree\tstudy\tpanel",
            "S1\tP1\tLUAD\tStudyX\talpha",
        ],
        coverage_lines=[
            "chr1\t100\t200\talpha",
            "chr2\t300\t400\tbeta",
        ],
    )
    with caplog.at_level(logging.WARNING):
        _panelled_study(study)
    assert "beta" in caplog.text


def test_samples_file_without_patient_column_raises(tmp_path: Path) -> None:
    """A study that omits the patient column fails loudly, not by counting samples."""
    study = _write_panel_files(
        tmp_path,
        samples_lines=[
            "sample\toncotree\tstudy\tpanel",
            "S1\tLUAD\tStudyX\talpha",
        ],
        coverage_lines=["chr1\t100\t200\talpha"],
    )
    with pytest.raises(ValueError, match="no 'patient' column"):
        read_samples(study["samples"], panel_col="panel")


# --- Wilson lower bound tests ------------------------------------------------

def test_wilson_lower_zero_n() -> None:
    assert _wilson_lower(0, 0) == 0.0


def test_wilson_lower_penalizes_small_n() -> None:
    # Both are 100% observed fraction, but n=1 has far more uncertainty than n=100.
    assert _wilson_lower(1, 1) < _wilson_lower(100, 100)


def test_wilson_lower_beats_high_raw_fraction_at_tiny_n() -> None:
    # 100/200 (50% fraction, large n) should rank above 1/1 (100% fraction, n=1).
    assert _wilson_lower(1, 1) < _wilson_lower(100, 200)


def test_wilson_lower_below_raw_fraction() -> None:
    # Lower bound must always be <= the observed proportion.
    for k, n in [(1, 10), (5, 10), (50, 100), (99, 100)]:
        assert _wilson_lower(k, n) <= k / n


# --- _tmb_distribution tests -------------------------------------------------

def test_tmb_distribution_empty_returns_none() -> None:
    assert _tmb_distribution([]) is None


def test_tmb_distribution_single_value() -> None:
    result = _tmb_distribution([5.0])
    assert result is not None
    assert result.n_patients == 1
    assert result.min == result.max == result.median == result.mean == pytest.approx(5.0)


def test_tmb_distribution_summary_stats() -> None:
    result = _tmb_distribution([2.0, 4.0, 6.0])
    assert result is not None
    assert result.n_patients == 3
    assert result.min == pytest.approx(2.0)
    assert result.max == pytest.approx(6.0)
    assert result.median == pytest.approx(4.0)
    assert result.mean == pytest.approx(4.0)


# --- TMB integration into collate() -----------------------------------------

def test_collate_stats_tmb_computed() -> None:
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1"), Sample("S2", "LUAD", "Study1")],
        intervals=[Interval("chr1", 0, 1_000_000)],  # exactly 1 Mb
    )
    # S1 carries two variants, S2 carries one → TMBs are 2.0 and 1.0 muts/Mb.
    mutations = [
        Mutation("chr1", 500_000, "A", "T", _u("S1", "LUAD")),
        Mutation("chr1", 800_000, "G", "C", _u("S1", "LUAD")),
        Mutation("chr1", 500_000, "A", "T", _u("S2", "LUAD")),
    ]
    _, _, _, atlas_stats = _collate_with_atlas_stats(itc, mutations)
    tmb = atlas_stats.per_study["Study1"].tmb_per_mb
    assert tmb is not None
    assert tmb.n_patients == 2
    assert tmb.min == pytest.approx(1.0)
    assert tmb.max == pytest.approx(2.0)
    assert tmb.median == pytest.approx(1.5)


def test_collate_stats_tmb_uses_per_sample_panel_size() -> None:
    """Samples on different panels must be divided by their own panel's bp, not the study total."""
    itc = CoverageIndex()
    # Two panels added as separate add_study calls (as _add_study does for a
    # panelled study).  Panel A: 1 Mb.  Panel B: 2 Mb.
    itc.add_study(
        samples=[Sample("A1", "LUAD", "Study1", panel="A")],
        intervals=[Interval("chr1", 0, 1_000_000)],
        label="A",
    )
    itc.add_study(
        samples=[Sample("B1", "LUAD", "Study1", panel="B")],
        intervals=[Interval("chr1", 0, 2_000_000)],
        label="B",
    )
    # A1 has 1 mutation over 1 Mb → 1.0 muts/Mb.
    # B1 has 1 mutation over 2 Mb → 0.5 muts/Mb.
    # If incorrectly using the study total (3 Mb) both would be ≈ 0.33 muts/Mb.
    mutations = [
        Mutation("chr1", 500_000, "A", "T", _u("A1", "LUAD")),
        Mutation("chr1", 500_000, "A", "T", _u("B1", "LUAD")),
    ]
    _, _, _, atlas_stats = _collate_with_atlas_stats(itc, mutations)
    tmb = atlas_stats.per_study["Study1"].tmb_per_mb
    assert tmb is not None
    assert tmb.min == pytest.approx(0.5)
    assert tmb.max == pytest.approx(1.0)


def test_collate_stats_tmb_none_when_no_coverage_bp() -> None:
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1")],
        intervals=[],  # no coverage → coverage_bp == 0 → no TMB
    )
    mutations = [Mutation("chr1", 500, "A", "T", _u("S1", "LUAD"))]
    _, _, _, atlas_stats = _collate_with_atlas_stats(itc, mutations)
    assert atlas_stats.per_study["Study1"].tmb_per_mb is None


# --- Top-variant Wilson sort order ------------------------------------------

def test_top_variants_wilson_sort_deprioritizes_small_n() -> None:
    """A 100% variant seen in 1 sample should rank below a 50% variant seen in 200 samples."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample(f"A{i}", "LUAD", "StudyA") for i in range(200)],
        intervals=[Interval("chr1", 0, 100_000)],
    )
    itc.add_study(
        samples=[Sample("B1", "LUAD", "StudyB")],
        intervals=[Interval("chr2", 0, 100_000)],
    )
    mutations = (
        [Mutation("chr1", 50_000, "A", "T", _u(f"A{i}", "LUAD")) for i in range(100)]  # 100/200
        + [Mutation("chr2", 50_000, "G", "C", _u("B1", "LUAD"))]                        # 1/1
    )
    _, _, _, atlas_stats = _collate_with_atlas_stats(itc, mutations)

    assert len(atlas_stats.top_variants) == 2
    # chr1 (100/200, Wilson lower ≈ 0.43) should outrank chr2 (1/1, Wilson lower ≈ 0.21).
    assert atlas_stats.top_variants[0].contig == "chr1"
    assert atlas_stats.top_variants[1].contig == "chr2"


# ---------------------------------------------------------------------------
# Combined attrition scenario
# ---------------------------------------------------------------------------

def test_attrition_combined_all_reasons() -> None:
    """Every attrition counter fires in a single collate call."""
    # Samples with invalid OncoTree codes are excluded before indexing
    # (see partition_by_oncotree); the blank S3 never enters the index and is
    # reported via the excluded_oncotree argument instead.
    itc = CoverageIndex()
    itc.add_study(
        samples=[
            Sample("S1", "LUAD", "StudyA"),  # covered mutation → makes it into atlas
            Sample("S2", "LUAD", "StudyA"),  # no mutations at all
            Sample("S4", "LUAD", "StudyA"),  # mutations outside panel
        ],
        intervals=[Interval("chr1", 0, 1000)],
    )
    itc.add_study(
        samples=[Sample("S5", "LUAD", "StudyB")],
        intervals=[Interval("chr2", 0, 1000)],
    )
    mutations = [
        Mutation("chr1", 500, "A", "T", _u("S1", "LUAD")),    # inside StudyA -> covered
        Mutation("chr1", 9000, "G", "C", _u("S4", "LUAD")),   # outside StudyA -> uncovered_unique_variants
        Mutation("chr1", 150, "C", "T", _u("S5", "LUAD")),    # chr1 covered by StudyA but S5 in StudyB -> mismatch
        Mutation("chr3", 200, "T", "A", "GHOST"), # unknown sample
    ]
    _, uncovered, dropout_stats, _, _ = collate(
        itc, mutations, excluded_oncotree={"StudyA": 1}
    )

    assert dropout_stats.unknown_mutation_records == 1
    assert dropout_stats.unknown_samples_in_mutations == 1
    assert dropout_stats.samples_missing_oncotree.get("StudyA") == 1

    study_a = dropout_stats.per_study["StudyA"]
    assert study_a.total_patients == 3    # S3 excluded for blank oncotree
    assert study_a.patients_with_any_mutation == 2    # S1 and S4 appear in mutations
    assert study_a.patients_with_covered_mutation == 1  # only S1

    assert any(u.start == 9000 for u in uncovered)  # S4's outside mutation
    assert dropout_stats.uncovered_carrier_mismatch == 1  # S5 at chr1:150
    assert dropout_stats.covered_unique_variants == 1


# ---------------------------------------------------------------------------
# OncoTree validity filtering
# ---------------------------------------------------------------------------

def test_partition_by_oncotree_excludes_blank_and_unrecognized() -> None:
    """Blank and not-in-taxonomy codes are excluded; valid codes are kept."""
    valid_codes = {"LUAD", "SKCM"}
    samples = [
        Sample("S1", "LUAD", "StudyA"),   # valid
        Sample("S2", "", "StudyA"),       # blank → excluded
        Sample("S3", "  ", "StudyA"),     # whitespace → excluded
        Sample("S4", "ZZZZ", "StudyA"),   # unrecognized → excluded
        Sample("S5", "SKCM", "StudyB"),   # valid
        Sample("S6", "BOGUS", "StudyB"),  # unrecognized → excluded
    ]
    kept, excluded = partition_by_oncotree(samples, valid_codes)

    assert [s.sample_id for s in kept] == ["S1", "S5"]
    assert excluded == {"StudyA": 3, "StudyB": 1}


def test_partition_by_oncotree_no_taxonomy_excludes_only_blank() -> None:
    """Without a taxonomy, only blank/whitespace codes are excluded."""
    samples = [
        Sample("S1", "LUAD", "StudyA"),
        Sample("S2", "ANYTHING", "StudyA"),  # kept — no taxonomy to reject it
        Sample("S3", "", "StudyA"),          # blank → excluded
    ]
    kept, excluded = partition_by_oncotree(samples, None)

    assert [s.sample_id for s in kept] == ["S1", "S2"]
    assert excluded == {"StudyA": 1}
