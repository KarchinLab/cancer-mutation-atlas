"""Tests for core data structures."""

import pytest

from cancer_mutation_atlas.model import (
    CoverageIndex,
    Interval,
    PatientUnit,
    Sample,
    make_unit_id,
)

#: The index is keyed by patient unit, not by sample id.
_u = make_unit_id


def make_itc() -> CoverageIndex:
    """Build a small CoverageIndex for testing."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1"), Sample("S2", "COAD", "Study1")],
        intervals=[Interval("chr1", 100, 200)],
    )
    return itc


def test_add_study_metadata() -> None:
    itc = make_itc()
    assert len(itc.patient_metadata) == 2
    assert itc.get_metadata(_u("S1", "LUAD")).oncotree == "LUAD"
    assert itc.get_metadata(_u("S1", "LUAD")).study == "Study1"
    assert itc.get_metadata(_u("S1", "LUAD")).patient == "S1"


def test_duplicate_patient_unit_raises() -> None:
    itc = make_itc()
    with pytest.raises(ValueError, match="Duplicate patient unit"):
        itc.add_study(
            samples=[Sample("S1", "LUAD", "Study2")],
            intervals=[Interval("chr1", 100, 200)],
            label="other",
        )


def test_aggregate_at_covered_position() -> None:
    itc = make_itc()
    oc, sc = itc.aggregate_at("chr1", 150)
    assert oc == {"LUAD": 1, "COAD": 1}
    assert sc == {"Study1": 2}


def test_aggregate_at_start_boundary() -> None:
    itc = make_itc()
    oc, sc = itc.aggregate_at("chr1", 100)
    assert oc == {"LUAD": 1, "COAD": 1}
    assert sc == {"Study1": 2}


def test_aggregate_at_end_boundary() -> None:
    itc = make_itc()
    # End of interval is exclusive (half-open)
    oc, sc = itc.aggregate_at("chr1", 200)
    assert oc == {}
    assert sc == {}


def test_aggregate_at_uncovered_contig() -> None:
    itc = make_itc()
    oc, sc = itc.aggregate_at("chrX", 150)
    assert oc == {}
    assert sc == {}


def test_aggregate_at_uncovered_position() -> None:
    itc = make_itc()
    oc, sc = itc.aggregate_at("chr1", 50)
    assert oc == {}
    assert sc == {}


def test_is_covered_inside_interval() -> None:
    itc = make_itc()
    assert itc.is_covered(_u("S1", "LUAD"), "chr1", 150) is True
    assert itc.is_covered(_u("S2", "COAD"), "chr1", 150) is True


def test_is_covered_at_boundaries() -> None:
    itc = make_itc()
    assert itc.is_covered(_u("S1", "LUAD"), "chr1", 100) is True   # inclusive start
    assert itc.is_covered(_u("S1", "LUAD"), "chr1", 200) is False  # exclusive end


def test_is_covered_wrong_contig() -> None:
    itc = make_itc()
    assert itc.is_covered(_u("S1", "LUAD"), "chrX", 150) is False


def test_is_covered_outside_interval() -> None:
    itc = make_itc()
    assert itc.is_covered(_u("S1", "LUAD"), "chr1", 50) is False


def test_is_covered_unknown_patient() -> None:
    itc = make_itc()
    assert itc.is_covered(_u("S99", "LUAD"), "chr1", 150) is False


def test_multiple_studies_aggregate() -> None:
    itc = make_itc()
    itc.add_study(
        samples=[Sample("S3", "SKCM", "Study2")],
        intervals=[Interval("chr1", 150, 300)],
    )
    # Position 175 is covered by both studies
    oc, sc = itc.aggregate_at("chr1", 175)
    assert oc == {"LUAD": 1, "COAD": 1, "SKCM": 1}
    assert sc == {"Study1": 2, "Study2": 1}

    # Position 250 is only covered by Study2
    oc, sc = itc.aggregate_at("chr1", 250)
    assert oc == {"SKCM": 1}
    assert sc == {"Study2": 1}


def test_is_covered_respects_group_boundaries() -> None:
    """S1 (Study1) and S3 (Study2) have different coverage regions; is_covered must not mix them."""
    itc = make_itc()  # S1/S2 covered chr1:100-200
    itc.add_study(
        samples=[Sample("S3", "SKCM", "Study2")],
        intervals=[Interval("chr1", 150, 300)],
    )
    # S3 is only covered by chr1:150-300, not chr1:100-149
    assert itc.is_covered(_u("S3", "SKCM"), "chr1", 120) is False
    assert itc.is_covered(_u("S3", "SKCM"), "chr1", 160) is True
    # S1 is only covered by chr1:100-200, not chr1:200-299
    assert itc.is_covered(_u("S1", "LUAD"), "chr1", 250) is False
    assert itc.is_covered(_u("S1", "LUAD"), "chr1", 150) is True


def test_overlapping_intervals_in_one_group_count_once() -> None:
    """A design whose BED overlaps itself assays those bases once, not twice."""
    itc = CoverageIndex()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1")],
        intervals=[Interval("chr1", 100, 200), Interval("chr1", 150, 250)],
    )
    oc, sc = itc.aggregate_at("chr1", 175)   # inside both intervals
    assert oc == {"LUAD": 1}
    assert sc == {"Study1": 1}
    # ... and the coverage size is the merged span, not the sum of the two.
    assert itc.coverage_bp_by_study() == {"Study1": 150}


def test_patient_unit_panels_must_have_coverage() -> None:
    """A unit naming a panel with no registered design is an error, not a silent gap."""
    itc = CoverageIndex()
    itc.add_coverage("Study1", [Interval("chr1", 100, 200)], panel="alpha")
    unit = PatientUnit(
        patient="P1", oncotree="LUAD", study="Study1",
        panels=frozenset({"beta"}), sample_ids=("S1",),
    )
    with pytest.raises(ValueError, match="no registered coverage design"):
        itc.add_patients([unit])
