"""Tests for core data structures."""

import pytest

from cancer_mutation_atlas.model import Interval, IntervalTreeCounts, Sample


def make_itc() -> IntervalTreeCounts:
    """Build a small IntervalTreeCounts for testing."""
    itc = IntervalTreeCounts()
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1"), Sample("S2", "COAD", "Study1")],
        intervals=[Interval("chr1", 100, 200)],
    )
    return itc


def test_add_study_metadata() -> None:
    itc = make_itc()
    assert len(itc.sample_metadata) == 2
    assert itc.get_metadata("S1").oncotree == "LUAD"
    assert itc.get_metadata("S1").study == "Study1"


def test_duplicate_sample_raises() -> None:
    itc = make_itc()
    with pytest.raises(ValueError, match="Duplicate sample identifier"):
        itc.add_study(
            samples=[Sample("S1", "SKCM", "Study2")],
            intervals=[Interval("chr1", 100, 200)],
        )


def test_samples_at_covered_position() -> None:
    itc = make_itc()
    # Position 150 is within [100, 200)
    samples = itc.samples_at("chr1", 150)
    assert samples == {"S1", "S2"}


def test_samples_at_start_boundary() -> None:
    itc = make_itc()
    # Start of interval is inclusive
    samples = itc.samples_at("chr1", 100)
    assert samples == {"S1", "S2"}


def test_samples_at_end_boundary() -> None:
    itc = make_itc()
    # End of interval is exclusive (half-open)
    samples = itc.samples_at("chr1", 200)
    assert samples == set()


def test_samples_at_uncovered_contig() -> None:
    itc = make_itc()
    samples = itc.samples_at("chrX", 150)
    assert samples == set()


def test_samples_at_uncovered_position() -> None:
    itc = make_itc()
    samples = itc.samples_at("chr1", 50)
    assert samples == set()


def test_multiple_studies_merge() -> None:
    itc = make_itc()
    itc.add_study(
        samples=[Sample("S3", "SKCM", "Study2")],
        intervals=[Interval("chr1", 150, 300)],
    )
    # Position 175 is covered by both studies
    samples = itc.samples_at("chr1", 175)
    assert samples == {"S1", "S2", "S3"}
    # Position 250 is only covered by Study2
    samples = itc.samples_at("chr1", 250)
    assert samples == {"S3"}
