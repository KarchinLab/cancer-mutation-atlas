"""Tests for file I/O functions."""

from pathlib import Path

from cancer_mutation_atlas.io import read_coverage, read_manifest, read_mutations, read_samples
from cancer_mutation_atlas.model import Interval, Mutation


def test_read_coverage(basic_test_dir: Path) -> None:
    intervals = read_coverage(basic_test_dir / "studyA" / "coverage.bed")
    assert len(intervals) == 2
    # Coordinates should be returned exactly as in the BED file (0-based half-open),
    # with no index correction applied by the reader.
    assert intervals[0] == Interval("chr7", 140719326, 140924929)
    assert intervals[1] == Interval("chr12", 25205245, 25250929)


def test_read_mutations(basic_test_dir: Path) -> None:
    muts = read_mutations(basic_test_dir / "studyA" / "mutations.tsv")
    assert len(muts) == 3
    # Coordinates should be returned exactly as in the file (VCF 1-based),
    # with no index correction applied by the reader.
    assert muts[0] == Mutation("chr7", 140753336, "A", "T", "SA001")
    assert muts[1] == Mutation("chr7", 140753336, "A", "T", "SA002")
    assert muts[2] == Mutation("chr12", 25245347, "C", "T", "SA001")


def test_read_samples(basic_test_dir: Path) -> None:
    samples = read_samples(basic_test_dir / "studyA" / "samples.tsv")
    assert len(samples) == 3
    s = samples[0]
    assert s.sample_id == "SA001"
    assert s.oncotree == "LUAD"
    assert s.study == "StudyA"


def test_read_manifest(basic_test_dir: Path) -> None:
    manifest = read_manifest(basic_test_dir / "manifest.json")
    assert manifest["name"] == "basic"
    assert len(manifest["studies"]) == 2
    # Paths should be resolved to absolute Path objects
    for study in manifest["studies"]:
        assert isinstance(study["coverage"], Path)
        assert study["coverage"].exists()
        assert isinstance(study["mutations"], Path)
        assert study["mutations"].exists()
        assert isinstance(study["samples"], Path)
        assert study["samples"].exists()
