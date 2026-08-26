"""Tests for file I/O functions."""

from pathlib import Path

from cancer_mutation_atlas.io import (
    compute_liftover_stats,
    read_coverage,
    read_manifest,
    read_mutations,
    read_prep_stats,
    read_samples,
    write_oc_input,
    write_prep_stats,
    write_uncovered,
)
from cancer_mutation_atlas.model import Interval, Mutation, StudyPrepStats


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


def test_write_read_prep_stats_roundtrip(tmp_path: Path) -> None:
    stats = StudyPrepStats(
        study="TEST",
        input_mutation_records=1000,
        output_mutation_records=950,
        dropped_mutation_records={"liftover_unmapped": 50},
        input_samples=100,
        output_samples=95,
        dropped_samples={"no_vcf": 5},
    )
    path = tmp_path / "prep_stats.json"
    write_prep_stats(path, stats)
    loaded = read_prep_stats(path)
    assert loaded == stats


def test_prep_stats_roundtrip_with_sample_warnings(tmp_path: Path) -> None:
    stats = StudyPrepStats(
        study="TEST",
        input_mutation_records=1000,
        output_mutation_records=950,
        dropped_mutation_records={"liftover_unmapped": 50},
        input_samples=100,
        output_samples=100,
        dropped_samples={},
        sample_warnings={"maf_missing_from_disk": 5, "maf_empty_no_calls": 2},
    )
    path = tmp_path / "prep_stats.json"
    write_prep_stats(path, stats)
    assert read_prep_stats(path) == stats


def test_read_prep_stats_without_sample_warnings_key(tmp_path: Path) -> None:
    # prep_stats.json written before sample_warnings existed must still load.
    path = tmp_path / "prep_stats.json"
    path.write_text(
        '{"study": "OLD", "input_mutation_records": 10,'
        ' "output_mutation_records": 9, "dropped_mutation_records": {},'
        ' "input_samples": 3, "output_samples": 3, "dropped_samples": {}}'
    )
    assert read_prep_stats(path).sample_warnings == {}


def test_write_oc_input_deduplicates(tmp_path: Path) -> None:
    atlas = tmp_path / "atlas.tsv"
    atlas.write_text(
        "contig\tstart\tref\talt\tother\n"
        "chr1\t100\tA\tT\tfoo\n"
        "chr1\t100\tA\tT\tbar\n"   # duplicate — should be dropped
        "chr2\t200\tG\tC\tbaz\n"
    )
    out = tmp_path / "oc_input.tsv"
    write_oc_input(atlas, out)
    lines = out.read_text().splitlines()
    assert len(lines) == 2
    assert lines[0] == "chr1\t100\t+\tA\tT"
    assert lines[1] == "chr2\t200\t+\tG\tC"


def test_write_uncovered_empty_still_creates_header(tmp_path: Path) -> None:
    path = tmp_path / "uncovered.tsv"
    write_uncovered(path, [])
    assert path.read_text() == "contig\tstart\tref\talt\tcarriers\n"


def test_compute_liftover_stats(tmp_path: Path) -> None:
    before = tmp_path / "before.bed"
    before.write_text(
        "chr1\t0\t1000\tPANEL_A\n"
        "chr1\t1000\t2000\tPANEL_A\n"
        "chr2\t0\t500\tPANEL_B\n"
    )
    unmapped = tmp_path / "unmapped.bed"
    unmapped.write_text(
        "# liftOver comment line — should be skipped\n"
        "chr1\t500\t1000\tPANEL_A\n"   # 500 bp lost from PANEL_A
    )
    stats = compute_liftover_stats("STUDY_X", before, unmapped)

    assert stats.study == "STUDY_X"
    assert stats.total_bp_before == 2500   # 1000 + 1000 + 500
    assert stats.total_bp_lost == 500
    assert stats.total_bp_after == 2000
    assert stats.panels["PANEL_A"].bp_before == 2000
    assert stats.panels["PANEL_A"].bp_lost == 500
    assert stats.panels["PANEL_A"].bp_after == 1500
    assert abs(stats.panels["PANEL_A"].pct_lost - 25.0) < 0.01
    assert stats.panels["PANEL_B"].bp_before == 500
    assert stats.panels["PANEL_B"].bp_lost == 0
    assert stats.panels["PANEL_B"].pct_lost == 0.0
