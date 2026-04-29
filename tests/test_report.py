"""Tests for HTML QC report generation."""

from pathlib import Path

from cancer_mutation_atlas.collate import collate
from cancer_mutation_atlas.io import read_collate_stats, write_stats
from cancer_mutation_atlas.model import CoverageIndex, Interval, Mutation, Sample
from cancer_mutation_atlas.report import generate_report


def _make_stats(with_coverage: bool = True):
    itc = CoverageIndex()
    intervals = [Interval("chr1", 0, 1_000_000)] if with_coverage else []
    itc.add_study(
        samples=[Sample("S1", "LUAD", "Study1"), Sample("S2", "LUAD", "Study1")],
        intervals=intervals,
    )
    mutations = [
        Mutation("chr1", 500_000, "A", "T", "S1"),
        Mutation("chr1", 800_000, "G", "C", "S1"),
        Mutation("chr1", 500_000, "A", "T", "S2"),
    ]
    _, _, stats, _ = collate(itc, mutations)
    return stats


def test_generate_report_creates_file(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(_make_stats(), out)
    assert out.exists()
    assert out.stat().st_size > 0


def test_generate_report_is_valid_html(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(_make_stats(), out)
    html = out.read_text()
    assert html.startswith("<!DOCTYPE html>")
    assert "</html>" in html


def test_generate_report_contains_all_sections(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(_make_stats(), out)
    html = out.read_text()
    for section_id in ("summary", "studies", "variant-types", "oncotree", "top-variants", "top-by-type"):
        assert f'id="{section_id}"' in html, f"Missing section: {section_id}"


def test_generate_report_includes_plotly_cdn(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(_make_stats(), out)
    assert "cdn.plot.ly" in out.read_text()


def test_generate_report_tmb_section_present_with_coverage(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(_make_stats(with_coverage=True), out)
    assert 'id="tmb"' in out.read_text()


def test_generate_report_tmb_section_absent_without_coverage(tmp_path: Path) -> None:
    # When coverage_bp == 0 for all studies, tmb_per_mb is None and the section is skipped.
    out = tmp_path / "report.html"
    generate_report(_make_stats(with_coverage=False), out)
    assert 'id="tmb"' not in out.read_text()


def test_generate_report_study_name_in_table(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(_make_stats(), out)
    assert "Study1" in out.read_text()


def test_read_collate_stats_roundtrip(tmp_path: Path) -> None:
    stats = _make_stats()
    json_path = tmp_path / "stats.json"
    write_stats(json_path, stats)
    loaded = read_collate_stats(json_path)

    assert loaded.covered_unique_variants == stats.covered_unique_variants
    assert loaded.uncovered_unique_variants == stats.uncovered_unique_variants
    assert set(loaded.per_study) == set(stats.per_study)
    s_orig = stats.per_study["Study1"]
    s_loaded = loaded.per_study["Study1"]
    assert s_loaded.total_samples == s_orig.total_samples
    assert s_loaded.covered_unique_variants == s_orig.covered_unique_variants
    assert s_loaded.variant_types.snp == s_orig.variant_types.snp
    assert s_loaded.tmb_per_mb is not None
    assert s_loaded.tmb_per_mb.median == s_orig.tmb_per_mb.median  # type: ignore[union-attr]
    assert len(loaded.top_variants) == len(stats.top_variants)
    assert loaded.variant_types.titv_ratio == stats.variant_types.titv_ratio
