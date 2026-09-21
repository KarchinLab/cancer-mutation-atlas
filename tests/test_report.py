"""Tests for HTML QC report generation."""

import re
import sqlite3
from collections import Counter
from html import unescape
from pathlib import Path

from cancer_mutation_atlas.collate import collapse_to_patients, collate, compute_atlas_stats
from cancer_mutation_atlas.germline import load_oc_gene_annotations
from cancer_mutation_atlas.io import (
    read_atlas_stats,
    read_dropout_stats,
    write_atlas_stats,
    write_dropout_stats,
)
from cancer_mutation_atlas.model import (
    CoverageIndex,
    GermlineFilterStats,
    Interval,
    Mutation,
    Sample,
    StudyPrepStats,
)
from cancer_mutation_atlas.report import _attrition_table, generate_report


def _make_stats(with_coverage: bool = True):
    """Return (dropout_stats, atlas_stats) for a simple two-patient study."""
    samples = [Sample("S1", "LUAD", "Study1"), Sample("S2", "LUAD", "Study1")]
    intervals = [Interval("chr1", 0, 1_000_000)] if with_coverage else []
    mutations = [
        Mutation("chr1", 500_000, "A", "T", "S1"),
        Mutation("chr1", 800_000, "G", "C", "S1"),
        Mutation("chr1", 500_000, "A", "T", "S2"),
    ]
    collapsed = collapse_to_patients(samples, mutations, "Study1")
    itc = CoverageIndex()
    itc.add_coverage("Study1", intervals)
    itc.add_patients(collapsed.units)

    rows, _, dropout_stats, patient_rows, patient_coverage = collate(
        itc, collapsed.mutations, collapse_stats={"Study1": collapsed.stats}
    )
    patient_variant_counts = Counter((r.patient, r.oncotree) for r in patient_rows)
    atlas_stats = compute_atlas_stats(
        rows=rows,
        patient_coverage=patient_coverage,
        patient_variant_counts=patient_variant_counts,
        oncotree_patient_counts=dropout_stats.oncotree_patient_counts,
        patients_below_min_tmb_coverage=dropout_stats.patients_below_min_tmb_coverage,
    )
    return dropout_stats, atlas_stats


def test_generate_report_creates_file(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(*_make_stats(), out)
    assert out.exists()
    assert out.stat().st_size > 0


def test_generate_report_includes_unresolved_hotspots(tmp_path: Path) -> None:
    qc = {
        "entries": [{"gene": "EGFR", "position": "790", "change": "M",
                     "sheet": "SNV-hotspots", "source_positions": "7:55249071_59",
                     "alleles": [], "issues": ["Unmapped"]}],
        "alleles": [], "total": 1, "found": 0, "missing": 1,
        "unresolved": 1, "all_found": False,
        "summary": {"SNV-hotspots": {"Unassessed": 1}},
    }
    out = tmp_path / "report.html"
    generate_report(*_make_stats(), out, hotspot_qc=qc, hotspot_artifact_rescued=7)
    html = out.read_text()
    assert 'href="#hotspots"' in html
    assert 'id="hotspots"' in html
    assert "Unmapped" not in html and "CHECK:" in html
    assert "Unassessed" in html and "hotspot_sites.tsv" in html
    assert "REBC artifacts" not in html


def test_generate_report_is_valid_html(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(*_make_stats(), out)
    html = out.read_text()
    assert html.startswith("<!DOCTYPE html>")
    assert "</html>" in html


def test_generate_report_contains_all_sections(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(*_make_stats(), out)
    html = out.read_text()
    for section_id in (
        "terminology", "summary", "attrition",
        "studies", "variant-types", "oncotree", "top-variants", "top-by-type",
    ):
        assert f'id="{section_id}"' in html, f"Missing section: {section_id}"


def test_generate_report_with_prep_stats(tmp_path: Path) -> None:
    """prep_stats causes terminology, attrition, and prep-detail sections to appear."""
    out = tmp_path / "report.html"
    ps = StudyPrepStats(
        study="Study1",
        input_mutation_records=500,
        output_mutation_records=450,
        dropped_mutation_records={"liftover_unmapped": 50},
        input_samples=20,
        output_samples=18,
        dropped_samples={"no_vcf": 2},
    )
    generate_report(*_make_stats(), out, prep_stats=[ps])
    html = out.read_text()
    assert 'id="terminology"' in html
    assert 'id="attrition"' in html
    assert 'id="prep-detail"' in html
    assert "liftover unmapped" in html
    assert "no vcf" in html


def test_prep_stats_sample_warnings_render_apart_from_drops(tmp_path: Path) -> None:
    """Samples kept-but-dataless are reported as warnings, not as drops.

    Regression for the contradiction where a study showed "In 1,148 -> Out
    1,148 (0 dropped)" alongside an "unreadable maf 5" row in the drop table.
    """
    out = tmp_path / "report.html"
    ps = StudyPrepStats(
        study="Study1",
        input_mutation_records=500,
        output_mutation_records=500,
        dropped_mutation_records={},
        input_samples=20,
        output_samples=20,
        dropped_samples={},
        sample_warnings={"maf_missing_from_disk": 5},
    )
    generate_report(*_make_stats(), out, prep_stats=[ps])
    html = out.read_text()
    assert "MAF missing from disk" in html
    assert "Kept, but no usable mutation data" in html
    # The drop table stays empty, agreeing with the 0-dropped In/Out line.
    assert "No drops recorded." in html


def test_attrition_pivots_shared_filters_and_separates_stages() -> None:
    prep = [
        StudyPrepStats("A & B", 1000, 900, {"low_depth": 100, "unmapped": 0}, 2, 2, {}),
        StudyPrepStats("C", 200, 150, {"unmapped": 50}, 1, 1, {}),
        StudyPrepStats("Empty", 0, 0, {"low_depth": 0}, 0, 0, {}),
    ]
    gf = GermlineFilterStats(
        total_input=2, removed_pon_gdc=0, removed_pon_gatk=1,
        removed_freq_gnomad4=0, removed_freq_alfa=0, removed_freq_regeneron=0,
        removed_freq_aou=0, removed_freq_esp6500=0, removed_freq_1000g=0,
        rescued_hotspot=0, total_retained=1,
    )
    html = _attrition_table(prep, _make_stats()[0], gf)
    tables = re.findall(r"<table\b[^>]*>(.*?)</table>", html)
    assert len(tables) == 3
    assert html.count('class="attrition-stage"') == 3
    rows = [
        [unescape(re.sub(r"<[^>]+>", "", cell))
         for cell in re.findall(r"<t[hd]\b[^>]*>(.*?)</t[hd]>", row)]
        for row in re.findall(r"<tr>(.*?)</tr>", tables[0])
    ]
    assert rows == [
        ["Study", "Variants In", "Variants Out", "low depth", "unmapped"],
        ["A & B", "1,000", "900", "100(10.0%)", "0(0.0%)"],
        ["C", "200", "150", "—", "50(25.0%)"],
        ["Empty", "0", "0", "0", "—"],
    ]
    assert "Collation — in" in tables[1]
    assert "Germline filter — in" not in tables[1]
    assert "Germline filter — out</td><td>1</td>" in tables[2]


def test_attrition_handles_missing_prep_and_germline_stats() -> None:
    html = _attrition_table([], _make_stats()[0], None)
    assert "No study preparation statistics recorded." in html
    assert html.count("<table") == 1
    assert "Collation — out" in html
    assert "3. Germline filter" not in html


def test_empty_mafs_produce_no_warning_at_all(tmp_path: Path) -> None:
    """An intact MAF with no variant rows is a zero, not a warning.

    CMA-68: all 5 of ALCHEMIST's "unreadable maf" samples turned out to be
    intact, md5-verified MAFs listing no variants.  The study rules no longer
    emit the key; a prep_stats.json written before that must not resurrect it
    under a "no usable mutation data" heading either.
    """
    out = tmp_path / "report.html"
    ps = StudyPrepStats(
        study="Study1",
        input_mutation_records=500,
        output_mutation_records=500,
        dropped_mutation_records={},
        input_samples=20,
        output_samples=20,
        dropped_samples={},
        sample_warnings={"maf_empty_no_calls": 5},
    )
    generate_report(*_make_stats(), out, prep_stats=[ps])
    html = out.read_text()
    assert "Kept, but no usable mutation data" not in html
    assert "maf_empty_no_calls" not in html
    assert "maf empty no calls" not in html


def test_unreadable_mafs_still_warn_alongside_ignored_empty_ones(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    ps = StudyPrepStats(
        study="Study1",
        input_mutation_records=500,
        output_mutation_records=500,
        dropped_mutation_records={},
        input_samples=20,
        output_samples=20,
        dropped_samples={},
        sample_warnings={"maf_read_error": 2, "maf_empty_no_calls": 5},
    )
    generate_report(*_make_stats(), out, prep_stats=[ps])
    html = out.read_text()
    assert "Kept, but no usable mutation data" in html
    # The warning table holds the 2 unreadable files and nothing else: one
    # header row plus one data row, with the 5 genuine zeroes left out.
    table = html.split("Kept, but no usable mutation data")[1].split("</table>")[0]
    assert table.count("<tr>") == 2
    assert "MAF unreadable (empty, corrupt, or truncated)" in table
    assert "2 (10.0%)" in table


def test_prep_stats_omits_warning_block_when_empty(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    ps = StudyPrepStats(
        study="Study1",
        input_mutation_records=500,
        output_mutation_records=450,
        dropped_mutation_records={"liftover_unmapped": 50},
        input_samples=20,
        output_samples=18,
        dropped_samples={"no_vcf": 2},
    )
    generate_report(*_make_stats(), out, prep_stats=[ps])
    assert "Kept, but no usable mutation data" not in out.read_text()


def test_generate_report_includes_plotly_cdn(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(*_make_stats(), out)
    assert "cdn.plot.ly" in out.read_text()


def test_generate_report_tmb_section_present_with_coverage(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(*_make_stats(with_coverage=True), out)
    assert 'id="tmb"' in out.read_text()


def test_generate_report_tmb_section_absent_without_coverage(tmp_path: Path) -> None:
    # When coverage_bp == 0 for all samples, tmb_per_mb is None and the section is skipped.
    out = tmp_path / "report.html"
    generate_report(*_make_stats(with_coverage=False), out)
    assert 'id="tmb"' not in out.read_text()


def test_generate_report_study_name_in_table(tmp_path: Path) -> None:
    out = tmp_path / "report.html"
    generate_report(*_make_stats(), out)
    assert "Study1" in out.read_text()


def test_top_variant_labels_include_gene_and_hgvs(tmp_path: Path) -> None:
    dropout_stats, atlas_stats = _make_stats()
    entry = atlas_stats.top_variants[0]
    entry.gene = "BRAF"
    entry.hgvs = "p.V600E"

    out = tmp_path / "report.html"
    generate_report(dropout_stats, atlas_stats, out)

    assert "BRAF p.V600E" in out.read_text()


def test_load_oc_gene_annotations_prefers_protein_hgvs(tmp_path: Path) -> None:
    database = tmp_path / "oc.sqlite"
    with sqlite3.connect(database) as conn:
        conn.execute(
            'CREATE TABLE variant ("original_input__chrom", "original_input__pos", '
            '"original_input__ref_base", "original_input__alt_base", "base__hugo", '
            '"base__achange", "base__cchange")'
        )
        conn.execute(
            "INSERT INTO variant VALUES (?, ?, ?, ?, ?, ?, ?)",
            ("7", 140453136, "A", "T", "BRAF", "V600E", "c.1799T>A"),
        )

    annotations = load_oc_gene_annotations(database)

    assert annotations[("chr7", 140453136, "A", "T")] == ("BRAF", "p.V600E")


def test_read_dropout_stats_roundtrip(tmp_path: Path) -> None:
    dropout_stats, _ = _make_stats()
    json_path = tmp_path / "dropout.json"
    write_dropout_stats(json_path, dropout_stats)
    loaded = read_dropout_stats(json_path)

    assert loaded.covered_unique_variants == dropout_stats.covered_unique_variants
    assert loaded.uncovered_unique_variants == dropout_stats.uncovered_unique_variants
    assert set(loaded.per_study) == set(dropout_stats.per_study)
    s_orig = dropout_stats.per_study["Study1"]
    s_loaded = loaded.per_study["Study1"]
    assert s_loaded.total_patients == s_orig.total_patients
    assert s_loaded.covered_unique_variants == s_orig.covered_unique_variants
    assert (
        loaded.patient_collapse["Study1"].patients
        == dropout_stats.patient_collapse["Study1"].patients
    )


def test_read_atlas_stats_roundtrip(tmp_path: Path) -> None:
    _, atlas_stats = _make_stats()
    json_path = tmp_path / "atlas_stats.json"
    write_atlas_stats(json_path, atlas_stats)
    loaded = read_atlas_stats(json_path)

    assert loaded.covered_unique_variants == atlas_stats.covered_unique_variants
    assert set(loaded.per_study) == set(atlas_stats.per_study)
    s_orig = atlas_stats.per_study["Study1"]
    s_loaded = loaded.per_study["Study1"]
    assert s_loaded.covered_unique_variants == s_orig.covered_unique_variants
    assert s_loaded.variant_types.snp == s_orig.variant_types.snp
    assert s_loaded.tmb_per_mb is not None
    assert s_loaded.tmb_per_mb.median == s_orig.tmb_per_mb.median  # type: ignore[union-attr]
    assert len(loaded.top_variants) == len(atlas_stats.top_variants)
    assert loaded.variant_types.titv_ratio == atlas_stats.variant_types.titv_ratio
