"""Tests for the CMA-78 gene-list -> BED builder and its calibration.

Offline throughout: the annotation table is written by hand into a temp file
and the cBioPortal client is never called, so what is covered is the genePred
parsing, the coordinate convention, the partial-output guard and the
calibration arithmetic.  The downloads themselves are not covered (same
convention as test_cbioportal_panel_beds.py).

Two groups here are load-bearing beyond their size:

* the genePred coordinate tests — UCSC genePred is 0-based half-open like BED,
  unlike the 1-based sources elsewhere in this codebase, and exons must be
  clipped to [cdsStart, cdsEnd) so UTRs stay out.  Getting either wrong moves
  every coding-exon boundary in the denominator without failing downstream.
* `test_partial_resolution_refuses_to_write` — the output is a coverage
  denominator, and a truncated one does not fail loudly, it silently
  overstates prevalence for every sample in the study.
"""

from __future__ import annotations

import argparse
import gzip
import importlib.util
import sys
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parent.parent


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, _ROOT / "scripts" / f"{name}.py")
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


builder = _load("panel_to_hg38_bed")
calib = _load("calibrate_gene_panel_bed")


def row(
    symbol: str,
    contig: str,
    cds_start: int,
    cds_end: int,
    exons: list[tuple[int, int]],
    strand: str = "+",
) -> str:
    """One ncbiRefSeqSelect line: genePred with a leading bin column (16 fields)."""
    starts = ",".join(str(s) for s, _ in exons) + ","
    ends = ",".join(str(e) for _, e in exons) + ","
    fields = [
        "585", f"NM_{symbol}", contig, strand,
        str(min(s for s, _ in exons)), str(max(e for _, e in exons)),
        str(cds_start), str(cds_end), str(len(exons)),
        starts, ends, "0", symbol, "cmpl", "cmpl", ",".join("0" for _ in exons),
    ]
    return "\t".join(fields)


def annotation(tmp_path: Path, rows: list[str]) -> dict:
    """Write rows to a gzipped table and parse it the way a real build would."""
    path = tmp_path / "ncbiRefSeqSelect.txt.gz"
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(rows) + "\n")
    return builder.parse_refseq_select_cds(path)


# --- genePred coordinate convention ----------------------------------------


def test_genepred_coordinates_pass_through_unshifted(tmp_path: Path):
    """genePred is already 0-based half-open; unlike Ensembl/Picard, nothing shifts."""
    ann = annotation(tmp_path, [row("TP53", "chr17", 100, 200, [(100, 200)])])
    assert ann == {"TP53": [("chr17", 100, 200)]}


def test_exons_are_clipped_to_the_coding_region(tmp_path: Path):
    """The first and last exons carry UTR, which must not enter the denominator."""
    ann = annotation(tmp_path, [
        row("G", "chr1", 150, 450, [(100, 200), (300, 400), (440, 500)]),
    ])
    assert ann["G"] == [("chr1", 150, 200), ("chr1", 300, 400), ("chr1", 440, 450)]


def test_wholly_untranslated_exon_is_dropped(tmp_path: Path):
    """A 5' UTR-only exon contributes nothing, rather than a zero-width interval."""
    ann = annotation(tmp_path, [row("G", "chr1", 300, 400, [(100, 200), (300, 400)])])
    assert ann["G"] == [("chr1", 300, 400)]


def test_noncoding_transcript_is_skipped(tmp_path: Path):
    """cdsStart == cdsEnd marks a non-coding gene: a miRNA has no CDS to take.

    Six MDSIWG152 genes are miRNAs, so this is the real limit of the method,
    not an edge case.
    """
    ann = annotation(tmp_path, [row("MIR142", "chr17", 500, 500, [(400, 600)])])
    assert ann == {}


def test_alt_contig_placement_is_dropped(tmp_path: Path):
    ann = annotation(tmp_path, [
        row("G", "chr1", 100, 200, [(100, 200)]),
        row("G", "chr1_KI270766v1_alt", 100, 200, [(100, 200)]),
    ])
    assert ann == {"G": [("chr1", 100, 200)]}


def test_adjacent_exons_of_one_gene_are_merged(tmp_path: Path):
    ann = annotation(tmp_path, [row("G", "chr1", 100, 300, [(100, 200), (200, 300)])])
    assert ann["G"] == [("chr1", 100, 300)]


# --- panel resolution ------------------------------------------------------


def test_panel_takes_only_its_own_genes(tmp_path: Path):
    ann = annotation(tmp_path, [
        row("WANTED", "chr1", 100, 200, [(100, 200)]),
        row("OTHER", "chr2", 100, 200, [(100, 200)]),
    ])
    per_gene, diagnostics = builder.resolve_panel_cds(["WANTED"], ann)
    assert set(per_gene) == {"WANTED"}
    assert diagnostics["genes_resolved"] == 1


def test_gene_absent_from_annotation_is_reported(tmp_path: Path):
    ann = annotation(tmp_path, [row("REAL", "chr1", 100, 200, [(100, 200)])])
    per_gene, diagnostics = builder.resolve_panel_cds(["REAL", "MIR632"], ann)
    assert set(per_gene) == {"REAL"}
    assert diagnostics["genes_without_coding_cds"] == ["MIR632"]


# --- the partial-output guard ----------------------------------------------


def make_args(**kwargs) -> argparse.Namespace:
    defaults = {"assembly": "hg38", "pad": 15, "min_gene_coverage": 0.95}
    defaults.update(kwargs)
    return argparse.Namespace(**defaults)


def test_partial_resolution_refuses_to_write(tmp_path: Path):
    """Below --min-gene-coverage the build exits non-zero instead of emitting a BED."""
    ann = annotation(tmp_path, [row("G0", "chr1", 100, 200, [(100, 200)])])
    with pytest.raises(SystemExit) as excinfo:
        builder.build_panel("p", [f"G{i}" for i in range(10)], {}, ann, make_args())
    assert "below --min-gene-coverage" in str(excinfo.value)


def test_total_failure_refuses_to_write(tmp_path: Path):
    """Zero resolved genes is its own error, not a 0-byte BED and exit 0."""
    ann = annotation(tmp_path, [row("OTHER", "chr1", 100, 200, [(100, 200)])])
    with pytest.raises(SystemExit) as excinfo:
        builder.build_panel("p", ["TP53"], {}, ann, make_args())
    assert "0/1 genes" in str(excinfo.value)


def test_full_resolution_builds(tmp_path: Path):
    rows = [row(f"G{i}", "chr1", 1000 * i, 1000 * i + 100, [(1000 * i, 1000 * i + 100)])
            for i in range(10)]
    ann = annotation(tmp_path, rows)
    intervals, record = builder.build_panel(
        "p", sorted(f"G{i}" for i in range(10)), {}, ann, make_args(pad=0)
    )
    assert len(intervals) == 10
    assert record["merged_bp"] == 1000
    assert record["gene_coverage_frac"] == 1.0
    assert record["pad_bp"] == 0


def test_pad_widens_and_is_recorded(tmp_path: Path):
    ann = annotation(tmp_path, [row("G", "chr1", 1000, 1100, [(1000, 1100)])])
    intervals, record = builder.build_panel("p", ["G"], {}, ann, make_args(pad=15))
    assert intervals == [("chr1", 985, 1115)]
    assert record["pad_bp"] == 15
    assert record["output_bp"] == 130


def test_noncoding_genes_alone_can_sink_a_build(tmp_path: Path):
    """MDSIWG152's six miRNAs are 4% of the panel: close enough to the guard to matter."""
    rows = [row(f"G{i}", "chr1", 1000 * i, 1000 * i + 100, [(1000 * i, 1000 * i + 100)])
            for i in range(96)]
    ann = annotation(tmp_path, rows)
    genes = sorted([f"G{i}" for i in range(96)] + [f"MIR{i}" for i in range(4)])
    _intervals, record = builder.build_panel("p", genes, {}, ann, make_args(pad=0))
    assert record["gene_coverage_frac"] == 0.96          # just clears the 0.95 default
    assert len(record["genes_without_coding_cds"]) == 4


# --- config-driven padding -------------------------------------------------


def test_default_pad_comes_from_workflow_config():
    """The builder must not carry its own copy of the atlas padding policy."""
    assert builder.default_pad_bp(_ROOT / "workflow" / "config.yaml") == 15


def test_default_pad_reads_the_live_config_value(tmp_path: Path):
    config = tmp_path / "config.yaml"
    config.write_text("other_key: 3\ncoverage_pad_bp: 42   # with a comment\n")
    assert builder.default_pad_bp(config) == 42


def test_missing_coverage_pad_bp_is_an_error_not_a_default(tmp_path: Path):
    """Silently falling back to a hardcoded 15 would let config and code drift."""
    config = tmp_path / "config.yaml"
    config.write_text("unrelated: 1\n")
    with pytest.raises(SystemExit):
        builder.default_pad_bp(config)


# --- calibration arithmetic ------------------------------------------------


def test_compare_perfect_agreement():
    both = {"G": [("chr1", 100, 200)]}
    result = calib.compare(both, both, pad=0)
    assert result["recall_of_real_design"] == 1.0
    assert result["precision_vs_real_design"] == 1.0
    assert result["real_design_bp_missed"] == 0


def test_compare_reports_recall_and_precision_separately():
    """A reconstruction half inside / half outside the design scores 0.5 on both.

    The two are different failure modes -- a miss overstates prevalence, an
    over-claim understates it -- so a single 'accuracy' number would hide which
    one is happening.
    """
    built = {"G": [("chr1", 100, 200)]}          # 100 bp, 50 of them shared
    real = {"G": [("chr1", 150, 250)]}           # 100 bp
    result = calib.compare(built, real, pad=0)
    assert result["shared_bp"] == 50
    assert result["recall_of_real_design"] == 0.5
    assert result["precision_vs_real_design"] == 0.5
    assert result["reconstruction_bp_not_in_design"] == 50


def test_compare_pads_both_sides():
    """The real design would have been padded too, so the comparison pads it."""
    built = {"G": [("chr1", 100, 200)]}
    result = calib.compare(built, built, pad=15)
    assert result["reconstruction_bp"] == 130
    assert result["real_design_bp"] == 130


def test_per_gene_table_orders_worst_first():
    built = {"GOOD": [("chr1", 0, 100)], "BAD": [("chr2", 0, 10)]}
    real = {"GOOD": [("chr1", 0, 100)], "BAD": [("chr2", 0, 100)]}
    rows = calib.per_gene_table(built, real)
    assert [r["gene"] for r in rows] == ["BAD", "GOOD"]
    assert rows[0]["recall"] == 0.1


def test_per_gene_table_flags_a_gene_the_reconstruction_missed_entirely():
    """A gene with design tiles but no CDS sorts last (recall None), not as 0.0."""
    rows = calib.per_gene_table({}, {"X": [("chr1", 0, 100)]})
    assert rows[0]["gene"] == "X"
    assert rows[0]["shared_bp"] == 0
    assert rows[0]["reconstruction_bp"] == 0
