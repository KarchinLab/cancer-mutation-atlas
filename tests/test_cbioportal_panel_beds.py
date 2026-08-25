"""Tests for the CMA-76 cBioPortal panel-BED fetcher.

Everything exercised here is offline: parsing, contig normalisation, the
gene-tile filter and BED writing.  The network half (`fetch`,
`cbioportal_panel_genes`) and the liftOver subprocess are not covered.

The coordinate test is the important one.  Picard interval_list is 1-based
fully-closed and BED is 0-based half-open, so the *same three numbers* must
parse to different intervals depending on `fmt`.  Getting that backwards
shifts every coverage denominator by one base without failing anywhere
downstream, which is exactly the kind of error a test has to catch.
"""

from __future__ import annotations

import gzip
import importlib.util
import sys
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "fetch_cbioportal_panel_beds",
    Path(__file__).resolve().parent.parent / "scripts" / "fetch_cbioportal_panel_beds.py",
)
assert _SPEC and _SPEC.loader
fcpb = importlib.util.module_from_spec(_SPEC)
sys.modules["fetch_cbioportal_panel_beds"] = fcpb
_SPEC.loader.exec_module(fcpb)


def write(tmp_path: Path, name: str, lines: list[str]) -> Path:
    path = tmp_path / name
    path.write_text("\n".join(lines) + "\n")
    return path


# --- coordinate conventions ------------------------------------------------


def test_interval_list_is_1_based_closed(tmp_path: Path):
    """Picard start is decremented; end passes through."""
    path = write(tmp_path, "t.interval_list", [
        "@HD\tVN:1.0\tSO:coordinate",
        "@SQ\tSN:1\tLN:249250621",
        "1\t100\t200\t+\tTNFRSF14",
    ])
    intervals, names, dropped = fcpb.parse_targets(path, "interval_list")
    assert intervals == [("chr1", 99, 200)]
    assert names == ["TNFRSF14"]
    assert dropped == 0


def test_bed_is_0_based_half_open(tmp_path: Path):
    """The same three numbers as above, read as BED, keep their start."""
    path = write(tmp_path, "t.bed", ["1\t100\t200\trs123"])
    intervals, names, _ = fcpb.parse_targets(path, "bed")
    assert intervals == [("chr1", 100, 200)]
    assert names == ["rs123"]


def test_interval_list_and_bed_disagree_by_exactly_one(tmp_path: Path):
    """Guards the conversion against being silently unified on one convention."""
    row = "7\t140753336\t140753436"
    il = write(tmp_path, "a.interval_list", [f"{row}\t+\tBRAF"])
    bed = write(tmp_path, "a.bed", [f"{row}\tBRAF"])
    il_iv = fcpb.parse_targets(il, "interval_list")[0][0]
    bed_iv = fcpb.parse_targets(bed, "bed")[0][0]
    assert il_iv[1] == bed_iv[1] - 1     # start differs by exactly one
    assert il_iv[2] == bed_iv[2]         # end does not


# --- headers, comments, malformed rows -------------------------------------


def test_headers_and_comments_are_skipped(tmp_path: Path):
    path = write(tmp_path, "t.bed", [
        "#Supplementary Table 8: Intersect bed file",
        "track name=whatever",
        "browser position chr1",
        "",
        "1\t10\t20",
    ])
    intervals, _, _ = fcpb.parse_targets(path, "bed")
    assert intervals == [("chr1", 10, 20)]


def test_row_with_too_few_columns_is_ignored(tmp_path: Path):
    path = write(tmp_path, "t.bed", ["1\t10", "1\t30\t40"])
    intervals, _, _ = fcpb.parse_targets(path, "bed")
    assert intervals == [("chr1", 30, 40)]


def test_missing_name_column_yields_none(tmp_path: Path):
    path = write(tmp_path, "t.bed", ["1\t10\t20"])
    _, names, _ = fcpb.parse_targets(path, "bed")
    assert names == [None]


def test_empty_input_exits(tmp_path: Path):
    path = write(tmp_path, "t.bed", ["#only a comment"])
    with pytest.raises(SystemExit):
        fcpb.parse_targets(path, "bed")


# --- contig normalisation --------------------------------------------------


@pytest.mark.parametrize(("raw", "expected"), [
    ("1", "chr1"),
    ("22", "chr22"),
    ("X", "chrX"),
    ("Y", "chrY"),
    ("MT", "chrM"),          # b37 spelling
    ("M", "chrM"),
    ("chr1", "chr1"),        # already UCSC
    ("chrMT", "chrM"),
    (" 1 ", "chr1"),         # whitespace
])
def test_normalise_contig_accepts(raw: str, expected: str):
    assert fcpb._normalise_contig(raw) == expected


@pytest.mark.parametrize("raw", [
    "GL000191.1",            # unplaced
    "chr1_KI270706v1_random",
    "chrUn_GL000195v1",
    "HLA-A*01:01:01:01",
    "23",                    # not a UCSC chromosome name
])
def test_normalise_contig_rejects(raw: str):
    assert fcpb._normalise_contig(raw) is None


def test_non_canonical_contigs_are_dropped_and_counted(tmp_path: Path):
    path = write(tmp_path, "t.bed", [
        "1\t10\t20",
        "GL000191.1\t10\t20",
        "chrUn_GL000195v1\t10\t20",
        "X\t10\t20",
    ])
    intervals, names, dropped = fcpb.parse_targets(path, "bed")
    assert intervals == [("chr1", 10, 20), ("chrX", 10, 20)]
    assert len(names) == len(intervals)      # names stay aligned with intervals
    assert dropped == 2


# --- gene tile filter ------------------------------------------------------


def test_plain_gene_name_matches():
    mask, audit = fcpb.gene_tile_mask(["NRAS", "rs777107"], {"NRAS"})
    assert mask == [True, False]
    assert audit["panel_genes_matched"] == 1
    assert audit["panel_genes_without_tiles"] == []


@pytest.mark.parametrize(("name", "gene"), [
    ("CBL;RS2510152", "CBL"),        # gene first
    ("RS16754;WT1", "WT1"),          # gene second
    ("TP53;rs1042522", "TP53"),      # lower-case rs suffix
])
def test_any_semicolon_token_matching_keeps_the_tile(name: str, gene: str):
    """A gene exon that also carries a genotyped SNP is still a gene tile."""
    mask, _ = fcpb.gene_tile_mask([name], {gene})
    assert mask == [True]


def test_tile_naming_only_snps_is_dropped():
    mask, _ = fcpb.gene_tile_mask(["RS1360166;RS3824344", "CNVGENESNP11"], {"TP53"})
    assert mask == [False, False]


def test_matching_is_case_insensitive():
    mask, _ = fcpb.gene_tile_mask(["tp53"], {"TP53"})
    assert mask == [True]


def test_outdated_symbol_matches_through_the_alias_map():
    """The IWG-PM BED predates the MLL -> KMT2A rename."""
    assert fcpb.IWG_PM_GENE_ALIASES["MLL"] == "KMT2A"
    mask, audit = fcpb.gene_tile_mask(["MLL"], {"KMT2A"})
    assert mask == [True]
    assert "MLL" not in audit["aliases_unused"]


def test_unused_aliases_are_reported():
    """A rename that stops being needed surfaces rather than rotting silently."""
    _, audit = fcpb.gene_tile_mask(["KMT2A"], {"KMT2A"})
    assert "MLL" in audit["aliases_unused"]


def test_panel_genes_without_tiles_are_reported():
    _, audit = fcpb.gene_tile_mask(["NRAS"], {"NRAS", "SF3B1", "TET2"})
    assert audit["panel_genes_without_tiles"] == ["SF3B1", "TET2"]
    assert audit["panel_genes"] == 3
    assert audit["panel_genes_matched"] == 1


def test_none_name_is_not_counted_as_unmatched():
    mask, audit = fcpb.gene_tile_mask([None, "ZZZ1"], {"NRAS"})
    assert mask == [False, False]
    assert audit["tile_names_unmatched"] == 1


# --- BED output ------------------------------------------------------------


def test_write_bed_gz_roundtrips(tmp_path: Path):
    dest = tmp_path / "out.bed.gz"
    fcpb.write_bed_gz([("chr1", 10, 20), ("chr2", 30, 40)], dest)
    with gzip.open(dest, "rt") as fh:
        assert fh.read() == "chr1\t10\t20\nchr2\t30\t40\n"


def test_write_bed_gz_is_byte_reproducible(tmp_path: Path):
    """gzip stamps mtime by default, which would make every regeneration a diff.

    The committed manifest is a drift lock, so a rebuild has to be
    byte-identical when nothing upstream changed.
    """
    intervals = [("chr1", 10, 20)]
    a, b = tmp_path / "a.gz", tmp_path / "b.gz"
    fcpb.write_bed_gz(intervals, a)
    fcpb.write_bed_gz(intervals, b)
    assert a.read_bytes() == b.read_bytes()


def test_total_bp_sums_interval_lengths():
    assert fcpb.total_bp([("chr1", 10, 20), ("chr2", 0, 5)]) == 15
