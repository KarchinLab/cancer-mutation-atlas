"""Portable tests for the standalone OpenCRAVAT CMA adapter."""

from __future__ import annotations

import importlib.util
import sqlite3
import sys
import types
from collections.abc import Iterator
from contextlib import closing
from pathlib import Path
from typing import Any

import pytest


class _BaseAnnotator:
    """Import stub; these tests exercise annotate without an OC installation."""


_CRAVAT: Any = types.ModuleType("cravat")
_CRAVAT.BaseAnnotator = _BaseAnnotator
sys.modules.setdefault("cravat", _CRAVAT)
_MODULE_PATH = Path(__file__).parents[1] / "cma.py"
_SPEC = importlib.util.spec_from_file_location("standalone_cma_annotator", _MODULE_PATH)
assert _SPEC is not None and _SPEC.loader is not None
_CMA = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_CMA)


def _annotator(tmp_path: Path) -> Iterator[Any]:
    database = tmp_path / "cma.sqlite"
    with closing(sqlite3.connect(database)) as conn:
        conn.executescript("""
            CREATE TABLE allele (
                allele_id INTEGER PRIMARY KEY, chromosome TEXT, position INTEGER,
                ref TEXT, alt TEXT, max_right_shift INTEGER,
                hugo TEXT, protein_change TEXT
            );
            CREATE TABLE variant_count (
                allele_id INTEGER, oncotree_code TEXT, count INTEGER
            );
            CREATE TABLE coverage_counts (counts_id INTEGER PRIMARY KEY, direct_counts TEXT);
            CREATE TABLE coverage (
                chromosome TEXT, start INTEGER, end INTEGER, counts_id INTEGER
            );
        """)
        alleles = [
            (1, "chr1", 10, "A", "G", 0, None, None, 3),
            (2, "chr1", 11, "C", "T", 0, "BRAF", "V600E", 5),
            (3, "chr1", 12, "G", "A", 0, "BRAF", "V600E", 7),
            (4, "chr4", 100, "ACG", "-", 0, None, None, 11),
            (5, "chr4", 200, "-", "TT", 0, None, None, 13),
            (6, "chr4", 300, "GT", "AC", 0, None, None, 17),
        ]
        conn.executemany(
            "INSERT INTO allele VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
            (allele[:-1] for allele in alleles),
        )
        conn.executemany(
            "INSERT INTO variant_count VALUES (?, ?, ?)",
            ((allele[0], "IDC", allele[-1]) for allele in alleles),
        )
        conn.execute("INSERT INTO coverage_counts VALUES (1, '{\"IDC\":9}')")
        conn.execute("INSERT INTO coverage VALUES ('chr1', 0, 100, 1)")
        conn.commit()

    conn = sqlite3.connect(database)
    annotator = _CMA.CravatAnnotator.__new__(_CMA.CravatAnnotator)
    annotator.cursor = conn.cursor()
    annotator.nodes = {
        "TISSUE": (None, 0),
        "BREAST": ("TISSUE", 1),
        "IDC": ("BREAST", 2),
    }
    annotator.depth = -1
    annotator.max_search_distance = 3
    annotator.requested_nodes = set()
    annotator.direct_nodes = set()
    try:
        yield annotator
    finally:
        conn.close()


@pytest.fixture
def annotator(tmp_path: Path) -> Iterator[Any]:
    yield from _annotator(tmp_path)


def _variant(chrom: str, pos: int, ref: str, alt: str, **mapper: str) -> dict[str, Any]:
    return {"chrom": chrom, "pos": pos, "ref_base": ref, "alt_base": alt, **mapper}


def test_adapter_reports_exact_match_ahead_of_competing_protein_match(annotator: Any) -> None:
    output = annotator.annotate(_variant("chr1", 10, "A", "G", hugo="BRAF", achange="p.Val600Glu"))
    assert output == {
        "variant_count": 3,
        "variant_count_tissue": [["IDC", 3, 9]],
        "match": "Exact Match",
        "direct_counts": '{"IDC":[3,9]}',
    }


def test_adapter_reports_and_sums_protein_matches_ahead_of_location(annotator: Any) -> None:
    output = annotator.annotate(_variant("chr1", 10, "C", "T", hugo="BRAF", achange="V600E"))
    assert output == {
        "variant_count": 12,
        "variant_count_tissue": [["IDC", 12, 9]],
        "match": "Protein Change",
        "direct_counts": '{"IDC":[12,9]}',
    }


@pytest.mark.parametrize(
    ("variant", "expected_count"),
    [
        (_variant("chr4", 101, "C", "T"), 11),  # point inside deletion
        (_variant("chr4", 199, "A", "G"), 13),  # insertion's left flank
        (_variant("chr4", 200, "C", "G"), 13),  # insertion's right flank
        (_variant("chr4", 299, "AAA", "-"), 17),  # deletion overlaps replacement
        (_variant("chr4", 302, "-", "G"), 17),  # insertion touches replacement
    ],
)
def test_adapter_reports_genomic_location_for_variant_class_overlaps(
    annotator: Any, variant: dict[str, Any], expected_count: int
) -> None:
    output = annotator.annotate(variant)
    assert output == {
        "variant_count": expected_count,
        "variant_count_tissue": [["IDC", expected_count, 0]],
        "match": "Genomic Location",
        "direct_counts": f'{{"IDC":[{expected_count},0]}}',
    }


def test_adapter_returns_no_annotation_without_any_match(annotator: Any) -> None:
    assert annotator.annotate(_variant("chr9", 900, "A", "T")) is None


def _gene_database(path: Path) -> None:
    with closing(sqlite3.connect(path)) as conn:
        conn.execute(
            "CREATE TABLE gene (gene TEXT, oncotree_code TEXT, "
            "positive_cases INTEGER, cases_tested INTEGER)"
        )
        conn.executemany(
            "INSERT INTO gene VALUES (?, ?, ?, ?)",
            [
                ("BRAF", "LUAD", 8, 100),
                ("BRAF", "SKCM", 30, 80),
                ("BRAF", "THCA", 0, 60),
                ("KRAS", "LUAD", 99, 100),
            ],
        )
        conn.commit()


def test_gene_summary_reports_totals_and_cancer_type_table(tmp_path: Path) -> None:
    database = tmp_path / "cma.sqlite"
    _gene_database(database)
    annotator = _CMA.CravatAnnotator.__new__(_CMA.CravatAnnotator)
    with closing(sqlite3.connect(database)) as conn:
        annotator.cursor = conn.cursor()
        assert annotator.summarize_by_gene("BRAF", {}) == {
            "positive_cases": 38,
            "gene_count": '[["SKCM",30,80],["LUAD",8,100],["THCA",0,60]]',
            "cases_tested": 240,
        }
        assert annotator.summarize_by_gene("NOT_A_GENE", {}) is None
        assert annotator.summarize_by_gene('BRAF" OR 1=1 --', {}) is None


def test_gene_summary_opens_module_database_without_setup(tmp_path: Path) -> None:
    # Report-time summarizers are constructed but never set up, so cursor is None.
    _gene_database(tmp_path / "cma.sqlite")
    annotator = _CMA.CravatAnnotator.__new__(_CMA.CravatAnnotator)
    annotator.cursor = None
    annotator.data_dir = str(tmp_path)
    try:
        assert annotator.summarize_by_gene("KRAS", {}) == {
            "positive_cases": 99,
            "gene_count": '[["LUAD",99,100]]',
            "cases_tested": 100,
        }
    finally:
        annotator.dbconn.close()
