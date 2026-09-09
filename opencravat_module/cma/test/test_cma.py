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
                ref TEXT, alt TEXT, interval_start INTEGER, interval_end INTEGER,
                hugo TEXT, protein_change TEXT
            );
            CREATE TABLE exact_alias (
                chromosome TEXT, position INTEGER, ref TEXT, alt TEXT, allele_id INTEGER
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
            (1, "chr1", 10, "A", "G", 10, 10, None, None, 3),
            (2, "chr2", 20, "C", "T", 20, 20, "BRAF", "V600E", 5),
            (3, "chr3", 30, "G", "A", 30, 30, "BRAF", "V600E", 7),
            (4, "chr4", 100, "ACG", "-", 100, 102, None, None, 11),
            (5, "chr4", 200, "-", "TT", 199, 200, None, None, 13),
            (6, "chr4", 300, "GT", "AC", 300, 301, None, None, 17),
        ]
        conn.executemany(
            "INSERT INTO allele VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (allele[:-1] for allele in alleles),
        )
        conn.executemany(
            "INSERT INTO exact_alias VALUES (?, ?, ?, ?, ?)",
            (
                (chrom, position, ref, alt, allele_id)
                for allele_id, chrom, position, ref, alt, *_ in alleles
            ),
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
    }


def test_adapter_reports_and_sums_protein_matches_ahead_of_location(annotator: Any) -> None:
    output = annotator.annotate(_variant("chr1", 10, "C", "T", hugo="BRAF", achange="V600E"))
    assert output == {
        "variant_count": 12,
        "variant_count_tissue": [["IDC", 12, 9]],
        "match": "Protein Change",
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
    }


def test_adapter_returns_no_annotation_without_any_match(annotator: Any) -> None:
    assert annotator.annotate(_variant("chr9", 900, "A", "T")) is None
