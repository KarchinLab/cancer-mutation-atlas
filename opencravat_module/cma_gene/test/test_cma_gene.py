from __future__ import annotations

import importlib.util
import sqlite3
import sys
import types
from contextlib import closing
from pathlib import Path
from typing import Any


def _load_annotator(monkeypatch: Any) -> type:
    cravat = types.ModuleType("cravat")
    cravat_api: Any = cravat
    cravat_api.BaseAnnotator = type("BaseAnnotator", (), {})
    monkeypatch.setitem(sys.modules, "cravat", cravat)

    path = Path(__file__).parents[1] / "cma_gene.py"
    spec = importlib.util.spec_from_file_location("cma_gene_annotator", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.CravatAnnotator


def _annotator(monkeypatch: Any) -> tuple[Any, sqlite3.Connection]:
    annotator_class = _load_annotator(monkeypatch)
    conn = sqlite3.connect(":memory:")
    conn.execute(
        "CREATE TABLE gene ("
        "gene TEXT NOT NULL, oncotree_code TEXT NOT NULL, "
        "positive_cases INTEGER NOT NULL, cases_tested INTEGER NOT NULL, "
        "PRIMARY KEY (gene, oncotree_code))"
    )
    annotator = annotator_class()
    annotator.cursor = conn.cursor()
    return annotator, conn


def test_cma_gene_annotator_reports_totals_and_cancer_type_table(monkeypatch: Any) -> None:
    annotator, conn = _annotator(monkeypatch)
    try:
        conn.executemany(
            "INSERT INTO gene VALUES (?, ?, ?, ?)",
            [
                ("BRAF", "LUAD", 8, 100),
                ("BRAF", "SKCM", 30, 80),
                ("BRAF", "THCA", 0, 60),
                ("KRAS", "LUAD", 99, 100),
            ],
        )

        result = annotator.annotate({"hugo": "BRAF"})

        assert result == {
            "positive_cases": 38,
            "cases_tested": 240,
            "gene_count": [
                ["SKCM", 30, 80],
                ["LUAD", 8, 100],
                ["THCA", 0, 60],
            ],
        }
    finally:
        conn.close()


def test_cma_gene_annotator_returns_no_annotation_for_unknown_gene(monkeypatch: Any) -> None:
    annotator, conn = _annotator(monkeypatch)
    try:
        assert annotator.annotate({"hugo": "NOT_A_GENE"}) == {}
    finally:
        conn.close()


def test_cma_gene_annotator_parameterizes_gene_lookup(monkeypatch: Any) -> None:
    annotator, conn = _annotator(monkeypatch)
    try:
        conn.execute("INSERT INTO gene VALUES (?, ?, ?, ?)", ("BRAF", "SKCM", 30, 80))

        assert annotator.annotate({"hugo": 'BRAF" OR 1=1 --'}) == {}
    finally:
        conn.close()


def test_cma_gene_annotator_opens_cma_module_database(monkeypatch: Any, tmp_path: Path) -> None:
    annotator_class = _load_annotator(monkeypatch)
    gene_module = tmp_path / "annotators" / "cma_gene"
    database = tmp_path / "annotators" / "cma" / "data" / "cma.sqlite"
    gene_module.mkdir(parents=True)
    database.parent.mkdir(parents=True)
    with closing(sqlite3.connect(database)) as conn:
        conn.execute(
            "CREATE TABLE gene ("
            "gene TEXT NOT NULL, oncotree_code TEXT NOT NULL, "
            "positive_cases INTEGER NOT NULL, cases_tested INTEGER NOT NULL)"
        )
        conn.execute("INSERT INTO gene VALUES ('BRAF', 'SKCM', 30, 80)")
        conn.commit()

    annotator = annotator_class()
    annotator.module_dir = str(gene_module)
    annotator.setup()
    try:
        assert annotator.annotate({"hugo": "BRAF"}) == {
            "positive_cases": 30,
            "cases_tested": 80,
            "gene_count": [["SKCM", 30, 80]],
        }
    finally:
        annotator.dbconn.close()
