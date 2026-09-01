from __future__ import annotations

import json
import sqlite3
from contextlib import closing
from pathlib import Path

from cancer_mutation_atlas.io import write_parquet_oncotree
from cancer_mutation_atlas.model import CoverageIndex, Interval, OutputRow, PatientUnit
from cancer_mutation_atlas.oncotree import OncoTree
from cancer_mutation_atlas.opencravat import (
    AtlasDatabase,
    OncoTreeQuery,
    _interval_bin,
    build_database,
    write_coverage_database,
)


def _write_oncotree(path: Path) -> OncoTree:
    path.write_text(
        json.dumps(
            [
                {"code": "BREAST", "parent": "TISSUE", "level": 1},
                {"code": "LUNG", "parent": "TISSUE", "level": 1},
                {"code": "BRCA", "parent": "BREAST", "level": 2},
                {"code": "BRCANOS", "parent": "BRCA", "level": 3},
                {"code": "IDC", "parent": "BRCA", "level": 3},
                {"code": "LUAD", "parent": "LUNG", "level": 2},
            ]
        )
    )
    return OncoTree.from_path(path)


def _coverage_index() -> CoverageIndex:
    index = CoverageIndex()
    index.add_coverage(
        "study",
        [Interval("chr1", 0, 10), Interval("chr1", 5, 15)],
        panel="breast",
    )
    index.add_coverage("study", [Interval("chr1", 5, 10)], panel="lung")
    # One biological patient with two diagnoses remains two counting units.
    index.add_patients(
        [
            PatientUnit("patient-1", "IDC", "study", frozenset({"breast"}), ("s1",)),
            PatientUnit("patient-1", "BRCANOS", "study", frozenset({"breast"}), ("s2",)),
            PatientUnit("patient-2", "LUAD", "study", frozenset({"lung"}), ("s3",)),
        ]
    )
    return index


def _database(tmp_path: Path) -> tuple[Path, OncoTree]:
    coverage_path = tmp_path / "coverage.sqlite"
    assert write_coverage_database(coverage_path, _coverage_index()) == 3

    parquet_path = tmp_path / "atlas.oncotree.parquet"
    write_parquet_oncotree(
        parquet_path,
        [
            OutputRow(
                contig="chr1",
                start=6,
                ref="A",
                alt="G",
                oncotree_types=["BRCANOS", "IDC", "LUAD"],
                oncotree_variant_counts=[1, 2, 1],
                oncotree_patient_counts=[1, 1, 1],
                studies=["study"],
                study_variant_counts=[4],
                study_patient_counts=[3],
            )
        ],
    )
    database_path = tmp_path / "cma.sqlite"
    assert build_database(database_path, parquet_path, coverage_path) == 3
    return database_path, _write_oncotree(tmp_path / "oncotree.json")


def test_coverage_export_merges_each_direct_code_independently(tmp_path: Path) -> None:
    path = tmp_path / "coverage.sqlite"
    write_coverage_database(path, _coverage_index())
    with closing(sqlite3.connect(path)) as conn:
        rows = conn.execute(
            "SELECT chromosome, bin, start, end, oncotree_code, count "
            "FROM coverage ORDER BY start, oncotree_code"
        ).fetchall()
    assert [(chrom, start, end, code, count) for chrom, _bin, start, end, code, count in rows] == [
        ("chr1", 0, 15, "BRCANOS", 1),
        ("chr1", 0, 15, "IDC", 1),
        ("chr1", 5, 10, "LUAD", 1),
    ]
    assert all(bin_number == 4681 for _chrom, bin_number, *_rest in rows)


def test_partitioned_coverage_dictionary_encodes_sparse_mappings(tmp_path: Path) -> None:
    path = tmp_path / "coverage.partitioned.sqlite"
    assert write_coverage_database(path, _coverage_index(), "partitioned") == 3
    with closing(sqlite3.connect(path)) as conn:
        rows = conn.execute(
            "SELECT chromosome, start, end, direct_counts FROM coverage "
            "JOIN coverage_counts USING (counts_id) ORDER BY start"
        ).fetchall()
        dictionary = conn.execute(
            "SELECT counts_id, direct_counts FROM coverage_counts ORDER BY counts_id"
        ).fetchall()
    assert rows == [
        ("chr1", 0, 5, '{"BRCANOS":1,"IDC":1}'),
        ("chr1", 5, 10, '{"BRCANOS":1,"IDC":1,"LUAD":1}'),
        ("chr1", 10, 15, '{"BRCANOS":1,"IDC":1}'),
    ]
    assert dictionary == [
        (1, '{"BRCANOS":1,"IDC":1}'),
        (2, '{"BRCANOS":1,"IDC":1,"LUAD":1}'),
    ]


def test_partitioned_database_annotation_matches_normalized(tmp_path: Path) -> None:
    normalized_path, tree = _database(tmp_path)
    partitioned_coverage = tmp_path / "coverage.partitioned.sqlite"
    write_coverage_database(partitioned_coverage, _coverage_index(), "partitioned")
    partitioned_path = tmp_path / "cma.partitioned.sqlite"
    build_database(
        partitioned_path,
        tmp_path / "atlas.oncotree.parquet",
        partitioned_coverage,
    )
    query = OncoTreeQuery(depth=1, direct=frozenset({"BRCANOS", "IDC"}))
    with AtlasDatabase(normalized_path, tree) as normalized:  # noqa: SIM117 -- Python 3.9
        with AtlasDatabase(partitioned_path, tree) as partitioned:
            assert partitioned.annotate("chr1", 6, "A", "G", query) == normalized.annotate(
                "chr1", 6, "A", "G", query
            )
            assert partitioned.annotate("chr1", 20, "C", "T", query) == normalized.annotate(
                "chr1", 20, "C", "T", query
            )


def test_annotation_rolls_up_dynamically_and_keeps_direct_counts(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    query = OncoTreeQuery(depth=1, direct=frozenset({"BRCANOS", "IDC"}))
    with AtlasDatabase(path, tree) as database:
        results = database.annotate("chr1", 6, "A", "G", query)

    indexed = {(r.oncotree_code, r.aggregation): r for r in results}
    assert indexed[("BREAST", "rolled")].variant_count == 3
    assert indexed[("BREAST", "rolled")].coverage_count == 2
    assert indexed[("LUNG", "rolled")].variant_count == 1
    assert indexed[("LUNG", "rolled")].coverage_count == 1
    assert indexed[("BRCANOS", "direct")].variant_count == 1
    assert indexed[("BRCANOS", "direct")].coverage_count == 1
    assert indexed[("IDC", "direct")].variant_count == 2


def test_covered_unobserved_variant_has_zero_numerator(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    with AtlasDatabase(path, tree) as database:
        results = database.annotate("chr1", 6, "C", "T")
    indexed = {r.oncotree_code: r for r in results}
    assert (indexed["BREAST"].variant_count, indexed["BREAST"].coverage_count) == (0, 2)
    assert (indexed["LUNG"].variant_count, indexed["LUNG"].coverage_count) == (0, 1)


def test_outside_coverage_returns_zero_denominators(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    with AtlasDatabase(path, tree) as database:
        results = database.annotate("chr1", 20, "C", "T")
    assert results
    assert all(result.variant_count == 0 and result.coverage_count == 0 for result in results)


def test_genomic_bin_lookup_finds_long_interval(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    with closing(sqlite3.connect(path)) as conn:
        conn.execute(
            "INSERT INTO coverage VALUES (?, ?, ?, ?, ?, ?)",
            ("chr2", _interval_bin(0, 200_000_000), 0, 200_000_000, "IDC", 5),
        )
        conn.commit()
    with AtlasDatabase(path, tree) as database:
        results = database.annotate("chr2", 150_000_000, "C", "T")
    breast = next(result for result in results if result.oncotree_code == "BREAST")
    assert breast.coverage_count == 5


def test_named_rollup_and_unrolled_depth(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    with AtlasDatabase(path, tree) as database:
        named = database.annotate(
            "chr1", 6, "A", "G", OncoTreeQuery(depth=None, nodes=frozenset({"BRCA"}))
        )
        leaves = database.annotate("chr1", 6, "A", "G", OncoTreeQuery(depth=-1))
    assert named == [named[0]]
    assert (named[0].oncotree_code, named[0].variant_count, named[0].coverage_count) == (
        "BRCA",
        3,
        2,
    )
    assert {(r.oncotree_code, r.aggregation) for r in leaves} == {
        ("BRCANOS", "direct"),
        ("IDC", "direct"),
        ("LUAD", "direct"),
    }


def test_maximum_depth_preserves_shallower_direct_diagnosis(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    with closing(sqlite3.connect(path)) as conn:
        conn.execute(
            "INSERT INTO variant VALUES (?, ?, ?, ?, ?, ?)",
            ("chr1", 6, "A", "G", "BREAST", 4),
        )
        conn.commit()
    with AtlasDatabase(path, tree) as database:
        results = database.annotate("chr1", 6, "A", "G", OncoTreeQuery(depth=3))
    indexed = {result.oncotree_code: result for result in results}
    assert indexed["BREAST"].variant_count == 4
