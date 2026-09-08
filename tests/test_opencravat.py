from __future__ import annotations

import json
import sqlite3
from contextlib import closing
from pathlib import Path

import pytest

from cancer_mutation_atlas.io import write_parquet_oncotree
from cancer_mutation_atlas.model import CoverageIndex, Interval, OutputRow, PatientUnit
from cancer_mutation_atlas.oncotree import OncoTree
from cancer_mutation_atlas.opencravat import (
    AtlasDatabase,
    OncoTreeQuery,
    _opencravat_variant_key,
    build_database,
    normalize_protein_change,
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


def _database_with_interval_variants(tmp_path: Path) -> tuple[Path, OncoTree]:
    path, tree = _database(tmp_path)
    alleles = [
        # Deletion occupies all three reference bases, 100 through 102.
        (2, "chr2", 100, "ACG", "-", 0, None, None, 5),
        # Insertion at OC position 200 sits between bases 199 and 200.
        (3, "chr2", 200, "-", "TT", 0, None, None, 7),
        # Replacement occupies its two-base reference span, 300 through 301.
        (4, "chr2", 300, "GT", "AC", 0, None, None, 11),
    ]
    with closing(sqlite3.connect(path)) as conn:
        conn.executemany(
            "INSERT INTO allele VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
            (allele[:-1] for allele in alleles),
        )
        conn.executemany(
            "INSERT INTO variant_count VALUES (?, ?, ?)",
            ((allele[0], "IDC", allele[-1]) for allele in alleles),
        )
        conn.commit()
    return path, tree


def _database_with_competing_match_strategies(tmp_path: Path) -> tuple[Path, OncoTree]:
    path, tree = _database(tmp_path)
    with closing(sqlite3.connect(path)) as conn:
        # Nearby alleles sharing the primary-transcript protein identity both
        # contribute when protein matching wins; distant alleles do not.
        conn.executemany(
            "INSERT INTO allele VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
            [
                (2, "chr1", 7, "C", "T", 0, "BRAF", "V600E"),
                (3, "chr1", 8, "G", "A", 0, "BRAF", "V600E"),
                (4, "chr1", 100, "T", "C", 0, "BRAF", "V600E"),
            ],
        )
        conn.executemany(
            "INSERT INTO variant_count VALUES (?, ?, ?)",
            [(2, "IDC", 7), (3, "IDC", 11), (4, "IDC", 100)],
        )
        conn.commit()
    return path, tree


def _write_oc_database(path: Path) -> None:
    with closing(sqlite3.connect(path)) as conn:
        conn.execute(
            'CREATE TABLE variant ("original_input__chrom", "original_input__pos", '
            '"original_input__ref_base", "original_input__alt_base", "base__hugo")'
        )
        conn.executemany(
            "INSERT INTO variant VALUES (?, ?, ?, ?, ?)",
            [
                ("chr1", 6, "A", "G", "GENE1"),
                ("chr1", 7, "C", "T", "GENE1"),
            ],
        )
        conn.commit()


def test_coverage_dictionary_encodes_partitioned_count_mappings(tmp_path: Path) -> None:
    path = tmp_path / "coverage.sqlite"
    assert write_coverage_database(path, _coverage_index()) == 3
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


def test_build_database_aggregates_gene_counts_by_oncotree_code(tmp_path: Path) -> None:
    coverage_path = tmp_path / "coverage.sqlite"
    coverage = _coverage_index()
    coverage.add_coverage("study", [Interval("chr1", 6, 7)], panel="hotspot")
    coverage.add_patients(
        [PatientUnit("patient-3", "IDC", "study", frozenset({"hotspot"}), ("s4",))]
    )
    write_coverage_database(coverage_path, coverage)
    parquet_path = tmp_path / "atlas.oncotree.parquet"
    write_parquet_oncotree(
        parquet_path,
        [
            OutputRow(
                contig="chr1",
                start=6,
                ref="A",
                alt="G",
                oncotree_types=["IDC", "LUAD"],
                oncotree_variant_counts=[2, 1],
                oncotree_patient_counts=[2, 1],
                studies=["study"],
                study_variant_counts=[3],
                study_patient_counts=[3],
            ),
            OutputRow(
                contig="chr1",
                start=7,
                ref="C",
                alt="T",
                oncotree_types=["IDC"],
                oncotree_variant_counts=[4],
                oncotree_patient_counts=[4],
                studies=["study"],
                study_variant_counts=[4],
                study_patient_counts=[4],
            ),
        ],
    )
    oc_path = tmp_path / "oc.sqlite"
    _write_oc_database(oc_path)
    output_path = tmp_path / "cma.sqlite"

    build_database(output_path, parquet_path, coverage_path, oc_path)

    with closing(sqlite3.connect(output_path)) as conn:
        assert conn.execute(
            "SELECT gene, oncotree_code, positive_cases, cases_tested "
            "FROM gene ORDER BY oncotree_code"
        ).fetchall() == [
            ("GENE1", "BRCANOS", 0, 1),
            ("GENE1", "IDC", 6, 2),
            ("GENE1", "LUAD", 1, 1),
        ]


def test_opencravat_variant_key_matches_indel_canonicalization() -> None:
    assert _opencravat_variant_key(69_407, "TGATC", "T") == (69_408, "GATC", "-")
    assert _opencravat_variant_key(100, "A", "ATG") == (101, "-", "TG")
    assert _opencravat_variant_key(100, "GAT", "GCT") == (101, "A", "C")


def test_protein_change_normalizes_prefix_and_amino_acid_spelling() -> None:
    assert normalize_protein_change("p.Val600Glu") == "V600E"
    assert normalize_protein_change("v600e") == "V600E"
    assert normalize_protein_change("  ") is None


def test_annotation_rolls_up_dynamically_and_keeps_direct_counts(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    query = OncoTreeQuery(depth=1, direct=frozenset({"BRCANOS", "IDC"}))
    with AtlasDatabase(path, tree) as database:
        results = database.annotate("chr1", 6, "A", "G", query)

    assert results is not None
    indexed = {(r.oncotree_code, r.aggregation): r for r in results}
    assert indexed[("BREAST", "rolled")].variant_count == 3
    assert indexed[("BREAST", "rolled")].coverage_count == 2
    assert indexed[("LUNG", "rolled")].variant_count == 1
    assert indexed[("LUNG", "rolled")].coverage_count == 1
    assert indexed[("BRCANOS", "direct")].variant_count == 1
    assert indexed[("BRCANOS", "direct")].coverage_count == 1
    assert indexed[("IDC", "direct")].variant_count == 2


def test_exact_match_label_and_precedence_over_competing_protein_match(tmp_path: Path) -> None:
    path, tree = _database_with_competing_match_strategies(tmp_path)
    with AtlasDatabase(path, tree) as database:
        result = database.annotate("chr1", 6, "A", "G", gene="BRAF", protein_change="p.Val600Glu")
    assert result is not None
    assert result.match == "Exact Match"
    assert result.variant_count == 4


def test_protein_match_label_sums_alleles_and_precedes_genomic_location(tmp_path: Path) -> None:
    path, tree = _database_with_competing_match_strategies(tmp_path)
    with AtlasDatabase(path, tree) as database:
        # chr1:6 overlaps the four-count atlas SNV, but the mapper identity
        # selects the two nearby BRAF alleles first, excluding the distant one.
        result = database.annotate("chr1", 6, "C", "T", gene="BRAF", protein_change="V600E")
    assert result is not None
    assert result.match == "Protein Change"
    assert result.variant_count == 18


def test_repeat_shifted_indel_is_an_exact_match(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    with closing(sqlite3.connect(path)) as conn:
        conn.execute(
            "INSERT INTO allele VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
            (2, "chr1", 5, "-", "AT", 4, None, None),
        )
        conn.execute("INSERT INTO variant_count VALUES (?, ?, ?)", (2, "IDC", 9))
        conn.execute("UPDATE metadata SET value=4 WHERE key='max_search_distance'")
        conn.commit()
    with AtlasDatabase(path, tree) as database:
        result = database.annotate("chr1", 6, "-", "TA", OncoTreeQuery(depth=-1))
    assert result is not None
    assert result.match == "Exact Match"
    assert result.variant_count == 9


def test_genomic_location_match_label_when_stronger_matches_are_absent(tmp_path: Path) -> None:
    path, tree = _database_with_competing_match_strategies(tmp_path)
    with AtlasDatabase(path, tree) as database:
        result = database.annotate("chr1", 6, "C", "T", gene=None, protein_change=None)
    assert result is not None
    assert result.match == "Genomic Location"
    assert result.variant_count == 4


def test_covered_unobserved_variant_has_zero_numerator(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    with AtlasDatabase(path, tree) as database:
        results = database.annotate("chr1", 6, "C", "T")
    assert results is not None
    indexed = {r.oncotree_code: r for r in results}
    assert results.match == "Genomic Location"
    assert (indexed["BREAST"].variant_count, indexed["BREAST"].coverage_count) == (3, 2)
    assert (indexed["LUNG"].variant_count, indexed["LUNG"].coverage_count) == (1, 1)


@pytest.mark.parametrize(
    ("position", "ref", "alt", "expected_count"),
    [
        (101, "C", "T", 5),  # point inside a deletion
        (100, "-", "G", 5),  # insertion touching the deletion's first base
        (199, "A", "G", 7),  # point on the insertion's left flank
        (200, "C", "G", 7),  # point on the insertion's right flank
        (199, "AAA", "-", 7),  # deletion spanning an insertion site
        (299, "AAA", "-", 11),  # deletion overlapping a replacement
        (302, "-", "G", 11),  # insertion touching a replacement's last base
    ],
)
def test_genomic_location_matches_all_overlapping_variant_classes(
    tmp_path: Path, position: int, ref: str, alt: str, expected_count: int
) -> None:
    path, tree = _database_with_interval_variants(tmp_path)
    with AtlasDatabase(path, tree) as database:
        result = database.annotate("chr2", position, ref, alt, OncoTreeQuery(depth=-1))
    assert result is not None
    assert result.match == "Genomic Location"
    assert result.variant_count == expected_count
    assert [(row.oncotree_code, row.variant_count) for row in result.counts] == [
        ("IDC", expected_count)
    ]


@pytest.mark.parametrize(
    ("position", "ref", "alt"),
    [
        (103, "A", "G"),  # immediately after the deletion
        (198, "A", "G"),  # one base left of the insertion's left flank
        (201, "A", "G"),  # one base right of the insertion's right flank
        (302, "A", "G"),  # immediately after the replacement
    ],
)
def test_genomic_location_rejects_nearby_non_overlapping_variants(
    tmp_path: Path, position: int, ref: str, alt: str
) -> None:
    path, tree = _database_with_interval_variants(tmp_path)
    with AtlasDatabase(path, tree) as database:
        result = database.annotate("chr2", position, ref, alt)
    assert result is None


def test_outside_coverage_returns_zero_denominators(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    with AtlasDatabase(path, tree) as database:
        results = database.annotate("chr1", 20, "C", "T")
    assert results is None


def test_partition_lookup_finds_long_interval(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    with closing(sqlite3.connect(path)) as conn:
        conn.execute("INSERT INTO coverage_counts VALUES (?, ?)", (3, '{"IDC":5}'))
        conn.execute(
            "INSERT INTO coverage VALUES (?, ?, ?, ?)",
            ("chr2", 0, 200_000_000, 3),
        )
        conn.commit()
    with AtlasDatabase(path, tree) as database:
        results = database.annotate("chr2", 150_000_000, "C", "T")
    assert results is None


def test_named_rollup_and_unrolled_depth(tmp_path: Path) -> None:
    path, tree = _database(tmp_path)
    with AtlasDatabase(path, tree) as database:
        named = database.annotate(
            "chr1", 6, "A", "G", OncoTreeQuery(depth=None, nodes=frozenset({"BRCA"}))
        )
        leaves = database.annotate("chr1", 6, "A", "G", OncoTreeQuery(depth=-1))
    assert named is not None
    assert leaves is not None
    assert named.counts == (named[0],)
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
        conn.execute("INSERT INTO variant_count VALUES (?, ?, ?)", (1, "BREAST", 4))
        conn.commit()
    with AtlasDatabase(path, tree) as database:
        results = database.annotate("chr1", 6, "A", "G", OncoTreeQuery(depth=3))
    assert results is not None
    indexed = {result.oncotree_code: result for result in results}
    assert indexed["BREAST"].variant_count == 4


def test_direct_counts_returns_variant_and_coverage(tmp_path: Path) -> None:
    path, _tree = _database(tmp_path)
    with AtlasDatabase(path) as database:
        counts = database.direct_counts("chr1", 6, "A", "G")
    assert counts == {
        "BRCANOS": (1, 1),
        "IDC": (2, 1),
        "LUAD": (1, 1),
    }
