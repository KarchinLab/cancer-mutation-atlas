"""Integration tests for parquet output writers."""

from pathlib import Path

import pyarrow.parquet as pq
import pytest

from cancer_mutation_atlas.collate import collate, load_studies
from cancer_mutation_atlas.io import (
    filter_parquet_per_sample,
    write_parquet_oncotree,
    write_parquet_per_sample,
    write_parquet_study,
)
from cancer_mutation_atlas.model import SampleRow


@pytest.fixture()
def basic_collate(basic_test_dir: Path):
    itc, mutations, excluded, excluded_ids = load_studies(basic_test_dir / "manifest.json")
    rows, _, _, sample_rows, _ = collate(itc, mutations, excluded, excluded_ids)
    return rows, sample_rows


# ---------------------------------------------------------------------------
# Schema tests
# ---------------------------------------------------------------------------

ONCOTREE_COLUMNS = {"contig", "start", "ref", "alt", "oncotree_type", "variant_count", "sample_count", "frequency"}
STUDY_COLUMNS = {"contig", "start", "ref", "alt", "study", "variant_count", "sample_count", "frequency"}
PER_SAMPLE_COLUMNS = {"contig", "start", "ref", "alt", "sample", "oncotree", "study", "alt_depth", "total_depth", "vaf"}


def test_oncotree_schema(basic_collate, tmp_path: Path) -> None:
    rows, _ = basic_collate
    out = tmp_path / "oncotree.parquet"
    write_parquet_oncotree(out, rows)
    assert set(pq.read_table(out).schema.names) == ONCOTREE_COLUMNS


def test_study_schema(basic_collate, tmp_path: Path) -> None:
    rows, _ = basic_collate
    out = tmp_path / "study.parquet"
    write_parquet_study(out, rows)
    assert set(pq.read_table(out).schema.names) == STUDY_COLUMNS


def test_per_sample_schema(basic_collate, tmp_path: Path) -> None:
    _, sample_rows = basic_collate
    out = tmp_path / "per_sample.parquet"
    write_parquet_per_sample(out, sample_rows)
    assert set(pq.read_table(out).schema.names) == PER_SAMPLE_COLUMNS


# ---------------------------------------------------------------------------
# Row count tests
# ---------------------------------------------------------------------------

def test_oncotree_row_count(basic_collate, tmp_path: Path) -> None:
    # basic: KRAS×LUAD, EGFR×LUAD, BRAF×LUAD, BRAF×SKCM → 4 rows
    rows, _ = basic_collate
    out = tmp_path / "oncotree.parquet"
    write_parquet_oncotree(out, rows)
    expected = sum(len(r.oncotree_types) for r in rows)
    assert len(pq.read_table(out)) == expected == 4


def test_study_row_count(basic_collate, tmp_path: Path) -> None:
    # basic: KRAS×StudyA, EGFR×StudyB, BRAF×StudyA, BRAF×StudyB → 4 rows
    rows, _ = basic_collate
    out = tmp_path / "study.parquet"
    write_parquet_study(out, rows)
    expected = sum(len(r.studies) for r in rows)
    assert len(pq.read_table(out)) == expected == 4


def test_per_sample_row_count(basic_collate, tmp_path: Path) -> None:
    # basic: 5 covered carrier observations (SA001×KRAS, SA001×BRAF, SA002×BRAF, SB001×BRAF, SB002×EGFR)
    _, sample_rows = basic_collate
    out = tmp_path / "per_sample.parquet"
    write_parquet_per_sample(out, sample_rows)
    assert len(pq.read_table(out)) == len(sample_rows) == 5


# ---------------------------------------------------------------------------
# Data correctness tests
# ---------------------------------------------------------------------------

def test_study_presence(basic_collate, tmp_path: Path) -> None:
    rows, _ = basic_collate
    out = tmp_path / "study.parquet"
    write_parquet_study(out, rows)
    studies = set(pq.read_table(out).column("study").to_pylist())
    assert studies == {"StudyA", "StudyB"}


def test_oncotree_frequency_matches_counts(basic_collate, tmp_path: Path) -> None:
    rows, _ = basic_collate
    out = tmp_path / "oncotree.parquet"
    write_parquet_oncotree(out, rows)
    table = pq.read_table(out).to_pydict()
    for vc, sc, freq in zip(table["variant_count"], table["sample_count"], table["frequency"]):
        assert freq == pytest.approx(vc / sc, rel=1e-5)


def test_study_frequency_matches_counts(basic_collate, tmp_path: Path) -> None:
    rows, _ = basic_collate
    out = tmp_path / "study.parquet"
    write_parquet_study(out, rows)
    table = pq.read_table(out).to_pydict()
    for vc, sc, freq in zip(table["variant_count"], table["sample_count"], table["frequency"]):
        assert freq == pytest.approx(vc / sc, rel=1e-5)


# ---------------------------------------------------------------------------
# Nullable depth fields (basic test data has no VCF depth → all null)
# ---------------------------------------------------------------------------

def test_per_sample_depth_null_without_vcf(basic_collate, tmp_path: Path) -> None:
    _, sample_rows = basic_collate
    out = tmp_path / "per_sample.parquet"
    write_parquet_per_sample(out, sample_rows)
    table = pq.read_table(out)
    assert table.column("alt_depth").null_count == len(table)
    assert table.column("total_depth").null_count == len(table)
    assert table.column("vaf").null_count == len(table)


# ---------------------------------------------------------------------------
# With-depth test using synthetic SampleRows
# ---------------------------------------------------------------------------

def test_per_sample_depth_values(tmp_path: Path) -> None:
    rows = [
        SampleRow("chr7", 140753336, "A", "T", "SA001", "LUAD", "StudyA", 10, 50, 0.2),
        SampleRow("chr7", 140753336, "A", "T", "SA002", "LUAD", "StudyA", 3, 30, 0.1),
    ]
    out = tmp_path / "per_sample.parquet"
    write_parquet_per_sample(out, rows)
    table = pq.read_table(out).to_pydict()

    assert table["alt_depth"] == [10, 3]
    assert table["total_depth"] == [50, 30]
    assert table["vaf"][0] == pytest.approx(0.2, rel=1e-5)
    assert table["vaf"][1] == pytest.approx(0.1, rel=1e-5)
    assert table["alt_depth"].count(None) == 0
    assert table["total_depth"].count(None) == 0


# ---------------------------------------------------------------------------
# filter_parquet_per_sample
# ---------------------------------------------------------------------------

def _write_sample_parquet(path: Path, rows: list[SampleRow]) -> None:
    write_parquet_per_sample(path, rows)


def test_filter_parquet_per_sample_keeps_retained(tmp_path: Path) -> None:
    rows = [
        SampleRow("chr7", 140753336, "A", "T", "SA001", "LUAD", "StudyA", 10, 50, 0.2),
        SampleRow("chr12", 25245347, "C", "T", "SA001", "LUAD", "StudyA", 5, 40, 0.125),
        SampleRow("chr17", 7674220, "G", "A", "SA002", "LUAD", "StudyA", 3, 30, 0.1),
    ]
    src = tmp_path / "unfiltered.parquet"
    dst = tmp_path / "filtered.parquet"
    _write_sample_parquet(src, rows)

    retained = {("chr7", 140753336, "A", "T"), ("chr17", 7674220, "G", "A")}
    n = filter_parquet_per_sample(src, dst, retained)

    table = pq.read_table(dst).to_pydict()
    assert n == 2
    assert len(table["contig"]) == 2
    assert set(table["contig"]) == {"chr7", "chr17"}
    assert ("chr12", 25245347, "C", "T") not in set(
        zip(table["contig"], table["start"], table["ref"], table["alt"])
    )


def test_filter_parquet_per_sample_empty_retained(tmp_path: Path) -> None:
    rows = [SampleRow("chr7", 140753336, "A", "T", "SA001", "LUAD", "StudyA", None, None, None)]
    src = tmp_path / "unfiltered.parquet"
    dst = tmp_path / "filtered.parquet"
    _write_sample_parquet(src, rows)

    n = filter_parquet_per_sample(src, dst, set())
    assert n == 0
    assert len(pq.read_table(dst)) == 0


def test_filter_parquet_per_sample_preserves_schema(tmp_path: Path) -> None:
    rows = [SampleRow("chr7", 140753336, "A", "T", "SA001", "LUAD", "StudyA", 10, 50, 0.2)]
    src = tmp_path / "unfiltered.parquet"
    dst = tmp_path / "filtered.parquet"
    _write_sample_parquet(src, rows)

    filter_parquet_per_sample(src, dst, {("chr7", 140753336, "A", "T")})
    assert set(pq.read_table(dst).schema.names) == PER_SAMPLE_COLUMNS


def test_filter_parquet_per_sample_multiple_samples_same_variant(tmp_path: Path) -> None:
    """All sample rows for a retained variant are kept."""
    rows = [
        SampleRow("chr7", 140753336, "A", "T", "SA001", "LUAD", "StudyA", 10, 50, 0.2),
        SampleRow("chr7", 140753336, "A", "T", "SA002", "LUAD", "StudyA", 8, 45, 0.18),
        SampleRow("chr12", 25245347, "C", "T", "SA001", "LUAD", "StudyA", 5, 40, 0.125),
    ]
    src = tmp_path / "unfiltered.parquet"
    dst = tmp_path / "filtered.parquet"
    _write_sample_parquet(src, rows)

    n = filter_parquet_per_sample(src, dst, {("chr7", 140753336, "A", "T")})
    assert n == 2  # both SA001 and SA002 rows for chr7 are retained
