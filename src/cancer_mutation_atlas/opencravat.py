"""Build and query the aggregate SQLite database used by the CMA annotator."""

from __future__ import annotations

import json
import os
import sqlite3
import tempfile
from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path

import pyarrow.parquet as pq

from cancer_mutation_atlas.model import CoverageIndex
from cancer_mutation_atlas.oncotree import OncoTree

_SCHEMA_VERSION = 5


def _opencravat_variant_key(position: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Match OpenCRAVAT's suffix-then-prefix allele canonicalization."""
    ref = ref.upper()
    alt = alt.upper()

    while ref and alt and ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        position += 1

    return position, ref or "-", alt or "-"


def _create_schema(conn: sqlite3.Connection) -> None:
    conn.executescript(f"""
        PRAGMA user_version = {_SCHEMA_VERSION};
        CREATE TABLE variant (
            chromosome TEXT NOT NULL,
            position INTEGER NOT NULL,
            ref TEXT NOT NULL,
            alt TEXT NOT NULL,
            oncotree_code TEXT NOT NULL,
            count INTEGER NOT NULL CHECK (count > 0),
            PRIMARY KEY (chromosome, position, ref, alt, oncotree_code)
        ) WITHOUT ROWID;
        CREATE TABLE coverage_counts (
            counts_id INTEGER NOT NULL PRIMARY KEY,
            direct_counts TEXT NOT NULL
        ) WITHOUT ROWID;
        CREATE TABLE coverage (
            chromosome TEXT NOT NULL,
            start INTEGER NOT NULL,
            end INTEGER NOT NULL,
            counts_id INTEGER NOT NULL,
            PRIMARY KEY (chromosome, start),
            CHECK (start >= 0 AND end > start)
        ) WITHOUT ROWID;
    """)


def _atomic_database(path: Path) -> tuple[sqlite3.Connection, Path]:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, raw_temp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    os.close(fd)
    temp = Path(raw_temp)
    conn = sqlite3.connect(temp)
    return conn, temp


def write_coverage_database(path: Path, coverage: CoverageIndex) -> int:
    """Write partitioned direct coverage with dictionary-encoded count maps."""
    conn, temp = _atomic_database(path)
    try:
        _create_schema(conn)
        segments = coverage.coverage_segments()
        counts_ids: dict[str, int] = {}
        counts_cursor = conn.cursor()

        def partitioned_rows() -> Iterator[tuple[str, int, int, int]]:
            for chrom, start, end, counts in segments:
                if not counts:
                    continue
                direct_counts = json.dumps(counts, separators=(",", ":"), sort_keys=True)
                counts_id = counts_ids.get(direct_counts)
                if counts_id is None:
                    counts_id = len(counts_ids) + 1
                    counts_ids[direct_counts] = counts_id
                    counts_cursor.execute(
                        "INSERT INTO coverage_counts VALUES (?, ?)",
                        (counts_id, direct_counts),
                    )
                yield chrom, start, end, counts_id

        cursor = conn.executemany(
            "INSERT INTO coverage VALUES (?, ?, ?, ?)",
            partitioned_rows(),
        )
        coverage_rows = cursor.rowcount
        conn.commit()
        conn.execute("VACUUM")
        conn.close()
        os.replace(temp, path)
        return coverage_rows
    except BaseException:
        conn.close()
        temp.unlink(missing_ok=True)
        raise


def build_database(path: Path, parquet_oncotree: Path, coverage_database: Path) -> int:
    """Combine filtered direct variant counts with aggregate coverage."""
    conn, temp = _atomic_database(path)
    try:
        conn.execute("ATTACH DATABASE ? AS source", (str(coverage_database),))
        source_version = conn.execute("PRAGMA source.user_version").fetchone()[0]
        if source_version != _SCHEMA_VERSION:
            raise ValueError(
                f"Unsupported coverage database schema {source_version}; expected {_SCHEMA_VERSION}"
            )
        _create_schema(conn)
        conn.execute(
            "INSERT INTO coverage_counts SELECT counts_id, direct_counts "
            "FROM source.coverage_counts"
        )
        conn.execute(
            "INSERT INTO coverage SELECT chromosome, start, end, counts_id FROM source.coverage"
        )
        conn.commit()
        conn.execute("DETACH DATABASE source")

        table = pq.read_table(
            parquet_oncotree,
            columns=["contig", "start", "ref", "alt", "oncotree_type", "variant_count"],
        )
        rows = zip(*(table.column(name).to_pylist() for name in table.column_names))

        def opencravat_rows() -> Iterator[tuple[str, int, str, str, str, int]]:
            for chromosome, position, ref, alt, oncotree_code, count in rows:
                if count <= 0:
                    continue
                position, ref, alt = _opencravat_variant_key(position, ref, alt)
                yield chromosome, position, ref, alt, oncotree_code, count

        conn.executemany(
            "INSERT INTO variant VALUES (?, ?, ?, ?, ?, ?)",
            opencravat_rows(),
        )
        variant_rows = conn.execute("SELECT count(*) FROM variant").fetchone()[0]
        conn.execute("ANALYZE")
        conn.commit()
        conn.execute("VACUUM")
        conn.close()
        os.replace(temp, path)
        return int(variant_rows)
    except BaseException:
        conn.close()
        temp.unlink(missing_ok=True)
        raise


@dataclass(frozen=True)
class OncoTreeQuery:
    """Select dynamic roll-ups plus optional exact direct nodes."""

    depth: int | None = 1
    nodes: frozenset[str] = field(default_factory=frozenset)
    direct: frozenset[str] = field(default_factory=frozenset)

    def __post_init__(self) -> None:
        if self.depth is not None and self.depth < -1:
            raise ValueError("depth must be -1, non-negative, or None")


@dataclass(frozen=True)
class AnnotationCount:
    oncotree_code: str
    aggregation: str
    variant_count: int
    coverage_count: int


class AtlasDatabase:
    """Read-only direct-count lookup with annotation-time OncoTree roll-up."""

    def __init__(self, path: Path, oncotree: OncoTree) -> None:
        self._conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        self._oncotree = oncotree

    def close(self) -> None:
        self._conn.close()

    def __enter__(self) -> AtlasDatabase:  # noqa: PYI034 -- Python 3.9 has no typing.Self
        return self

    def __exit__(self, *_args: object) -> None:
        self.close()

    def _direct_variant_counts(
        self, chromosome: str, position: int, ref: str, alt: str
    ) -> dict[str, int]:
        return dict(
            self._conn.execute(
                "SELECT oncotree_code, count FROM variant "
                "WHERE chromosome = ? AND position = ? AND ref = ? AND alt = ?",
                (chromosome, position, ref, alt),
            )
        )

    def _direct_coverage_counts(self, chromosome: str, position: int) -> dict[str, int]:
        # Coverage is 0-based half-open while variant positions are 1-based.
        bed_position = position - 1
        row = self._conn.execute(
            "SELECT c.end, d.direct_counts FROM coverage AS c "
            "JOIN coverage_counts AS d USING (counts_id) "
            "WHERE c.chromosome = ? AND c.start <= ? "
            "ORDER BY c.start DESC LIMIT 1",
            (chromosome, bed_position),
        ).fetchone()
        if row is None or row[0] <= bed_position:
            return {}
        return {str(code): int(count) for code, count in json.loads(row[1]).items()}

    def annotate(
        self,
        chromosome: str,
        position: int,
        ref: str,
        alt: str,
        query: OncoTreeQuery | None = None,
    ) -> list[AnnotationCount]:
        query = query or OncoTreeQuery()
        variants = self._direct_variant_counts(chromosome, position, ref, alt)
        coverage = self._direct_coverage_counts(chromosome, position)
        codes = set(variants) | set(coverage)
        output: list[AnnotationCount] = []

        if query.depth is not None:
            if query.depth == -1:
                targets = sorted(codes)
                rolled_variants = variants
                rolled_coverage = coverage
                aggregation = "direct"
            else:
                rolled_variants: dict[str, int] = defaultdict(int)
                rolled_coverage: dict[str, int] = defaultdict(int)
                for code, count in variants.items():
                    rolled_variants[self._oncotree.ancestor_at_depth(code, query.depth)] += count
                for code, count in coverage.items():
                    rolled_coverage[self._oncotree.ancestor_at_depth(code, query.depth)] += count
                targets = sorted(
                    set(self._oncotree.codes_at_depth(query.depth))
                    | set(rolled_variants)
                    | set(rolled_coverage)
                )
                aggregation = "rolled"
            output.extend(
                AnnotationCount(
                    code, aggregation, rolled_variants.get(code, 0), rolled_coverage.get(code, 0)
                )
                for code in targets
            )

        for node in sorted(query.nodes):
            output.append(
                AnnotationCount(
                    node,
                    "rolled",
                    sum(
                        count
                        for code, count in variants.items()
                        if self._oncotree.is_descendant(code, node)
                    ),
                    sum(
                        count
                        for code, count in coverage.items()
                        if self._oncotree.is_descendant(code, node)
                    ),
                )
            )

        existing_direct = {
            result.oncotree_code for result in output if result.aggregation == "direct"
        }
        output.extend(
            AnnotationCount(code, "direct", variants.get(code, 0), coverage.get(code, 0))
            for code in sorted(query.direct - existing_direct)
        )
        return output
