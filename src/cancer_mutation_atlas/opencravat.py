"""Build and query the aggregate SQLite database used by the CMA annotator."""

from __future__ import annotations

import json
import os
import sqlite3
import tempfile
from collections import defaultdict
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path

import pyarrow.parquet as pq

from cancer_mutation_atlas.model import CoverageIndex
from cancer_mutation_atlas.oncotree import OncoTree

_NORMALIZED_SCHEMA_VERSION = 3
_PARTITIONED_SCHEMA_VERSION = 5
_COVERAGE_LAYOUTS = {"normalized", "partitioned"}


def _interval_bin(start: int, end: int) -> int:
    """Return the smallest UCSC-style bin containing a half-open interval."""
    last = end - 1
    if start >> 14 == last >> 14:
        return 4681 + (start >> 14)
    if start >> 17 == last >> 17:
        return 585 + (start >> 17)
    if start >> 20 == last >> 20:
        return 73 + (start >> 20)
    if start >> 23 == last >> 23:
        return 9 + (start >> 23)
    if start >> 26 == last >> 26:
        return 1 + (start >> 26)
    return 0


def _point_bins(position: int) -> tuple[int, int, int, int, int, int]:
    """Return all UCSC-style bins that can contain a genomic point."""
    return (
        0,
        1 + (position >> 26),
        9 + (position >> 23),
        73 + (position >> 20),
        585 + (position >> 17),
        4681 + (position >> 14),
    )


def _direct_coverage_intervals(
    segments: Iterable[tuple[str, int, int, dict[str, int]]],
) -> Iterator[tuple[str, int, int, str, int]]:
    """Merge global sweep segments independently by direct OncoTree code."""
    current_contig: str | None = None
    active: dict[str, tuple[int, int, int]] = {}

    for contig, start, end, counts in segments:
        if current_contig != contig:
            if current_contig is not None:
                for code, (old_start, old_end, old_count) in sorted(active.items()):
                    yield current_contig, old_start, old_end, code, old_count
            current_contig = contig
            active = {}

        previous_codes = set(active)
        for code in previous_codes | set(counts):
            previous = active.get(code)
            count = counts.get(code)
            if previous is not None and count == previous[2] and previous[1] == start:
                active[code] = (previous[0], end, previous[2])
                continue
            if previous is not None:
                yield contig, previous[0], previous[1], code, previous[2]
                del active[code]
            if count is not None:
                active[code] = (start, end, count)

    if current_contig is not None:
        for code, (start, end, count) in sorted(active.items()):
            yield current_contig, start, end, code, count


def _create_schema(conn: sqlite3.Connection, coverage_layout: str = "normalized") -> None:
    if coverage_layout not in _COVERAGE_LAYOUTS:
        raise ValueError(f"Unsupported coverage layout: {coverage_layout}")
    version = (
        _NORMALIZED_SCHEMA_VERSION
        if coverage_layout == "normalized"
        else _PARTITIONED_SCHEMA_VERSION
    )
    coverage_sql = (
        """
        CREATE TABLE coverage (
            chromosome TEXT NOT NULL,
            bin INTEGER NOT NULL,
            start INTEGER NOT NULL,
            end INTEGER NOT NULL,
            oncotree_code TEXT NOT NULL,
            count INTEGER NOT NULL CHECK (count > 0),
            PRIMARY KEY (chromosome, bin, start, oncotree_code),
            CHECK (start >= 0 AND end > start)
        ) WITHOUT ROWID;
    """
        if coverage_layout == "normalized"
        else """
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
    """
    )
    conn.executescript(f"""
        PRAGMA user_version = {version};
        CREATE TABLE variant (
            chromosome TEXT NOT NULL,
            position INTEGER NOT NULL,
            ref TEXT NOT NULL,
            alt TEXT NOT NULL,
            oncotree_code TEXT NOT NULL,
            count INTEGER NOT NULL CHECK (count > 0),
            PRIMARY KEY (chromosome, position, ref, alt, oncotree_code)
        ) WITHOUT ROWID;
        {coverage_sql}
    """)


def _atomic_database(path: Path) -> tuple[sqlite3.Connection, Path]:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, raw_temp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    os.close(fd)
    temp = Path(raw_temp)
    conn = sqlite3.connect(temp)
    return conn, temp


def write_coverage_database(
    path: Path, coverage: CoverageIndex, coverage_layout: str = "normalized"
) -> int:
    """Write direct OncoTree coverage in one of the benchmark layouts."""
    conn, temp = _atomic_database(path)
    try:
        _create_schema(conn, coverage_layout)
        segments = coverage.coverage_segments()
        if coverage_layout == "normalized":
            intervals = _direct_coverage_intervals(segments)
            cursor = conn.executemany(
                "INSERT INTO coverage VALUES (?, ?, ?, ?, ?, ?)",
                (
                    (chrom, _interval_bin(start, end), start, end, code, count)
                    for chrom, start, end, code, count in intervals
                ),
            )
        else:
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
        layouts = {
            _NORMALIZED_SCHEMA_VERSION: "normalized",
            _PARTITIONED_SCHEMA_VERSION: "partitioned",
        }
        if source_version not in layouts:
            raise ValueError(
                f"Unsupported coverage database schema {source_version}; "
                f"expected one of {sorted(layouts)}"
            )
        coverage_layout = layouts[source_version]
        _create_schema(conn, coverage_layout)
        if coverage_layout == "normalized":
            conn.execute(
                "INSERT INTO coverage SELECT chromosome, bin, start, end, "
                "oncotree_code, count FROM source.coverage"
            )
        else:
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
        conn.executemany(
            "INSERT INTO variant VALUES (?, ?, ?, ?, ?, ?)",
            (row for row in rows if row[-1] > 0),
        )
        variant_rows = conn.execute("SELECT count(*) FROM variant").fetchone()[0]
        conn.execute("ANALYZE")
        conn.commit()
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
        self._coverage_layout = (
            "partitioned"
            if "counts_id" in {row[1] for row in self._conn.execute("PRAGMA table_info(coverage)")}
            else "normalized"
        )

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
        if self._coverage_layout == "partitioned":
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
        return dict(
            self._conn.execute(
                "SELECT oncotree_code, count FROM coverage "
                "WHERE chromosome = ? AND bin IN (?, ?, ?, ?, ?, ?) "
                "AND start <= ? AND end > ?",
                (chromosome, *_point_bins(bed_position), bed_position, bed_position),
            )
        )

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
