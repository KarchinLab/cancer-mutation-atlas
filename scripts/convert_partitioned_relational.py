"""Convert a dictionary-encoded partitioned CMA database to relational counts.

Usage:
    uv run scripts/convert_partitioned_relational.py \
        prepared/cma.partitioned.sqlite prepared/cma.relational.sqlite

The input is never modified. The output is built under a temporary name and
atomically moved into place only after the conversion succeeds.
"""

from __future__ import annotations

import argparse
import json
import os
import sqlite3
import sys
import tempfile
from pathlib import Path

SOURCE_SCHEMA_VERSION = 5
RELATIONAL_SCHEMA_VERSION = 6


def _create_schema(conn: sqlite3.Connection) -> None:
    conn.executescript(f"""
        PRAGMA user_version = {RELATIONAL_SCHEMA_VERSION};

        CREATE TABLE variant (
            chromosome TEXT NOT NULL,
            position INTEGER NOT NULL,
            ref TEXT NOT NULL,
            alt TEXT NOT NULL,
            oncotree_code TEXT NOT NULL,
            count INTEGER NOT NULL CHECK (count > 0),
            PRIMARY KEY (chromosome, position, ref, alt, oncotree_code)
        ) WITHOUT ROWID;

        CREATE TABLE coverage (
            chromosome TEXT NOT NULL,
            start INTEGER NOT NULL,
            end INTEGER NOT NULL,
            counts_id INTEGER NOT NULL,
            PRIMARY KEY (chromosome, start),
            CHECK (start >= 0 AND end > start)
        ) WITHOUT ROWID;

        CREATE TABLE oncotree (
            oncotree_id INTEGER NOT NULL PRIMARY KEY,
            oncotree_code TEXT NOT NULL
        ) WITHOUT ROWID;

        CREATE TABLE coverage_count (
            counts_id INTEGER NOT NULL,
            oncotree_id INTEGER NOT NULL,
            count INTEGER NOT NULL,
            PRIMARY KEY (counts_id, oncotree_id)
        ) WITHOUT ROWID;
    """)


def _table_stats(conn: sqlite3.Connection) -> list[tuple[str, int, int | None]]:
    tables = ("variant", "coverage", "oncotree", "coverage_count")
    try:
        sizes = dict(
            conn.execute(
                "SELECT name, sum(pgsize) FROM dbstat WHERE name IN (?, ?, ?, ?) GROUP BY name",
                tables,
            )
        )
    except sqlite3.OperationalError:
        sizes = {}
    return [
        (table, int(conn.execute(f"SELECT count(*) FROM {table}").fetchone()[0]), sizes.get(table))
        for table in tables
    ]


def convert(source: Path, output: Path, batch_size: int = 100_000) -> None:
    source = source.resolve()
    output = output.resolve()
    if source == output:
        raise ValueError("source and output must be different paths")
    if not source.is_file():
        raise FileNotFoundError(source)
    if output.exists():
        raise FileExistsError(f"output already exists: {output}")

    output.parent.mkdir(parents=True, exist_ok=True)
    fd, raw_temp = tempfile.mkstemp(prefix=f".{output.name}.", suffix=".tmp", dir=output.parent)
    os.close(fd)
    temp = Path(raw_temp)
    conn = sqlite3.connect(temp)
    try:
        conn.execute("PRAGMA journal_mode = OFF")
        conn.execute("PRAGMA synchronous = OFF")
        conn.execute("PRAGMA locking_mode = EXCLUSIVE")
        conn.execute("ATTACH DATABASE ? AS source", (str(source),))
        source_version = int(conn.execute("PRAGMA source.user_version").fetchone()[0])
        if source_version != SOURCE_SCHEMA_VERSION:
            raise ValueError(
                f"source schema is version {source_version}; expected {SOURCE_SCHEMA_VERSION}"
            )

        source_columns = {str(row[1]) for row in conn.execute("PRAGMA source.table_info(coverage)")}
        if "counts_id" not in source_columns:
            raise ValueError("source is not a dictionary-encoded partitioned database")

        _create_schema(conn)
        conn.execute("INSERT INTO variant SELECT * FROM source.variant")
        conn.execute("INSERT INTO coverage SELECT * FROM source.coverage")

        code_ids: dict[str, int] = {}
        count_batch: list[tuple[int, int, int]] = []
        count_rows = 0
        mappings = conn.execute(
            "SELECT counts_id, direct_counts FROM source.coverage_counts ORDER BY counts_id"
        )
        for mappings_done, (counts_id, raw_counts) in enumerate(mappings, start=1):
            direct_counts = json.loads(raw_counts)
            for code, count in direct_counts.items():
                oncotree_id = code_ids.get(code)
                if oncotree_id is None:
                    oncotree_id = len(code_ids) + 1
                    code_ids[code] = oncotree_id
                    conn.execute("INSERT INTO oncotree VALUES (?, ?)", (oncotree_id, code))
                count_batch.append((int(counts_id), oncotree_id, int(count)))
                if len(count_batch) >= batch_size:
                    conn.executemany("INSERT INTO coverage_count VALUES (?, ?, ?)", count_batch)
                    count_rows += len(count_batch)
                    count_batch.clear()
            if mappings_done % 5_000 == 0:
                print(
                    f"converted {mappings_done:,} mappings, "
                    f"{count_rows + len(count_batch):,} count rows",
                    file=sys.stderr,
                )

        if count_batch:
            conn.executemany("INSERT INTO coverage_count VALUES (?, ?, ?)", count_batch)
            count_rows += len(count_batch)

        conn.execute("ANALYZE")
        conn.commit()
        conn.execute("DETACH DATABASE source")
        stats = _table_stats(conn)
        conn.close()
        os.replace(temp, output)
    except BaseException:
        conn.close()
        temp.unlink(missing_ok=True)
        raise

    print(f"database\t{output}")
    print(f"database_bytes\t{output.stat().st_size}")
    print("table\trows\tbytes")
    for table, rows, size in stats:
        print(f"{table}\t{rows}\t{size if size is not None else 'unavailable'}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--batch-size", type=int, default=100_000)
    args = parser.parse_args()
    if args.batch_size < 1:
        parser.error("--batch-size must be positive")
    convert(args.source, args.output, args.batch_size)


if __name__ == "__main__":
    main()
