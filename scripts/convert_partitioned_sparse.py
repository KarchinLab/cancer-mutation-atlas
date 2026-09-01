"""Convert a partitioned CMA database to sparse numeric JSON count vectors.

Usage:
    uv run scripts/convert_partitioned_sparse.py \
        prepared/cma.partitioned.sqlite prepared/cma.sparse.sqlite

For example, ``{"IDC":123,"LUAD":45}`` becomes ``[[1,123],[2,45]]``, while
the OncoTree code strings are stored once in a small ``oncotree`` table.
The input is never modified.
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
SPARSE_SCHEMA_VERSION = 7


def _create_schema(conn: sqlite3.Connection) -> None:
    conn.executescript(f"""
        PRAGMA user_version = {SPARSE_SCHEMA_VERSION};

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

        CREATE TABLE coverage_counts (
            counts_id INTEGER NOT NULL PRIMARY KEY,
            direct_counts TEXT NOT NULL
        ) WITHOUT ROWID;
    """)


def _table_stats(conn: sqlite3.Connection) -> list[tuple[str, int, int | None]]:
    tables = ("variant", "coverage", "oncotree", "coverage_counts")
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
        (
            table,
            int(conn.execute(f"SELECT count(*) FROM {table}").fetchone()[0]),
            sizes.get(table),
        )
        for table in tables
    ]


def convert(source: Path, output: Path) -> None:
    source = source.resolve()
    output = output.resolve()
    if source == output:
        raise ValueError("source and output must be different paths")
    if not source.is_file():
        raise FileNotFoundError(source)
    if output.exists():
        raise FileExistsError(f"output already exists: {output}")
    source_bytes = source.stat().st_size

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
        mappings = conn.execute(
            "SELECT counts_id, direct_counts FROM source.coverage_counts ORDER BY counts_id"
        )
        for mappings_done, (counts_id, raw_counts) in enumerate(mappings, start=1):
            direct_counts = json.loads(raw_counts)
            sparse_counts: list[tuple[int, int]] = []
            for code, count in direct_counts.items():
                oncotree_id = code_ids.get(code)
                if oncotree_id is None:
                    oncotree_id = len(code_ids) + 1
                    code_ids[code] = oncotree_id
                    conn.execute("INSERT INTO oncotree VALUES (?, ?)", (oncotree_id, code))
                sparse_counts.append((oncotree_id, int(count)))
            conn.execute(
                "INSERT INTO coverage_counts VALUES (?, ?)",
                (
                    int(counts_id),
                    json.dumps(sparse_counts, separators=(",", ":")),
                ),
            )
            if mappings_done % 5_000 == 0:
                print(f"converted {mappings_done:,} mappings", file=sys.stderr)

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

    output_bytes = output.stat().st_size
    reduction = 100 * (source_bytes - output_bytes) / source_bytes
    print(f"database\t{output}")
    print(f"source_database_bytes\t{source_bytes}")
    print(f"database_bytes\t{output_bytes}")
    print(f"size_reduction_percent\t{reduction:.1f}")
    print("table\trows\tbytes")
    for table, rows, size in stats:
        print(f"{table}\t{rows}\t{size if size is not None else 'unavailable'}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    convert(args.source, args.output)


if __name__ == "__main__":
    main()
