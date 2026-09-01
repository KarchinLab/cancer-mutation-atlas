"""Benchmark CMA SQLite lookup and annotation-time OncoTree roll-up.

Usage:
    uv run scripts/benchmark_opencravat.py \
        prepared/cma.normalized.sqlite prepared/cma.partitioned.sqlite \
        prepared/oncotree.json --iterations 100000
"""

from __future__ import annotations

import argparse
import random
import sqlite3
import statistics
import time
from contextlib import closing
from pathlib import Path

from cancer_mutation_atlas.oncotree import OncoTree
from cancer_mutation_atlas.opencravat import AtlasDatabase, OncoTreeQuery


def _variant_sample(path: Path, limit: int, seed: int) -> list[tuple[str, int, str, str]]:
    with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as conn:
        variants = conn.execute(
            "SELECT DISTINCT chromosome, position, ref, alt FROM variant LIMIT ?", (limit,)
        ).fetchall()
    if not variants:
        raise ValueError("database contains no variants")
    random.Random(seed).shuffle(variants)
    return variants


def _database_stats(
    path: Path,
) -> tuple[int, int, int, int | None, int | None, int | None]:
    with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as conn:
        variant_rows = int(conn.execute("SELECT count(*) FROM variant").fetchone()[0])
        coverage_rows = int(conn.execute("SELECT count(*) FROM coverage").fetchone()[0])
        has_dictionary = conn.execute(
            "SELECT 1 FROM sqlite_schema WHERE type='table' AND name='coverage_counts'"
        ).fetchone()
        dictionary_rows = (
            int(conn.execute("SELECT count(*) FROM coverage_counts").fetchone()[0])
            if has_dictionary
            else 0
        )
        try:
            sizes = dict(
                conn.execute(
                    "SELECT name, sum(pgsize) FROM dbstat "
                    "WHERE name IN ('variant', 'coverage', 'coverage_counts') "
                    "GROUP BY name"
                )
            )
        except sqlite3.OperationalError:
            sizes = {}
    return (
        variant_rows,
        coverage_rows,
        dictionary_rows,
        sizes.get("variant"),
        sizes.get("coverage"),
        sizes.get("coverage_counts"),
    )


def _run(
    database: AtlasDatabase,
    variants: list[tuple[str, int, str, str]],
    query: OncoTreeQuery,
    iterations: int,
) -> tuple[float, float, float]:
    latencies = []
    started = time.perf_counter()
    for i in range(iterations):
        before = time.perf_counter_ns()
        database.annotate(*variants[i % len(variants)], query=query)
        latencies.append((time.perf_counter_ns() - before) / 1_000)
    elapsed = time.perf_counter() - started
    ordered = sorted(latencies)
    return iterations / elapsed, statistics.median(ordered), ordered[int(len(ordered) * 0.95)]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("database", type=Path, nargs="+")
    parser.add_argument("oncotree", type=Path)
    parser.add_argument("--iterations", type=int, default=100_000)
    parser.add_argument("--sample-size", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=74)
    args = parser.parse_args()

    tree = OncoTree.from_path(args.oncotree)
    queries = {
        "depth=-1": OncoTreeQuery(depth=-1),
        "depth=1": OncoTreeQuery(depth=1),
        "depth=1 + direct": OncoTreeQuery(depth=1, direct=frozenset({"BRCANOS", "IDC"})),
        "named nodes": OncoTreeQuery(depth=None, nodes=frozenset({"BREAST", "BOWEL", "BONE"})),
    }
    variants = _variant_sample(args.database[0], args.sample_size, args.seed)
    for path in args.database:
        (
            variant_rows,
            coverage_rows,
            dictionary_rows,
            variant_bytes,
            coverage_bytes,
            dictionary_bytes,
        ) = _database_stats(path)
        print(f"database\t{path}")
        print(f"database_bytes\t{path.stat().st_size}")
        print(f"variant_rows\t{variant_rows}")
        print(f"coverage_rows\t{coverage_rows}")
        if dictionary_rows:
            print(f"coverage_counts_rows\t{dictionary_rows}")
        if variant_bytes is not None and coverage_bytes is not None:
            print(f"variant_bytes\t{variant_bytes}")
            print(f"coverage_bytes\t{coverage_bytes}")
            if dictionary_bytes is not None:
                print(f"coverage_counts_bytes\t{dictionary_bytes}")
        print("query\tannotations_per_second\tmedian_us\tp95_us")
        with AtlasDatabase(path, tree) as database:
            # Warm SQLite's page cache before recording any mode.
            for variant in variants[: min(1_000, len(variants))]:
                database.annotate(*variant)
            for name, query in queries.items():
                throughput, median_us, p95_us = _run(database, variants, query, args.iterations)
                print(f"{name}\t{throughput:.1f}\t{median_us:.1f}\t{p95_us:.1f}")


if __name__ == "__main__":
    main()
