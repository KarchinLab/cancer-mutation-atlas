"""Benchmark CMA SQLite lookup and annotation-time OncoTree roll-up.

Usage:
    uv run scripts/benchmark_opencravat.py prepared/cma.sqlite \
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
    parser.add_argument("database", type=Path)
    parser.add_argument("oncotree", type=Path)
    parser.add_argument("--iterations", type=int, default=100_000)
    parser.add_argument("--sample-size", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=74)
    args = parser.parse_args()

    variants = _variant_sample(args.database, args.sample_size, args.seed)
    tree = OncoTree.from_path(args.oncotree)
    queries = {
        "depth=-1": OncoTreeQuery(depth=-1),
        "depth=1": OncoTreeQuery(depth=1),
        "depth=1 + direct": OncoTreeQuery(
            depth=1, direct=frozenset({"BRCANOS", "IDC"})
        ),
        "named nodes": OncoTreeQuery(
            depth=None, nodes=frozenset({"BREAST", "BOWEL", "BONE"})
        ),
    }
    print(f"database_bytes\t{args.database.stat().st_size}")
    print("query\tannotations_per_second\tmedian_us\tp95_us")
    with AtlasDatabase(args.database, tree) as database:
        # Warm SQLite's page cache before recording any mode.
        for variant in variants[: min(1_000, len(variants))]:
            database.annotate(*variant)
        for name, query in queries.items():
            throughput, median_us, p95_us = _run(
                database, variants, query, args.iterations
            )
            print(f"{name}\t{throughput:.1f}\t{median_us:.1f}\t{p95_us:.1f}")


if __name__ == "__main__":
    main()
