"""File I/O for Cancer Mutation Atlas input and output formats."""

from __future__ import annotations

import csv
import dataclasses
import json
from pathlib import Path

from cancer_mutation_atlas.model import CollateStats, Interval, Mutation, OutputRow, Sample, UncoveredVariant


def read_coverage(path: Path, panel_col: int | None = None) -> list[Interval]:
    """Read a BED coverage file (no header).

    Args:
        path: Path to the BED file.
        panel_col: Optional 0-based column index containing a panel identifier.
    """
    intervals: list[Interval] = []
    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if not row or row[0].startswith("#") or row[0].startswith("track"):
                continue
            panel = row[panel_col] if panel_col is not None else None
            intervals.append(Interval(row[0], int(row[1]), int(row[2]), panel=panel))
    return intervals


def read_mutations(path: Path) -> list[Mutation]:
    """Read a mutations TSV file with header.

    start is the 1-based VCF position as read from the file.
    """
    mutations: list[Mutation] = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            mutations.append(
                Mutation(
                    contig=row["contig"],
                    start=int(row["start"]),
                    ref=row["ref"],
                    alt=row["alt"],
                    sample=row["sample"],
                )
            )
    return mutations


def read_samples(path: Path, panel_col: str | None = None) -> list[Sample]:
    """Read a samples TSV file with header.

    Args:
        path: Path to the samples TSV file.
        panel_col: Optional column name containing a panel identifier.
    """
    samples: list[Sample] = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            panel = row[panel_col] if panel_col is not None else None
            samples.append(
                Sample(
                    sample_id=row["sample"],
                    oncotree=row["oncotree"],
                    study=row["study"],
                    panel=panel,
                )
            )
    return samples


def read_manifest(path: Path) -> dict:
    """Read a test data manifest.json and resolve relative paths.

    Returns the parsed dict with file paths resolved relative to the
    manifest's parent directory.
    """
    base_dir = path.parent
    with open(path) as f:
        manifest = json.load(f)

    for study in manifest["studies"]:
        study["coverage"] = base_dir / study["coverage"]
        study["mutations"] = base_dir / study["mutations"]
        study["samples"] = base_dir / study["samples"]

    if "expected_output" in manifest:
        manifest["expected_output"] = base_dir / manifest["expected_output"]
    return manifest


OUTPUT_HEADER = [
    "contig",
    "start",
    "ref",
    "alt",
    "oncotree_types",
    "oncotree_variant_counts",
    "oncotree_sample_counts",
    "studies",
    "study_variant_counts",
    "study_sample_counts",
]


def write_uncovered(path: Path, variants: list[UncoveredVariant]) -> None:
    """Write uncovered variants (no carrier within any coverage region) as TSV."""
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["contig", "start", "ref", "alt", "carriers"])
        for v in variants:
            writer.writerow([v.contig, v.start, v.ref, v.alt, ",".join(sorted(v.carriers))])


def write_stats(path: Path, stats: CollateStats) -> None:
    """Write CollateStats as a formatted JSON file."""
    with open(path, "w") as f:
        json.dump(dataclasses.asdict(stats), f, indent=2)
        f.write("\n")


def write_output(path: Path, rows: list[OutputRow]) -> None:
    """Write the final CMA output as a TSV file with header."""
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(OUTPUT_HEADER)
        for row in rows:
            writer.writerow(
                [
                    row.contig,
                    row.start,
                    row.ref,
                    row.alt,
                    ",".join(row.oncotree_types),
                    ",".join(str(c) for c in row.oncotree_variant_counts),
                    ",".join(str(c) for c in row.oncotree_sample_counts),
                    ",".join(row.studies),
                    ",".join(str(c) for c in row.study_variant_counts),
                    ",".join(str(c) for c in row.study_sample_counts),
                ]
            )
