"""File I/O for Cancer Mutation Atlas input and output formats."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from cancer_mutation_atlas.model import OutputRow


def read_coverage(path: Path) -> list[tuple[str, int, int]]:
    """Read a BED3 coverage file (no header).

    Returns list of (contig, start, end) tuples with integer coordinates.
    """
    intervals: list[tuple[str, int, int]] = []
    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if not row or row[0].startswith("#") or row[0].startswith("track"):
                continue
            intervals.append((row[0], int(row[1]), int(row[2])))
    return intervals


def read_mutations(path: Path) -> list[tuple[str, int, str, str, str]]:
    """Read a mutations TSV file with header.

    Returns list of (contig, start, ref, alt, sample) tuples.
    start is the 1-based VCF position as read from the file.
    """
    mutations: list[tuple[str, int, str, str, str]] = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            mutations.append(
                (
                    row["contig"],
                    int(row["start"]),
                    row["ref"],
                    row["alt"],
                    row["sample"],
                )
            )
    return mutations


def read_samples(path: Path) -> list[tuple[str, str, str]]:
    """Read a samples TSV file with header.

    Returns list of (sample_id, oncotree, study) tuples.
    """
    samples: list[tuple[str, str, str]] = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            samples.append((row["sample"], row["oncotree"], row["study"]))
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
