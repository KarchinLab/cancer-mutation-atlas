"""File I/O for Cancer Mutation Atlas input and output formats."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from cancer_mutation_atlas.model import OutputRow


def read_coverage(
    path: Path, panel_col: int | None = None
) -> list[tuple[str, int, int]] | list[tuple[str, int, int, str]]:
    """Read a BED coverage file (no header).

    Args:
        path: Path to the BED file.
        panel_col: Optional 0-based column index containing a panel identifier.

    Returns:
        List of (contig, start, end) tuples when *panel_col* is ``None``,
        or (contig, start, end, panel) tuples when *panel_col* is set.
    """
    intervals: list = []
    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if not row or row[0].startswith("#") or row[0].startswith("track"):
                continue
            base = (row[0], int(row[1]), int(row[2]))
            if panel_col is not None:
                intervals.append((*base, row[panel_col]))
            else:
                intervals.append(base)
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


def read_samples(
    path: Path, panel_col: str | None = None
) -> list[tuple[str, str, str]] | list[tuple[str, str, str, str]]:
    """Read a samples TSV file with header.

    Args:
        path: Path to the samples TSV file.
        panel_col: Optional column name containing a panel identifier.

    Returns:
        List of (sample_id, oncotree, study) tuples when *panel_col* is
        ``None``, or (sample_id, oncotree, study, panel) tuples when
        *panel_col* is set.
    """
    samples: list = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            base = (row["sample"], row["oncotree"], row["study"])
            if panel_col is not None:
                samples.append((*base, row[panel_col]))
            else:
                samples.append(base)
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
