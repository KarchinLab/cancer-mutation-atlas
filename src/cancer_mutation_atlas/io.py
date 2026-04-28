"""File I/O for Cancer Mutation Atlas input and output formats."""

from __future__ import annotations

import csv
import dataclasses
import json
from pathlib import Path

from cancer_mutation_atlas.model import (
    CollateStats,
    Interval,
    LiftoverStats,
    Mutation,
    OutputRow,
    PanelLiftoverStats,
    PanelStats,
    Sample,
    SampleVariantDistribution,
    StudyStats,
    TmbDistribution,
    TopVariantEntry,
    UncoveredVariant,
    VariantTypeStats,
)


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


def write_liftover_stats(path: Path, stats: LiftoverStats) -> None:
    """Write LiftoverStats as a formatted JSON file."""
    with open(path, "w") as f:
        json.dump(dataclasses.asdict(stats), f, indent=2)
        f.write("\n")


def read_liftover_stats(path: Path) -> LiftoverStats:
    """Read a LiftoverStats object from a JSON file written by write_liftover_stats()."""
    with open(path) as f:
        d = json.load(f)
    return LiftoverStats(
        study=d["study"],
        panels={
            k: PanelLiftoverStats(**v) for k, v in d["panels"].items()
        },
        total_bp_before=d["total_bp_before"],
        total_bp_after=d["total_bp_after"],
        total_bp_lost=d["total_bp_lost"],
        total_pct_lost=d["total_pct_lost"],
    )


def _tmb_from_dict(d: dict | None) -> TmbDistribution | None:
    return TmbDistribution(**d) if d is not None else None


def _panel_stats_from_dict(d: dict) -> PanelStats:
    return PanelStats(
        n_samples=d["n_samples"],
        coverage_bp=d["coverage_bp"],
        tmb_per_mb=_tmb_from_dict(d.get("tmb_per_mb")),
        samples_below_min_tmb_coverage=d.get("samples_below_min_tmb_coverage", 0),
    )


def _study_stats_from_dict(d: dict) -> StudyStats:
    return StudyStats(
        total_samples=d["total_samples"],
        samples_with_any_mutation=d["samples_with_any_mutation"],
        samples_with_covered_mutation=d["samples_with_covered_mutation"],
        total_mutation_records=d["total_mutation_records"],
        unique_variants=d["unique_variants"],
        covered_unique_variants=d["covered_unique_variants"],
        coverage_bp=d["coverage_bp"],
        variant_types=VariantTypeStats(**d["variant_types"]),
        tmb_per_mb=_tmb_from_dict(d.get("tmb_per_mb")),
        panels={k: _panel_stats_from_dict(v) for k, v in d.get("panels", {}).items()},
    )


def read_collate_stats(path: Path) -> CollateStats:
    """Read a CollateStats object from a JSON file written by write_stats()."""
    with open(path) as f:
        d = json.load(f)
    return CollateStats(
        per_study={k: _study_stats_from_dict(v) for k, v in d["per_study"].items()},
        unknown_samples_in_mutations=d["unknown_samples_in_mutations"],
        unknown_mutation_records=d.get("unknown_mutation_records", 0),
        samples_missing_oncotree=d.get("samples_missing_oncotree", {}),
        samples_below_min_tmb_coverage=d.get("samples_below_min_tmb_coverage", {}),
        total_unique_variants=d["total_unique_variants"],
        covered_unique_variants=d["covered_unique_variants"],
        uncovered_unique_variants=d["uncovered_unique_variants"],
        uncovered_carrier_mismatch=d.get("uncovered_carrier_mismatch", 0),
        oncotree_sample_counts=d["oncotree_sample_counts"],
        oncotree_covered_variant_counts=d["oncotree_covered_variant_counts"],
        variant_types=VariantTypeStats(**d["variant_types"]),
        covered_variants_per_sample=SampleVariantDistribution(
            **d["covered_variants_per_sample"]
        ),
        top_variants=[TopVariantEntry(**e) for e in d["top_variants"]],
        top_variants_count=[TopVariantEntry(**e) for e in d.get("top_variants_count", [])],
        top_variants_by_oncotree={
            k: [TopVariantEntry(**e) for e in v]
            for k, v in d["top_variants_by_oncotree"].items()
        },
        top_variants_by_oncotree_count={
            k: [TopVariantEntry(**e) for e in v]
            for k, v in d.get("top_variants_by_oncotree_count", {}).items()
        },
    )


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
