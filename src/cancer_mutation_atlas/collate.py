"""Core collation algorithm for the Cancer Mutation Atlas."""

from __future__ import annotations

import logging
from collections import defaultdict
from pathlib import Path
from typing import Any

from cancer_mutation_atlas.io import read_coverage, read_manifest, read_mutations, read_samples
from cancer_mutation_atlas.model import IntervalTreeCounts, OutputRow

logger = logging.getLogger(__name__)


def load_studies(manifest_path: Path) -> tuple[IntervalTreeCounts, list[tuple[str, int, str, str, str]]]:
    """Load all studies from a manifest file.

    Returns:
        A tuple of (IntervalTreeCounts, all_mutations) where all_mutations
        is the concatenated list of mutation tuples from all studies.
    """
    manifest = read_manifest(manifest_path)
    itc = IntervalTreeCounts()
    all_mutations: list[tuple[str, int, str, str, str]] = []

    for study in manifest["studies"]:
        coverage_panel_col: int | None = study.get("coverage_panel_col")
        sample_panel_col: str | None = study.get("sample_panel_col")
        mutations = read_mutations(study["mutations"])
        all_mutations.extend(mutations)

        if coverage_panel_col is not None and sample_panel_col is not None:
            _add_panelled_study(itc, study, coverage_panel_col, sample_panel_col)
        else:
            samples = read_samples(study["samples"])
            coverage = read_coverage(study["coverage"])
            itc.add_study(samples, coverage)

    return itc, all_mutations


def _add_panelled_study(
    itc: IntervalTreeCounts,
    study: dict[str, Any],
    coverage_panel_col: int,
    sample_panel_col: str,
) -> None:
    """Group a study's samples and intervals by panel and add each group."""
    samples_with_panel = read_samples(study["samples"], panel_col=sample_panel_col)
    coverage_with_panel = read_coverage(study["coverage"], panel_col=coverage_panel_col)

    sample_groups: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for sample_id, oncotree, study_name, panel in samples_with_panel:  # type: ignore[misc]
        sample_groups[panel].append((sample_id, oncotree, study_name))

    interval_groups: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    for contig, start, end, panel in coverage_with_panel:  # type: ignore[misc]
        interval_groups[panel].append((contig, start, end))

    unused_panels = set(interval_groups) - set(sample_groups)
    if unused_panels:
        logger.warning(
            "Coverage panels defined but not used by any sample: %s",
            ", ".join(sorted(unused_panels)),
        )

    unknown_panels = set(sample_groups) - set(interval_groups)
    if unknown_panels:
        bad_samples = [
            sample_id
            for panel in unknown_panels
            for sample_id, _, _ in sample_groups[panel]
        ]
        raise ValueError(
            f"Samples assigned to panels with no coverage regions defined: "
            f"{', '.join(sorted(bad_samples))} "
            f"(unknown panels: {', '.join(sorted(unknown_panels))})"
        )

    for panel in sample_groups:
        itc.add_study(sample_groups[panel], interval_groups[panel])


def collate(
    itc: IntervalTreeCounts,
    mutations: list[tuple[str, int, str, str, str]],
) -> list[OutputRow]:
    """Aggregate mutations into output rows.

    Args:
        itc: The populated IntervalTreeCounts structure.
        mutations: List of (contig, start, ref, alt, sample) tuples
            where start is a 1-based VCF position.

    Returns:
        List of OutputRow sorted by genomic coordinate (contig, start).
    """
    # Group mutations by variant key -> set of carrier sample IDs
    variant_carriers: dict[tuple[str, int, str, str], set[str]] = defaultdict(set)
    for contig, start, ref, alt, sample in mutations:
        variant_carriers[(contig, start, ref, alt)].add(sample)

    rows: list[OutputRow] = []

    for key in sorted(variant_carriers):
        contig, start, ref, alt = key
        carriers = variant_carriers[key]

        # Convert VCF 1-based to BED 0-based for interval tree query
        bed_pos = start - 1
        covered_samples = itc.samples_at(contig, bed_pos)

        # Aggregate by OncoTree type
        oncotree_variant: dict[str, int] = defaultdict(int)
        oncotree_total: dict[str, int] = defaultdict(int)
        for sample_id in covered_samples:
            meta = itc.get_metadata(sample_id)
            oncotree_total[meta.oncotree] += 1
            if sample_id in carriers:
                oncotree_variant[meta.oncotree] += 1

        # Aggregate by study
        study_variant: dict[str, int] = defaultdict(int)
        study_total: dict[str, int] = defaultdict(int)
        for sample_id in covered_samples:
            meta = itc.get_metadata(sample_id)
            study_total[meta.study] += 1
            if sample_id in carriers:
                study_variant[meta.study] += 1

        # Skip variants with no covered samples (outside all coverage regions)
        if not covered_samples:
            logger.warning(
                "Skipping variant %s:%d %s>%s — no samples have coverage at this position",
                contig,
                start,
                ref,
                alt,
            )
            continue

        # Only include OncoTree types with at least one carrier
        oncotree_labels = sorted(t for t in oncotree_variant if oncotree_variant[t] > 0)
        # Only include studies with at least one carrier
        study_labels = sorted(s for s in study_variant if study_variant[s] > 0)

        rows.append(OutputRow(
            contig=contig,
            start=start,
            ref=ref,
            alt=alt,
            oncotree_types=oncotree_labels,
            oncotree_variant_counts=[oncotree_variant[t] for t in oncotree_labels],
            oncotree_sample_counts=[oncotree_total[t] for t in oncotree_labels],
            studies=study_labels,
            study_variant_counts=[study_variant[s] for s in study_labels],
            study_sample_counts=[study_total[s] for s in study_labels],
        ))

    return rows
