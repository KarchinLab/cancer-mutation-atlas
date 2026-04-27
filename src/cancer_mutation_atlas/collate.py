"""Core collation algorithm for the Cancer Mutation Atlas."""

from __future__ import annotations

import logging
from collections import defaultdict
from operator import attrgetter
from pathlib import Path
from typing import Any

from cancer_mutation_atlas.io import read_coverage, read_manifest, read_mutations, read_samples
from cancer_mutation_atlas.model import CoverageIndex, Interval, Mutation, OutputRow, Sample, UncoveredVariant, Variant

logger = logging.getLogger(__name__)


def load_studies(manifest_path: Path) -> tuple[CoverageIndex, list[Mutation]]:
    """Load all studies from a manifest file.

    Returns:
        A tuple of (CoverageIndex, all_mutations).
    """
    manifest = read_manifest(manifest_path)
    itc = CoverageIndex()
    all_mutations: list[Mutation] = []

    for i, study in enumerate(manifest["studies"], 1):
        logger.info("Loading study %d/%d: %s", i, len(manifest["studies"]), study["mutations"])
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
    itc: CoverageIndex,
    study: dict[str, Any],
    coverage_panel_col: int,
    sample_panel_col: str,
) -> None:
    """Group a study's samples and intervals by panel and add each group."""
    all_samples = read_samples(study["samples"], panel_col=sample_panel_col)
    all_intervals = read_coverage(study["coverage"], panel_col=coverage_panel_col)

    sample_groups: dict[str, list[Sample]] = defaultdict(list)
    for s in all_samples:
        assert s.panel is not None
        sample_groups[s.panel].append(Sample(s.sample_id, s.oncotree, s.study))

    interval_groups: dict[str, list[Interval]] = defaultdict(list)
    for iv in all_intervals:
        assert iv.panel is not None
        interval_groups[iv.panel].append(Interval(iv.contig, iv.start, iv.end))

    unused_panels = set(interval_groups) - set(sample_groups)
    if unused_panels:
        logger.warning(
            "Coverage panels defined but not used by any sample: %s",
            ", ".join(sorted(unused_panels)),
        )

    unknown_panels = set(sample_groups) - set(interval_groups)
    if unknown_panels:
        bad_samples = [
            s.sample_id
            for panel in unknown_panels
            for s in sample_groups[panel]
        ]
        raise ValueError(
            f"Samples assigned to panels with no coverage regions defined: "
            f"{', '.join(sorted(bad_samples))} "
            f"(unknown panels: {', '.join(sorted(unknown_panels))})"
        )

    for panel in sample_groups:
        itc.add_study(sample_groups[panel], interval_groups[panel])


def collate(
    itc: CoverageIndex,
    mutations: list[Mutation],
) -> tuple[list[OutputRow], list[UncoveredVariant]]:
    """Aggregate mutations into output rows.

    Returns:
        List of OutputRow sorted by genomic coordinate (contig, start).
    """
    # Group mutations by variant key -> set of carrier sample IDs
    variant_carriers: dict[Variant, set[str]] = defaultdict(set)
    for m in mutations:
        variant_carriers[m.variant_key()].add(m.sample)

    rows: list[OutputRow] = []
    uncovered: list[UncoveredVariant] = []
    total = len(variant_carriers)
    log_interval = 500_000

    # attrgetter is C-implemented and faster than a lambda for the sort key
    _sort_key = attrgetter("contig", "start", "ref", "alt")

    # Cache the last query_at result so variants at the same position
    # (multi-allelic sites) skip the bisect lookup entirely.
    _last_bed_key: tuple[str, int] | None = None
    _last_agg: tuple | None = None

    for i, key in enumerate(sorted(variant_carriers, key=_sort_key)):
        if i > 0 and i % log_interval == 0:
            logger.info("Collating variants: %d / %d (%.0f%%)", i, total, 100 * i / total)
        contig, start, ref, alt = key.contig, key.start, key.ref, key.alt
        carriers = variant_carriers[key]

        # Convert VCF 1-based to BED 0-based for interval tree query
        bed_pos = start - 1

        # One O(log B) bisect query per unique position; cache across same-position
        # variants (multi-allelic sites) so we never query the same position twice.
        bed_key = (contig, bed_pos)
        if bed_key != _last_bed_key:
            _last_agg = itc.query_at(contig, bed_pos)
            _last_bed_key = bed_key
        oncotree_total, study_total, active_groups = _last_agg  # type: ignore[misc]

        if not study_total:
            uncovered.append(UncoveredVariant(contig, start, ref, alt, tuple(carriers)))
            continue

        # Count carrier contributions — iterate only carriers (typically 1–5 per variant)
        oncotree_variant: dict[str, int] = defaultdict(int)
        study_variant: dict[str, int] = defaultdict(int)
        for sample_id in carriers:
            if itc.is_covered_from_groups(sample_id, active_groups):
                meta = itc.get_metadata(sample_id)
                oncotree_variant[meta.oncotree] += 1
                study_variant[meta.study] += 1

        # Skip variants where no carrier falls within any coverage region.
        # This happens when a mutation is called outside its study's coverage BED
        # but the position is incidentally covered by another study.
        if not study_variant:
            uncovered.append(UncoveredVariant(contig, start, ref, alt, tuple(carriers)))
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

    return rows, uncovered
