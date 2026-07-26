"""Core collation algorithm for the Cancer Mutation Atlas."""

from __future__ import annotations

import heapq
import logging
import statistics
from collections import defaultdict
from collections.abc import Iterable
from operator import attrgetter
from pathlib import Path
from typing import Any

from cancer_mutation_atlas.io import read_coverage, read_manifest, read_mutations, read_samples
from cancer_mutation_atlas.model import (
    AtlasStats,
    CollateDropoutStats,
    CoverageIndex,
    Interval,
    Mutation,
    OutputRow,
    PanelStats,
    Sample,
    SampleCoverageRecord,
    SampleRow,
    SampleVariantDistribution,
    StudyStats,
    TmbDistribution,
    TopVariantEntry,
    UncoveredVariant,
    Variant,
    VariantTypeStats,
)

_TOP_N_GLOBAL = 50
_TOP_N_ONCOTREE = 20
_MIN_ONCOTREE_SAMPLES = 50  # minimum samples to include a cancer type in per-type top-variants

# Minimum panel coverage to compute TMB.  Panels smaller than this produce
# wildly unstable mut/Mb estimates (e.g. 1 bp coverage → 10^6 mut/Mb).
_MIN_TMB_COVERAGE_BP = 100_000  # 0.1 Mb

_TRANSITIONS = frozenset({("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})

_WILSON_Z = 1.96  # 95% CI


def _wilson_lower(k: int, n: int) -> float:
    """Lower bound of the Wilson score confidence interval for k successes in n trials."""
    if n == 0:
        return 0.0
    p = k / n
    z2 = _WILSON_Z * _WILSON_Z
    return (p + z2 / (2 * n) - _WILSON_Z * (p * (1 - p) / n + z2 / (4 * n * n)) ** 0.5) / (
        1 + z2 / n
    )


def _classify_variant(ref: str, alt: str) -> tuple[str, bool | None]:
    """Return (variant_class, is_transition|None)."""
    rlen, alen = len(ref), len(alt)
    if rlen == 1 and alen == 1:
        return "snp", (ref.upper(), alt.upper()) in _TRANSITIONS
    if alen > rlen:
        return "insertion", None
    if rlen > alen:
        return "deletion", None
    if rlen == alen:
        return "mnp", None
    return "other", None


def _compute_variant_types(ref_alts: Iterable[tuple[str, str]]) -> VariantTypeStats:
    """Tally variant classes and Ti/Tv ratio from an iterable of (ref, alt) pairs."""
    counts: dict[str, int] = defaultdict(int)
    ti = tv = 0
    for ref, alt in ref_alts:
        vclass, is_ti = _classify_variant(ref, alt)
        counts[vclass] += 1
        if is_ti is True:
            ti += 1
        elif is_ti is False:
            tv += 1
    return VariantTypeStats(
        snp=counts["snp"],
        insertion=counts["insertion"],
        deletion=counts["deletion"],
        mnp=counts["mnp"],
        other=counts["other"],
        titv_ratio=ti / tv if tv > 0 else None,
    )


def _sample_variant_distribution(
    all_counts: list[int],
) -> SampleVariantDistribution:
    """Compute summary statistics over per-sample covered-variant counts."""
    s = sorted(all_counts)
    n = len(s)
    zeros = sum(1 for x in s if x == 0)
    if n == 0:
        return SampleVariantDistribution(
            samples_with_zero=0, min=0, p25=0.0, median=0.0, mean=0.0, p75=0.0, p95=0.0, max=0
        )

    def _pct(p: float) -> float:
        idx = max(0, min(n - 1, int(n * p)))
        return float(s[idx])

    return SampleVariantDistribution(
        samples_with_zero=zeros,
        min=s[0],
        p25=_pct(0.25),
        median=float(statistics.median(s)),
        mean=statistics.mean(s),
        p75=_pct(0.75),
        p95=_pct(0.95),
        max=s[-1],
    )

def _tmb_distribution(values: list[float]) -> TmbDistribution | None:
    """Compute muts/Mb distribution summary from per-sample TMB values."""
    if not values:
        return None
    s = sorted(values)
    n = len(s)

    def _pct(p: float) -> float:
        return s[max(0, min(n - 1, int(n * p)))]

    return TmbDistribution(
        n_samples=n,
        min=s[0],
        p25=_pct(0.25),
        median=float(statistics.median(s)),
        mean=statistics.mean(s),
        p75=_pct(0.75),
        p95=_pct(0.95),
        max=s[-1],
    )


logger = logging.getLogger(__name__)


def partition_by_oncotree(
    samples: list[Sample],
    valid_codes: set[str] | None,
) -> tuple[list[Sample], dict[str, int]]:
    """Split samples into those with a valid OncoTree code and those without.

    A sample is excluded when its ``oncotree`` code is blank/whitespace, or —
    when ``valid_codes`` is supplied — when the code is not in that taxonomy.
    Excluded samples cannot be used for prevalence counting and are dropped
    before they enter the coverage index.

    Returns:
        (kept, excluded_by_study) where excluded_by_study maps study name to
        the number of excluded samples.
    """
    kept: list[Sample] = []
    excluded_by_study: dict[str, int] = defaultdict(int)
    for s in samples:
        code = s.oncotree.strip() if s.oncotree else ""
        if not code or (valid_codes is not None and code not in valid_codes):
            excluded_by_study[s.study] += 1
        else:
            kept.append(s)
    return kept, dict(excluded_by_study)


def load_studies(
    manifest_path: Path,
    valid_codes: set[str] | None = None,
) -> tuple[CoverageIndex, list[Mutation], dict[str, int], set[str]]:
    """Load all studies from a manifest file.

    Samples whose OncoTree code does not validate against ``valid_codes``
    (blank, or not in the taxonomy) are excluded before entering the coverage
    index so they do not inflate prevalence denominators.

    Returns:
        A tuple of (CoverageIndex, all_mutations, excluded_oncotree,
        excluded_sample_ids) where excluded_oncotree maps study name to the
        count of excluded samples and excluded_sample_ids is the set of their
        sample IDs.  The IDs let ``collate`` distinguish a mutation belonging to
        an OncoTree-excluded sample (known, but dropped) from one belonging to a
        truly unknown sample (absent from every samples table).
    """
    manifest = read_manifest(manifest_path)
    itc = CoverageIndex()
    all_mutations: list[Mutation] = []
    excluded_oncotree: dict[str, int] = defaultdict(int)
    excluded_sample_ids: set[str] = set()

    for i, study in enumerate(manifest["studies"], 1):
        logger.info("Loading study %d/%d: %s", i, len(manifest["studies"]), study["mutations"])
        coverage_panel_col: int | None = study.get("coverage_panel_col")
        sample_panel_col: str | None = study.get("sample_panel_col")
        mutations = read_mutations(study["mutations"])
        all_mutations.extend(mutations)

        if coverage_panel_col is not None and sample_panel_col is not None:
            excluded, excluded_ids = _add_panelled_study(
                itc, study, coverage_panel_col, sample_panel_col, valid_codes
            )
        else:
            raw_samples = read_samples(study["samples"])
            kept_samples, excluded = partition_by_oncotree(raw_samples, valid_codes)
            kept_ids = {s.sample_id for s in kept_samples}
            excluded_ids = {s.sample_id for s in raw_samples if s.sample_id not in kept_ids}
            coverage = read_coverage(study["coverage"])
            itc.add_study(kept_samples, coverage)

        for study_name, n in excluded.items():
            excluded_oncotree[study_name] += n
        excluded_sample_ids |= excluded_ids

    logger.info(
        "Loaded %d samples and %d mutation records (%d excluded — invalid oncotree)",
        len(itc.sample_metadata),
        len(all_mutations),
        sum(excluded_oncotree.values()),
    )
    return itc, all_mutations, dict(excluded_oncotree), excluded_sample_ids


def _add_panelled_study(
    itc: CoverageIndex,
    study: dict[str, Any],
    coverage_panel_col: int,
    sample_panel_col: str,
    valid_codes: set[str] | None = None,
) -> tuple[dict[str, int], set[str]]:
    """Group a study's samples and intervals by panel and add each group.

    Returns ``(excluded_by_study, excluded_sample_ids)`` for the samples dropped
    for invalid OncoTree codes — the per-study counts and the dropped IDs.
    """
    raw_samples = read_samples(study["samples"], panel_col=sample_panel_col)
    kept_samples, excluded = partition_by_oncotree(raw_samples, valid_codes)
    kept_ids = {s.sample_id for s in kept_samples}
    excluded_ids = {s.sample_id for s in raw_samples if s.sample_id not in kept_ids}
    all_intervals = read_coverage(study["coverage"], panel_col=coverage_panel_col)

    sample_groups: dict[str, list[Sample]] = defaultdict(list)
    for s in kept_samples:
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

    for panel, samples in sample_groups.items():
        itc.add_study(samples, interval_groups[panel], label=panel)

    return excluded, excluded_ids


def collate(
    itc: CoverageIndex,
    mutations: list[Mutation],
    excluded_oncotree: dict[str, int] | None = None,
    excluded_sample_ids: set[str] | None = None,
) -> tuple[list[OutputRow], list[UncoveredVariant], CollateDropoutStats, list[SampleRow], list[SampleCoverageRecord]]:
    """Aggregate mutations into output rows.

    Args:
        excluded_oncotree: Per-study count of samples dropped before indexing
            because their OncoTree code was blank or not in the taxonomy.
            Reported in ``dropout_stats.samples_missing_oncotree``.
        excluded_sample_ids: Sample IDs dropped for invalid OncoTree codes.
            Their mutations are ignored rather than counted as
            ``unknown_mutation_records`` — the sample is known, just excluded.

    Returns:
        (rows, uncovered, dropout_stats, sample_rows, sample_coverage)
        where rows are sorted by genomic coordinate and sample_coverage
        provides per-sample coverage metadata for post-filter stats computation.
    """
    excluded_ids = excluded_sample_ids or set()

    # --- Pre-pass: per-study counts from raw mutations -----------------------
    study_mutation_records: dict[str, int] = defaultdict(int)
    study_all_variants: dict[str, set[Variant]] = defaultdict(set)
    study_samples_with_mutation: dict[str, set[str]] = defaultdict(set)
    unknown_sample_ids: set[str] = set()
    unknown_mutation_records = 0

    for m in mutations:
        if m.sample in itc.sample_metadata:
            info = itc.get_metadata(m.sample)
            study_mutation_records[info.study] += 1
            study_all_variants[info.study].add(m.variant_key())
            study_samples_with_mutation[info.study].add(m.sample)
        elif m.sample in excluded_ids:
            # Known sample dropped for an invalid OncoTree code — already
            # accounted for in samples_missing_oncotree; not an unknown sample.
            continue
        else:
            unknown_sample_ids.add(m.sample)
            unknown_mutation_records += 1

    # Group mutations by variant key -> {sample_id: (alt_depth, total_depth)}
    variant_carriers: dict[Variant, dict[str, tuple[int | None, int | None]]] = defaultdict(dict)
    for m in mutations:
        variant_carriers[m.variant_key()][m.sample] = (m.alt_depth, m.total_depth)

    # --- Main collation loop --------------------------------------------------
    rows: list[OutputRow] = []
    sample_rows: list[SampleRow] = []
    uncovered: list[UncoveredVariant] = []

    total = len(variant_carriers)
    log_interval = 500_000

    _sort_key = attrgetter("contig", "start", "ref", "alt")

    _last_bed_key: tuple[str, int] | None = None
    _last_agg: tuple | None = None

    # Stats accumulators
    study_covered_variants: dict[str, set[Variant]] = defaultdict(set)
    sample_covered_count: dict[str, int] = defaultdict(int)
    study_bad_read_counts: dict[str, int] = defaultdict(int)
    uncovered_carrier_mismatch = 0  # position covered somewhere but no carrier is in that study

    for i, key in enumerate(sorted(variant_carriers, key=_sort_key)):
        if i > 0 and i % log_interval == 0:
            logger.info("Collating variants: %d / %d (%.0f%%)", i, total, 100 * i / total)
        contig, start, ref, alt = key.contig, key.start, key.ref, key.alt
        carriers = variant_carriers[key]

        bed_pos = start - 1

        bed_key = (contig, bed_pos)
        if bed_key != _last_bed_key:
            _last_agg = itc.query_at(contig, bed_pos)
            _last_bed_key = bed_key
        oncotree_total, study_total, active_groups = _last_agg  # type: ignore[misc]

        if not study_total:
            uncovered.append(UncoveredVariant(contig, start, ref, alt, tuple(carriers)))
            continue

        oncotree_variant: dict[str, int] = defaultdict(int)
        study_variant: dict[str, int] = defaultdict(int)
        for sample_id, (alt_depth, total_depth) in carriers.items():
            if itc.is_covered_from_groups(sample_id, active_groups):
                meta = itc.get_metadata(sample_id)
                oncotree_variant[meta.oncotree] += 1
                study_variant[meta.study] += 1
                study_covered_variants[meta.study].add(key)
                sample_covered_count[sample_id] += 1
                bad_reads = (
                    alt_depth is not None
                    and total_depth is not None
                    and (alt_depth < 0 or total_depth < 0 or alt_depth > total_depth)
                )
                if bad_reads:
                    study_bad_read_counts[meta.study] += 1
                    vaf = None
                else:
                    vaf = alt_depth / total_depth if alt_depth is not None and total_depth else None
                sample_rows.append(SampleRow(
                    contig=contig,
                    start=start,
                    ref=ref,
                    alt=alt,
                    sample=sample_id,
                    oncotree=meta.oncotree,
                    study=meta.study,
                    alt_depth=alt_depth,
                    total_depth=total_depth,
                    vaf=vaf,
                ))

        if not study_variant:
            uncovered.append(UncoveredVariant(contig, start, ref, alt, tuple(carriers)))
            uncovered_carrier_mismatch += 1
            continue

        oncotree_labels = sorted(t for t in oncotree_variant if oncotree_variant[t] > 0)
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

    # --- Build CollateDropoutStats and SampleCoverageRecord list -------------
    # Samples with invalid OncoTree codes were already excluded before indexing
    # (see load_studies / partition_by_oncotree); the per-study counts arrive via
    # excluded_oncotree.  Every sample remaining in the index has a valid code.
    oncotree_sample_counts: dict[str, int] = defaultdict(int)
    for info in itc.sample_metadata.values():
        oncotree_sample_counts[info.oncotree] += 1
    missing_oncotree: dict[str, int] = dict(excluded_oncotree or {})

    study_sample_totals: dict[str, int] = defaultdict(int)
    for info in itc.sample_metadata.values():
        study_sample_totals[info.study] += 1

    coverage_bp = itc.coverage_bp_by_study()
    sample_bp = itc.coverage_bp_per_sample()

    # Track which samples fall below the minimum TMB coverage threshold.
    # This is a function of panel size only, independent of variant counts.
    study_below_tmb: dict[str, int] = defaultdict(int)
    panel_below_tmb: dict[tuple[str, str], int] = defaultdict(int)
    for sid, info in itc.sample_metadata.items():
        bp = sample_bp.get(sid, 0)
        panel_label = itc.sample_panel_label(sid)
        if bp < _MIN_TMB_COVERAGE_BP:
            study_below_tmb[info.study] += 1
            if panel_label is not None:
                panel_below_tmb[(info.study, panel_label)] += 1

    # Panel metadata (n_samples, coverage_bp, below-TMB count; no TMB distributions yet)
    study_panels: dict[str, dict[str, PanelStats]] = defaultdict(dict)
    for study, label, n_samples, cov_bp in itc.panel_group_info():
        study_panels[study][label] = PanelStats(
            n_samples=n_samples,
            coverage_bp=cov_bp,
            tmb_per_mb=None,   # computed post-filter in compute_atlas_stats
            samples_below_min_tmb_coverage=panel_below_tmb.get((study, label), 0),
        )

    all_study_names = set(study_sample_totals) | set(study_mutation_records)
    per_study: dict[str, StudyStats] = {}
    for study_name in sorted(all_study_names):
        covered_v = study_covered_variants.get(study_name, set())
        samples_with_covered = {
            sid for sid in itc.sample_metadata
            if itc.sample_metadata[sid].study == study_name
            and sid in sample_covered_count
        }
        per_study[study_name] = StudyStats(
            total_samples=study_sample_totals.get(study_name, 0),
            samples_with_any_mutation=len(study_samples_with_mutation.get(study_name, set())),
            samples_with_covered_mutation=len(samples_with_covered),
            total_mutation_records=study_mutation_records.get(study_name, 0),
            unique_variants=len(study_all_variants.get(study_name, set())),
            covered_unique_variants=len(covered_v),
            coverage_bp=coverage_bp.get(study_name, 0),
            # variant_types / tmb_per_mb intentionally absent — computed post-filter
            panels=study_panels.get(study_name, {}),
            mutations_with_bad_read_data=study_bad_read_counts.get(study_name, 0),
        )

    dropout_stats = CollateDropoutStats(
        per_study=per_study,
        unknown_samples_in_mutations=len(unknown_sample_ids),
        unknown_mutation_records=unknown_mutation_records,
        samples_missing_oncotree=dict(missing_oncotree),
        samples_below_min_tmb_coverage=dict(study_below_tmb),
        total_unique_variants=len(variant_carriers),
        covered_unique_variants=len(rows),
        uncovered_unique_variants=len(uncovered),
        uncovered_carrier_mismatch=uncovered_carrier_mismatch,
        oncotree_sample_counts=dict(sorted(oncotree_sample_counts.items())),
    )

    sample_coverage = [
        SampleCoverageRecord(
            sample_id=sid,
            study=info.study,
            panel=itc.sample_panel_label(sid),
            oncotree=info.oncotree,
            coverage_bp=sample_bp.get(sid, 0),
        )
        for sid, info in itc.sample_metadata.items()
    ]

    return rows, uncovered, dropout_stats, sample_rows, sample_coverage


# ---------------------------------------------------------------------------
# Post-filter atlas statistics
# ---------------------------------------------------------------------------

def _row_to_entry(row: OutputRow, carrier_count: int, covered_samples: int) -> TopVariantEntry:
    return TopVariantEntry(
        contig=row.contig,
        start=row.start,
        ref=row.ref,
        alt=row.alt,
        carrier_count=carrier_count,
        covered_samples=covered_samples,
        fraction=carrier_count / covered_samples,
    )


def compute_atlas_stats(
    rows: list[OutputRow],
    sample_coverage: list[SampleCoverageRecord],
    sample_variant_counts: dict[str, int],
    oncotree_sample_counts: dict[str, int],
    samples_below_min_tmb_coverage: dict[str, int],
) -> AtlasStats:
    """Compute post-filter atlas quality statistics.

    Args:
        rows: Germline-filtered OutputRows from the final atlas.
        sample_coverage: Per-sample coverage records produced during collation.
        sample_variant_counts: Dict mapping sample_id → number of covered variants
            in the filtered atlas.  Typically built from atlas.per_sample.parquet.
        oncotree_sample_counts: Dict mapping oncotree code → registered sample count.
            Passed through from CollateDropoutStats (doesn't change with filtering).
        samples_below_min_tmb_coverage: Per-study count of samples excluded from
            TMB due to insufficient panel coverage.  Passed through from
            CollateDropoutStats (depends only on panel size, not variant counts).

    Returns:
        AtlasStats with all variant quality metrics computed from filtered rows.
    """
    # --- Variant types (global) ----------------------------------------------
    global_vtype = _compute_variant_types((r.ref, r.alt) for r in rows)

    # --- Oncotree covered variant counts -------------------------------------
    oncotree_covered_variant_counts: dict[str, int] = defaultdict(int)
    for row in rows:
        for t in row.oncotree_types:
            oncotree_covered_variant_counts[t] += 1

    # --- Per-study variant stats ---------------------------------------------
    study_covered_variants: dict[str, set[tuple[str, int, str, str]]] = defaultdict(set)
    for row in rows:
        for study in row.studies:
            study_covered_variants[study].add((row.contig, row.start, row.ref, row.alt))

    # --- TMB per study and per panel from filtered variant counts ------------
    study_tmb_values: dict[str, list[float]] = defaultdict(list)
    panel_tmb_values: dict[tuple[str, str], list[float]] = defaultdict(list)

    # Build panel → (n_samples, coverage_bp, below_tmb_count) from sample_coverage
    panel_n_samples: dict[tuple[str, str], int] = defaultdict(int)
    panel_coverage_bp: dict[tuple[str, str], int] = {}
    panel_below_count: dict[tuple[str, str], int] = defaultdict(int)

    for rec in sample_coverage:
        bp = rec.coverage_bp
        if rec.panel is not None:
            key = (rec.study, rec.panel)
            panel_n_samples[key] += 1
            panel_coverage_bp[key] = bp   # same for all samples in a panel
            if bp < _MIN_TMB_COVERAGE_BP:
                panel_below_count[key] += 1
        if bp >= _MIN_TMB_COVERAGE_BP:
            tmb = sample_variant_counts.get(rec.sample_id, 0) / (bp / 1_000_000)
            study_tmb_values[rec.study].append(tmb)
            if rec.panel is not None:
                panel_tmb_values[(rec.study, rec.panel)].append(tmb)

    # Build PanelStats with post-filter TMB
    study_panels: dict[str, dict[str, PanelStats]] = defaultdict(dict)
    for (study, panel), n in panel_n_samples.items():
        study_panels[study][panel] = PanelStats(
            n_samples=n,
            coverage_bp=panel_coverage_bp.get((study, panel), 0),
            tmb_per_mb=_tmb_distribution(panel_tmb_values.get((study, panel), [])),
            samples_below_min_tmb_coverage=panel_below_count.get((study, panel), 0),
        )

    # Collect all study names seen in either rows or sample_coverage
    all_study_names = set(study_covered_variants) | {rec.study for rec in sample_coverage}
    per_study: dict[str, StudyStats] = {}
    for study_name in sorted(all_study_names):
        covered_v = study_covered_variants.get(study_name, set())
        per_study[study_name] = StudyStats(
            total_samples=0,          # not used from AtlasStats (comes from dropout)
            samples_with_any_mutation=0,
            samples_with_covered_mutation=0,
            total_mutation_records=0,
            unique_variants=0,
            covered_unique_variants=len(covered_v),
            coverage_bp=0,            # not used from AtlasStats (comes from dropout)
            variant_types=_compute_variant_types(
                (v[2], v[3]) for v in covered_v  # (ref, alt) from key tuple
            ),
            tmb_per_mb=_tmb_distribution(study_tmb_values.get(study_name, [])),
            panels=study_panels.get(study_name, {}),
        )

    # --- Per-sample variant distribution (post-filter) -----------------------
    all_counts = [sample_variant_counts.get(rec.sample_id, 0) for rec in sample_coverage]
    dist = _sample_variant_distribution(all_counts)

    # --- Top variants: global and per top-N oncotree types -------------------
    top_variants = [
        _row_to_entry(r, sum(r.study_variant_counts), sum(r.study_sample_counts))
        for r in heapq.nlargest(
            _TOP_N_GLOBAL,
            rows,
            key=lambda r: _wilson_lower(sum(r.study_variant_counts), sum(r.study_sample_counts)),
        )
    ]
    top_variants_count = [
        _row_to_entry(r, sum(r.study_variant_counts), sum(r.study_sample_counts))
        for r in heapq.nlargest(
            _TOP_N_GLOBAL,
            rows,
            key=lambda r: sum(r.study_variant_counts),
        )
    ]

    top_oncotree = sorted(
        (t for t in oncotree_sample_counts if oncotree_sample_counts[t] > _MIN_ONCOTREE_SAMPLES),
        key=lambda t: oncotree_sample_counts[t],
        reverse=True,
    )
    top_oncotree_set = set(top_oncotree)

    oncotree_candidates: dict[str, list[tuple[float, int, int, OutputRow]]] = defaultdict(list)
    for row in rows:
        for t, vc, sc in zip(row.oncotree_types, row.oncotree_variant_counts, row.oncotree_sample_counts):
            if t in top_oncotree_set and sc > 0:
                oncotree_candidates[t].append((_wilson_lower(vc, sc), vc, sc, row))

    top_variants_by_oncotree: dict[str, list[TopVariantEntry]] = {
        t: [
            _row_to_entry(row, vc, sc)
            for _, vc, sc, row in heapq.nlargest(_TOP_N_ONCOTREE, oncotree_candidates[t], key=lambda x: x[0])
        ]
        for t in top_oncotree
    }
    top_variants_by_oncotree_count: dict[str, list[TopVariantEntry]] = {
        t: [
            _row_to_entry(row, vc, sc)
            for _, vc, sc, row in heapq.nlargest(_TOP_N_ONCOTREE, oncotree_candidates[t], key=lambda x: x[1])
        ]
        for t in top_oncotree
    }

    return AtlasStats(
        per_study=per_study,
        oncotree_sample_counts=dict(sorted(oncotree_sample_counts.items())),
        oncotree_covered_variant_counts=dict(sorted(oncotree_covered_variant_counts.items())),
        variant_types=global_vtype,
        covered_variants_per_sample=dist,
        top_variants=top_variants,
        top_variants_count=top_variants_count,
        top_variants_by_oncotree=top_variants_by_oncotree,
        top_variants_by_oncotree_count=top_variants_by_oncotree_count,
        total_unique_variants=len(rows),
        covered_unique_variants=len(rows),
        samples_below_min_tmb_coverage=dict(samples_below_min_tmb_coverage),
    )
