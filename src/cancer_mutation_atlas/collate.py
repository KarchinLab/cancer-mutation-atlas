"""Core collation algorithm for the Cancer Mutation Atlas."""

from __future__ import annotations

import dataclasses
import heapq
import logging
import statistics
from collections import defaultdict
from collections.abc import Iterable
from operator import attrgetter
from pathlib import Path

from cancer_mutation_atlas.io import read_coverage, read_manifest, read_mutations, read_samples
from cancer_mutation_atlas.model import (
    AtlasStats,
    CollateDropoutStats,
    CoverageIndex,
    Interval,
    Mutation,
    OutputRow,
    PanelStats,
    PatientCollapseStats,
    PatientCoverageRecord,
    PatientRow,
    PatientUnit,
    PatientVariantDistribution,
    Sample,
    StudyStats,
    TmbDistribution,
    TopVariantEntry,
    UncoveredVariant,
    Variant,
    VariantTypeStats,
)

_TOP_N_GLOBAL = 50
_TOP_N_ONCOTREE = 20
_MIN_ONCOTREE_PATIENTS = 50  # minimum patients to include a cancer type in per-type top-variants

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


def _patient_variant_distribution(
    all_counts: list[int],
) -> PatientVariantDistribution:
    """Compute summary statistics over per-patient covered-variant counts."""
    s = sorted(all_counts)
    n = len(s)
    zeros = sum(1 for x in s if x == 0)
    if n == 0:
        return PatientVariantDistribution(
            patients_with_zero=0, min=0, p25=0.0, median=0.0, mean=0.0, p75=0.0, p95=0.0, max=0
        )

    def _pct(p: float) -> float:
        idx = max(0, min(n - 1, int(n * p)))
        return float(s[idx])

    return PatientVariantDistribution(
        patients_with_zero=zeros,
        min=s[0],
        p25=_pct(0.25),
        median=float(statistics.median(s)),
        mean=statistics.mean(s),
        p75=_pct(0.75),
        p95=_pct(0.95),
        max=s[-1],
    )

def _tmb_distribution(values: list[float]) -> TmbDistribution | None:
    """Compute muts/Mb distribution summary from per-patient TMB values."""
    if not values:
        return None
    s = sorted(values)
    n = len(s)

    def _pct(p: float) -> float:
        return s[max(0, min(n - 1, int(n * p)))]

    return TmbDistribution(
        n_patients=n,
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

    Kept samples carry the *stripped* code.  Validating a stripped code but
    keeping the padded one would make ``" LUAD"`` a cancer type of its own and,
    worse, split one patient's samples across two units -- inflating the
    denominator by a patient who only ever had one diagnosis.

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
            kept.append(s if code == s.oncotree else dataclasses.replace(s, oncotree=code))
    return kept, dict(excluded_by_study)


def _depth_rank(m: Mutation) -> tuple[int, int, int]:
    """Sort key picking the best-supported observation of one variant."""
    return (
        1 if m.alt_depth is not None else 0,
        m.alt_depth if m.alt_depth is not None else -1,
        m.total_depth if m.total_depth is not None else -1,
    )


@dataclasses.dataclass
class CollapseResult:
    """What :func:`collapse_to_patients` produced for one study."""

    units: list[PatientUnit]
    mutations: list[Mutation]
    #: Sample IDs removed by ``exclude_multi_oncotree``; their mutation records
    #: must be treated as known-but-dropped rather than as unknown samples.
    excluded_sample_ids: set[str]
    stats: PatientCollapseStats


def collapse_to_patients(
    samples: list[Sample],
    mutations: list[Mutation],
    study: str = "",
    *,
    exclude_multi_oncotree: bool = False,
) -> CollapseResult:
    """Collapse one study's samples onto patient units, one variant per patient.

    This is the step that makes prevalence a per-patient quantity regardless of
    how a study delivers its data.  Studies differ in how many samples they hold
    per patient -- GENIE re-biopsies, GDC multi-aliquot cases -- and counting
    samples would let a repeatedly sampled patient contribute several times to
    both numerator and denominator.  Instead, a patient's samples are unioned:
    every variant any of them carries is attributed to the patient once, and the
    patient enters each denominator once.

    The unit is patient by OncoTree code, not patient alone: a patient with two
    distinct diagnoses belongs in both cancer types' denominators, and merging
    them would file one tumour's variants under the other's type.  Those
    patients are counted in the returned stats -- set ``exclude_multi_oncotree``
    to drop them from the atlas entirely instead.

    Args:
        samples: The study's samples, already filtered to valid OncoTree codes.
        mutations: The study's mutation records.  Records whose sample is not in
            ``samples`` pass through untouched, so the caller's unknown-sample
            and OncoTree-exclusion accounting still sees them.
        study: Study name, for the returned stats.
        exclude_multi_oncotree: Drop patients carrying more than one OncoTree
            code rather than emitting one unit per code.

    Returns:
        A :class:`CollapseResult`.  Its mutations reference patient-unit ids
        (see :func:`cancer_mutation_atlas.model.make_unit_id`), deduplicated so
        each unit carries a variant at most once.
    """
    by_patient: dict[str, list[Sample]] = defaultdict(list)
    for s in samples:
        by_patient[s.patient_id].append(s)

    units: list[PatientUnit] = []
    sample_to_unit: dict[str, str] = {}
    excluded_ids: set[str] = set()
    multi_sample_patients = 0
    multi_oncotree_patients = 0
    units_from_multi_oncotree = 0
    multi_panel_units = 0
    excluded_patients = 0

    for patient in sorted(by_patient):
        patient_samples = by_patient[patient]
        codes = sorted({s.oncotree for s in patient_samples})
        if len(patient_samples) > 1:
            multi_sample_patients += 1
        if len(codes) > 1:
            multi_oncotree_patients += 1
            if exclude_multi_oncotree:
                excluded_patients += 1
                excluded_ids.update(s.sample_id for s in patient_samples)
                continue
        for code in codes:
            members = [s for s in patient_samples if s.oncotree == code]
            panels = frozenset(s.panel for s in members)
            if len(panels) > 1:
                multi_panel_units += 1
            unit = PatientUnit(
                patient=patient,
                oncotree=code,
                study=members[0].study,
                panels=panels,
                sample_ids=tuple(s.sample_id for s in members),
            )
            units.append(unit)
            if len(codes) > 1:
                units_from_multi_oncotree += 1
            for s in members:
                sample_to_unit[s.sample_id] = unit.unit_id

    # One variant per patient unit: several samples reporting the same variant
    # collapse to the single best-supported observation, so depth/VAF in the
    # per-patient parquet stay real numbers from one call rather than a blend.
    best: dict[tuple[str, Variant], Mutation] = {}
    passthrough: list[Mutation] = []
    collapsed_records = 0
    for m in mutations:
        unit_id = sample_to_unit.get(m.sample)
        if unit_id is None:
            passthrough.append(m)
            continue
        key = (unit_id, m.variant_key())
        previous = best.get(key)
        if previous is None:
            best[key] = m
        else:
            collapsed_records += 1
            if _depth_rank(m) > _depth_rank(previous):
                best[key] = m

    collapsed = [
        dataclasses.replace(m, sample=unit_id) for (unit_id, _variant), m in best.items()
    ]
    collapsed.extend(passthrough)

    stats = PatientCollapseStats(
        study=study,
        input_samples=len(samples),
        patients=len(by_patient),
        patient_units=len(units),
        multi_sample_patients=multi_sample_patients,
        multi_oncotree_patients=multi_oncotree_patients,
        units_from_multi_oncotree_patients=units_from_multi_oncotree,
        multi_panel_units=multi_panel_units,
        collapsed_mutation_records=collapsed_records,
        excluded_multi_oncotree_patients=excluded_patients,
        excluded_multi_oncotree_samples=len(excluded_ids),
    )
    return CollapseResult(
        units=units, mutations=collapsed, excluded_sample_ids=excluded_ids, stats=stats
    )


def load_studies(
    manifest_path: Path,
    valid_codes: set[str] | None = None,
    *,
    exclude_multi_oncotree_patients: bool = False,
) -> tuple[
    CoverageIndex,
    list[Mutation],
    dict[str, int],
    set[str],
    dict[str, PatientCollapseStats],
]:
    """Load all studies from a manifest file and collapse each onto patients.

    Samples whose OncoTree code does not validate against ``valid_codes``
    (blank, or not in the taxonomy) are excluded before the collapse so they do
    not inflate prevalence denominators.  What survives is then collapsed onto
    patient units (:func:`collapse_to_patients`), which is what the returned
    index holds -- mutations reference unit ids, not sample ids.

    Returns:
        A tuple of (CoverageIndex, all_mutations, excluded_oncotree,
        excluded_sample_ids, collapse_stats) where excluded_oncotree maps study
        name to the count of excluded samples and excluded_sample_ids is the set
        of their sample IDs.  The IDs let ``collate`` distinguish a mutation
        belonging to an excluded sample (known, but dropped) from one belonging
        to a truly unknown sample (absent from every samples table).
    """
    manifest = read_manifest(manifest_path)
    itc = CoverageIndex()
    all_mutations: list[Mutation] = []
    excluded_oncotree: dict[str, int] = defaultdict(int)
    excluded_sample_ids: set[str] = set()
    collapse_stats: dict[str, PatientCollapseStats] = {}

    for i, study in enumerate(manifest["studies"], 1):
        logger.info("Loading study %d/%d: %s", i, len(manifest["studies"]), study["mutations"])
        coverage_panel_col: int | None = study.get("coverage_panel_col")
        sample_panel_col: str | None = study.get("sample_panel_col")
        panelled = coverage_panel_col is not None and sample_panel_col is not None

        raw_samples = read_samples(
            study["samples"], panel_col=sample_panel_col if panelled else None
        )
        kept_samples, excluded = partition_by_oncotree(raw_samples, valid_codes)
        kept_ids = {s.sample_id for s in kept_samples}
        excluded_ids = {s.sample_id for s in raw_samples if s.sample_id not in kept_ids}
        intervals = read_coverage(
            study["coverage"], panel_col=coverage_panel_col if panelled else None
        )
        mutations = read_mutations(study["mutations"])

        study_name = str(study.get("name") or (kept_samples[0].study if kept_samples else ""))

        # The manifest name and the samples.tsv 'study' column both name this
        # study, and _add_study relies on them agreeing: it registers the coverage
        # designs under study_name while add_patients looks them up by the unit's
        # own study.  A disagreement is not always a crash -- when the column names
        # some *other* manifest entry, those patients silently attach to that
        # study's coverage, losing their own variants and inflating its
        # denominator.  Refuse the input instead.
        mismatched = sorted({s.study for s in kept_samples} - {study_name})
        if mismatched:
            raise ValueError(
                f"{study['samples']}: manifest names this study {study_name!r}, but its "
                f"samples file has study {', '.join(repr(m) for m in mismatched)} in the "
                "'study' column; the two must agree"
            )

        result = collapse_to_patients(
            kept_samples,
            mutations,
            study_name,
            exclude_multi_oncotree=exclude_multi_oncotree_patients,
        )
        logger.info(
            "%s: %d samples -> %d patient units (%d patients, %d mutation records collapsed)",
            study_name,
            result.stats.input_samples,
            result.stats.patient_units,
            result.stats.patients,
            result.stats.collapsed_mutation_records,
        )
        collapse_stats[study_name] = result.stats
        all_mutations.extend(result.mutations)

        _add_study(itc, study_name, result.units, intervals, panelled=panelled)

        for excluded_study, n in excluded.items():
            excluded_oncotree[excluded_study] += n
        excluded_sample_ids |= excluded_ids | result.excluded_sample_ids

    logger.info(
        "Loaded %d patient units and %d mutation records (%d samples excluded -- invalid oncotree)",
        len(itc.patient_metadata),
        len(all_mutations),
        sum(excluded_oncotree.values()),
    )
    return (
        itc,
        all_mutations,
        dict(excluded_oncotree),
        excluded_sample_ids,
        collapse_stats,
    )


def _add_study(
    itc: CoverageIndex,
    study: str,
    units: list[PatientUnit],
    intervals: list[Interval],
    *,
    panelled: bool,
) -> None:
    """Register one study's coverage designs and its patient units.

    A panelled study contributes one design per panel; a unit whose samples span
    several panels is registered against all of them and counted once across
    their union.
    """
    if not panelled:
        itc.add_coverage(study, intervals, panel=None)
        itc.add_patients(units)
        return

    interval_groups: dict[str, list[Interval]] = defaultdict(list)
    for iv in intervals:
        assert iv.panel is not None
        interval_groups[iv.panel].append(Interval(iv.contig, iv.start, iv.end))

    used_panels = {panel for unit in units for panel in unit.panels}

    unused_panels = set(interval_groups) - used_panels
    if unused_panels:
        logger.warning(
            "Coverage panels defined but not used by any sample: %s",
            ", ".join(sorted(unused_panels)),
        )

    unknown_panels = used_panels - set(interval_groups)
    if unknown_panels:
        bad_patients = sorted(
            unit.patient for unit in units if not unit.panels.isdisjoint(unknown_panels)
        )
        raise ValueError(
            f"Patients assigned to panels with no coverage regions defined: "
            f"{', '.join(bad_patients)} "
            f"(unknown panels: {', '.join(sorted(str(p) for p in unknown_panels))})"
        )

    for panel in sorted(str(p) for p in used_panels):
        itc.add_coverage(study, interval_groups[panel], panel=panel)
    itc.add_patients(units)


def _carrier_labels(itc: CoverageIndex, carriers: Iterable[str]) -> tuple[str, ...]:
    """Name a variant's carriers for uncovered.tsv: patient id, or the raw id.

    Carriers are collation unit ids, which encode patient and OncoTree code;
    the file is for human inspection, so known units report their patient and
    ids from samples no study registered are passed through unchanged.
    """
    return tuple(
        itc.patient_metadata[c].patient if c in itc.patient_metadata else c
        for c in carriers
    )


def collate(
    itc: CoverageIndex,
    mutations: list[Mutation],
    excluded_oncotree: dict[str, int] | None = None,
    excluded_sample_ids: set[str] | None = None,
    collapse_stats: dict[str, PatientCollapseStats] | None = None,
) -> tuple[list[OutputRow], list[UncoveredVariant], CollateDropoutStats, list[PatientRow], list[PatientCoverageRecord]]:
    """Aggregate mutations into output rows.

    Mutations must already reference patient units rather than samples (see
    :func:`collapse_to_patients`), so every count produced here is per patient.

    Args:
        excluded_oncotree: Per-study count of samples dropped before indexing
            because their OncoTree code was blank or not in the taxonomy.
            Reported in ``dropout_stats.samples_missing_oncotree``.
        excluded_sample_ids: Sample IDs dropped before the collapse (invalid
            OncoTree code, or multi-diagnosis patients when those are excluded).
            Their mutations are ignored rather than counted as
            ``unknown_mutation_records`` — the sample is known, just excluded.
        collapse_stats: Per-study sample -> patient-unit collapse accounting,
            passed through to ``dropout_stats.patient_collapse``.

    Returns:
        (rows, uncovered, dropout_stats, patient_rows, patient_coverage)
        where rows are sorted by genomic coordinate and patient_coverage
        provides per-patient coverage metadata for post-filter stats computation.
    """
    excluded_ids = excluded_sample_ids or set()

    # --- Pre-pass: per-study counts from raw mutations -----------------------
    study_mutation_records: dict[str, int] = defaultdict(int)
    study_all_variants: dict[str, set[Variant]] = defaultdict(set)
    study_patients_with_mutation: dict[str, set[str]] = defaultdict(set)
    unknown_sample_ids: set[str] = set()
    unknown_mutation_records = 0

    for m in mutations:
        if m.sample in itc.patient_metadata:
            info = itc.get_metadata(m.sample)
            study_mutation_records[info.study] += 1
            study_all_variants[info.study].add(m.variant_key())
            study_patients_with_mutation[info.study].add(m.sample)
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
    patient_rows: list[PatientRow] = []
    uncovered: list[UncoveredVariant] = []

    total = len(variant_carriers)
    log_interval = 500_000

    _sort_key = attrgetter("contig", "start", "ref", "alt")

    _last_bed_key: tuple[str, int] | None = None
    _last_agg: tuple | None = None

    # Stats accumulators
    study_covered_variants: dict[str, set[Variant]] = defaultdict(set)
    patient_covered_count: dict[str, int] = defaultdict(int)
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
            uncovered.append(
                UncoveredVariant(contig, start, ref, alt, _carrier_labels(itc, carriers))
            )
            continue

        oncotree_variant: dict[str, int] = defaultdict(int)
        study_variant: dict[str, int] = defaultdict(int)
        for unit_id, (alt_depth, total_depth) in carriers.items():
            if itc.is_covered_from_groups(unit_id, active_groups):
                meta = itc.get_metadata(unit_id)
                oncotree_variant[meta.oncotree] += 1
                study_variant[meta.study] += 1
                study_covered_variants[meta.study].add(key)
                patient_covered_count[unit_id] += 1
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
                patient_rows.append(PatientRow(
                    contig=contig,
                    start=start,
                    ref=ref,
                    alt=alt,
                    patient=meta.patient,
                    oncotree=meta.oncotree,
                    study=meta.study,
                    alt_depth=alt_depth,
                    total_depth=total_depth,
                    vaf=vaf,
                ))

        if not study_variant:
            uncovered.append(
                UncoveredVariant(contig, start, ref, alt, _carrier_labels(itc, carriers))
            )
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
            oncotree_patient_counts=[oncotree_total[t] for t in oncotree_labels],
            studies=study_labels,
            study_variant_counts=[study_variant[s] for s in study_labels],
            study_patient_counts=[study_total[s] for s in study_labels],
        ))

    # --- Build CollateDropoutStats and PatientCoverageRecord list -------------
    # Samples with invalid OncoTree codes were already excluded before indexing
    # (see load_studies / partition_by_oncotree); the per-study counts arrive via
    # excluded_oncotree.  Every sample remaining in the index has a valid code.
    oncotree_patient_counts: dict[str, int] = defaultdict(int)
    for info in itc.patient_metadata.values():
        oncotree_patient_counts[info.oncotree] += 1
    missing_oncotree: dict[str, int] = dict(excluded_oncotree or {})

    study_patient_totals: dict[str, int] = defaultdict(int)
    for info in itc.patient_metadata.values():
        study_patient_totals[info.study] += 1

    coverage_bp = itc.coverage_bp_by_study()
    patient_bp = itc.coverage_bp_per_patient()

    # Track which patients fall below the minimum TMB coverage threshold.
    # This is a function of panel size only, independent of variant counts.
    study_below_tmb: dict[str, int] = defaultdict(int)
    panel_below_tmb: dict[tuple[str, str], int] = defaultdict(int)
    for unit_id, info in itc.patient_metadata.items():
        bp = patient_bp.get(unit_id, 0)
        panel_label = itc.patient_panel_label(unit_id)
        if bp < _MIN_TMB_COVERAGE_BP:
            study_below_tmb[info.study] += 1
            if panel_label is not None:
                panel_below_tmb[(info.study, panel_label)] += 1

    # Panel metadata (n_patients, coverage_bp, below-TMB count; no TMB distributions yet)
    study_panels: dict[str, dict[str, PanelStats]] = defaultdict(dict)
    for study, label, n_patients, cov_bp in itc.panel_group_info():
        study_panels[study][label] = PanelStats(
            n_patients=n_patients,
            coverage_bp=cov_bp,
            tmb_per_mb=None,   # computed post-filter in compute_atlas_stats
            patients_below_min_tmb_coverage=panel_below_tmb.get((study, label), 0),
        )

    all_study_names = set(study_patient_totals) | set(study_mutation_records)
    per_study: dict[str, StudyStats] = {}
    for study_name in sorted(all_study_names):
        covered_v = study_covered_variants.get(study_name, set())
        patients_with_covered = {
            unit_id for unit_id, info in itc.patient_metadata.items()
            if info.study == study_name and unit_id in patient_covered_count
        }
        per_study[study_name] = StudyStats(
            total_patients=study_patient_totals.get(study_name, 0),
            patients_with_any_mutation=len(study_patients_with_mutation.get(study_name, set())),
            patients_with_covered_mutation=len(patients_with_covered),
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
        patients_below_min_tmb_coverage=dict(study_below_tmb),
        total_unique_variants=len(variant_carriers),
        covered_unique_variants=len(rows),
        uncovered_unique_variants=len(uncovered),
        uncovered_carrier_mismatch=uncovered_carrier_mismatch,
        oncotree_patient_counts=dict(sorted(oncotree_patient_counts.items())),
        patient_collapse=dict(sorted((collapse_stats or {}).items())),
    )

    panel_bp = {(study, label): bp for study, label, _n, bp in itc.panel_group_info()}
    patient_coverage = []
    for unit_id, info in itc.patient_metadata.items():
        label = itc.patient_panel_label(unit_id)
        patient_coverage.append(
            PatientCoverageRecord(
                patient=info.patient,
                oncotree=info.oncotree,
                study=info.study,
                panel=label,
                coverage_bp=patient_bp.get(unit_id, 0),
                panel_coverage_bp=panel_bp.get((info.study, label)) if label else None,
                sample_ids=list(info.sample_ids),
            )
        )

    return rows, uncovered, dropout_stats, patient_rows, patient_coverage


# ---------------------------------------------------------------------------
# Post-filter atlas statistics
# ---------------------------------------------------------------------------

def _row_to_entry(
    row: OutputRow,
    carrier_count: int,
    covered_samples: int,
    variant_annotations: dict[tuple[str, int, str, str], tuple[str | None, str | None]] | None = None,
) -> TopVariantEntry:
    gene, hgvs = (variant_annotations or {}).get(
        (row.contig, row.start, row.ref, row.alt), (None, None)
    )
    return TopVariantEntry(
        contig=row.contig,
        start=row.start,
        ref=row.ref,
        alt=row.alt,
        carrier_count=carrier_count,
        covered_patients=covered_samples,
        fraction=carrier_count / covered_samples,
        gene=gene,
        hgvs=hgvs,
    )


def compute_atlas_stats(
    rows: list[OutputRow],
    patient_coverage: list[PatientCoverageRecord],
    patient_variant_counts: dict[tuple[str, str], int],
    oncotree_patient_counts: dict[str, int],
    patients_below_min_tmb_coverage: dict[str, int],
    variant_annotations: dict[
        tuple[str, int, str, str], tuple[str | None, str | None]
    ] | None = None,
) -> AtlasStats:
    """Compute post-filter atlas quality statistics.

    Args:
        rows: Germline-filtered OutputRows from the final atlas.
        patient_coverage: Per-patient-unit coverage records produced during collation.
        patient_variant_counts: Dict mapping (patient, oncotree) -> number of covered
            variants in the filtered atlas.  Typically built from
            atlas.per_patient.parquet.
        oncotree_patient_counts: Dict mapping oncotree code -> registered patient count.
            Passed through from CollateDropoutStats (doesn't change with filtering).
        patients_below_min_tmb_coverage: Per-study count of patients excluded from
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

    # Build panel -> (n_patients, coverage_bp, below_tmb_count) from patient_coverage.
    # A unit's own coverage_bp is the union of its panels, so the panel footprint
    # comes from panel_coverage_bp rather than from whichever unit was seen last.
    panel_n_patients: dict[tuple[str, str], int] = defaultdict(int)
    panel_coverage_bp: dict[tuple[str, str], int] = {}
    panel_below_count: dict[tuple[str, str], int] = defaultdict(int)

    for rec in patient_coverage:
        bp = rec.coverage_bp
        if rec.panel is not None:
            key = (rec.study, rec.panel)
            panel_n_patients[key] += 1
            panel_coverage_bp[key] = (
                rec.panel_coverage_bp if rec.panel_coverage_bp is not None else bp
            )
            if bp < _MIN_TMB_COVERAGE_BP:
                panel_below_count[key] += 1
        if bp >= _MIN_TMB_COVERAGE_BP:
            tmb = patient_variant_counts.get((rec.patient, rec.oncotree), 0) / (bp / 1_000_000)
            study_tmb_values[rec.study].append(tmb)
            if rec.panel is not None:
                panel_tmb_values[(rec.study, rec.panel)].append(tmb)

    # Build PanelStats with post-filter TMB
    study_panels: dict[str, dict[str, PanelStats]] = defaultdict(dict)
    for (study, panel), n in panel_n_patients.items():
        study_panels[study][panel] = PanelStats(
            n_patients=n,
            coverage_bp=panel_coverage_bp.get((study, panel), 0),
            tmb_per_mb=_tmb_distribution(panel_tmb_values.get((study, panel), [])),
            patients_below_min_tmb_coverage=panel_below_count.get((study, panel), 0),
        )

    # Collect all study names seen in either rows or patient_coverage
    all_study_names = set(study_covered_variants) | {rec.study for rec in patient_coverage}
    per_study: dict[str, StudyStats] = {}
    for study_name in sorted(all_study_names):
        covered_v = study_covered_variants.get(study_name, set())
        per_study[study_name] = StudyStats(
            total_patients=0,         # not used from AtlasStats (comes from dropout)
            patients_with_any_mutation=0,
            patients_with_covered_mutation=0,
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

    # --- Per-patient variant distribution (post-filter) ----------------------
    all_counts = [
        patient_variant_counts.get((rec.patient, rec.oncotree), 0)
        for rec in patient_coverage
    ]
    dist = _patient_variant_distribution(all_counts)

    # --- Top variants: global and per top-N oncotree types -------------------
    top_variants = [
        _row_to_entry(
            r, sum(r.study_variant_counts), sum(r.study_patient_counts), variant_annotations
        )
        for r in heapq.nlargest(
            _TOP_N_GLOBAL,
            rows,
            key=lambda r: _wilson_lower(sum(r.study_variant_counts), sum(r.study_patient_counts)),
        )
    ]
    top_variants_count = [
        _row_to_entry(
            r, sum(r.study_variant_counts), sum(r.study_patient_counts), variant_annotations
        )
        for r in heapq.nlargest(
            _TOP_N_GLOBAL,
            rows,
            key=lambda r: sum(r.study_variant_counts),
        )
    ]

    top_oncotree = sorted(
        (t for t in oncotree_patient_counts if oncotree_patient_counts[t] > _MIN_ONCOTREE_PATIENTS),
        key=lambda t: oncotree_patient_counts[t],
        reverse=True,
    )
    top_oncotree_set = set(top_oncotree)

    oncotree_candidates: dict[str, list[tuple[float, int, int, OutputRow]]] = defaultdict(list)
    for row in rows:
        for t, vc, sc in zip(row.oncotree_types, row.oncotree_variant_counts, row.oncotree_patient_counts):
            if t in top_oncotree_set and sc > 0:
                oncotree_candidates[t].append((_wilson_lower(vc, sc), vc, sc, row))

    top_variants_by_oncotree: dict[str, list[TopVariantEntry]] = {
        t: [
            _row_to_entry(row, vc, sc, variant_annotations)
            for _, vc, sc, row in heapq.nlargest(_TOP_N_ONCOTREE, oncotree_candidates[t], key=lambda x: x[0])
        ]
        for t in top_oncotree
    }
    top_variants_by_oncotree_count: dict[str, list[TopVariantEntry]] = {
        t: [
            _row_to_entry(row, vc, sc, variant_annotations)
            for _, vc, sc, row in heapq.nlargest(_TOP_N_ONCOTREE, oncotree_candidates[t], key=lambda x: x[1])
        ]
        for t in top_oncotree
    }

    return AtlasStats(
        per_study=per_study,
        oncotree_patient_counts=dict(sorted(oncotree_patient_counts.items())),
        oncotree_covered_variant_counts=dict(sorted(oncotree_covered_variant_counts.items())),
        variant_types=global_vtype,
        covered_variants_per_patient=dist,
        top_variants=top_variants,
        top_variants_count=top_variants_count,
        top_variants_by_oncotree=top_variants_by_oncotree,
        top_variants_by_oncotree_count=top_variants_by_oncotree_count,
        total_unique_variants=len(rows),
        covered_unique_variants=len(rows),
        patients_below_min_tmb_coverage=dict(patients_below_min_tmb_coverage),
    )
