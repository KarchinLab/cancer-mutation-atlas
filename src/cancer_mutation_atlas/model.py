"""Core data structures for the Cancer Mutation Atlas."""

from __future__ import annotations

import bisect
from collections import defaultdict
from dataclasses import dataclass, field

from cancer_mutation_atlas.intervals import merge_intervals


@dataclass(frozen=True)
class Variant:
    """A genomic variant (no sample association)."""

    contig: str
    start: int  # 1-based VCF position
    ref: str
    alt: str


@dataclass(frozen=True)
class Mutation:
    """A variant observed in a specific sample."""

    contig: str
    start: int  # 1-based VCF position
    ref: str
    alt: str
    sample: str
    alt_depth: int | None = None
    total_depth: int | None = None

    def variant_key(self) -> Variant:
        """Return the variant identity (without sample)."""
        return Variant(self.contig, self.start, self.ref, self.alt)


@dataclass(frozen=True)
class Interval:
    """A BED-style genomic interval with optional panel."""

    contig: str
    start: int  # 0-based
    end: int  # exclusive
    panel: str | None = None


@dataclass(frozen=True)
class Sample:
    """A sequenced sample, its metadata, and the patient it came from.

    ``patient`` is the study's patient/case identifier.  Leaving it None means
    "this sample is its own patient" -- correct for a study whose sample unit is
    already the case, and the convention used by small in-memory fixtures.  The
    on-disk ``samples.tsv`` format requires the column explicitly (see
    :func:`cancer_mutation_atlas.io.read_samples`): a study that silently
    omitted it would have every sample counted as a separate patient, which is
    the exact miscount the patient collapse exists to prevent.
    """

    sample_id: str
    oncotree: str
    study: str
    panel: str | None = None
    patient: str | None = None

    @property
    def patient_id(self) -> str:
        """The patient this sample belongs to (the sample itself when unlinked)."""
        return self.patient if self.patient else self.sample_id


#: Separator between patient and OncoTree code in a :class:`PatientUnit` id.
#: Internal to collation -- every output writes ``patient`` and ``oncotree`` as
#: separate columns rather than emitting the joined form.
UNIT_ID_SEP = "|"


def make_unit_id(patient: str, oncotree: str) -> str:
    """Build the internal collation id for one patient x OncoTree unit."""
    if UNIT_ID_SEP in patient:
        raise ValueError(
            f"patient identifier {patient!r} contains {UNIT_ID_SEP!r}, which "
            "collation reserves as the patient/OncoTree separator"
        )
    return f"{patient}{UNIT_ID_SEP}{oncotree}"


@dataclass(frozen=True)
class PatientUnit:
    """The atlas's unit of counting: one patient's tumours of one OncoTree type.

    Prevalence is a per-patient quantity, so several samples from the same
    patient must contribute one numerator and one denominator, not one each.
    The unit is patient by OncoTree code rather than patient alone because a
    patient with two genuinely different diagnoses belongs in both cancer
    types' denominators; collapsing those into one unit would file one tumour's
    variants under the other's cancer type.  How often that happens is reported
    per study in :class:`PatientCollapseStats`.

    ``panels`` is the set of coverage designs the unit's samples were assayed
    on.  A unit is covered at a position when *any* of them covers it -- the
    union -- so a variant seen on one of a patient's panels is not discarded
    because another of their samples used a narrower design.
    """

    patient: str
    oncotree: str
    study: str
    panels: frozenset[str | None]
    sample_ids: tuple[str, ...]

    @property
    def unit_id(self) -> str:
        return make_unit_id(self.patient, self.oncotree)


@dataclass(frozen=True)
class PatientInfo:
    """Metadata for a single patient unit.

    ``sample_ids`` are the study's own sample identifiers that were merged into
    this unit -- the audit trail from a count back to the rows it came from, and
    the only place the pre-collapse identity survives collation.  It is written
    out per unit in ``patient_coverage.json``.
    """

    patient: str
    oncotree: str
    study: str
    sample_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class UncoveredVariant:
    """A variant whose carriers all fall outside any study's coverage regions."""

    contig: str
    start: int  # 1-based VCF position
    ref: str
    alt: str
    carriers: tuple[str, ...]


@dataclass
class OutputRow:
    """One row of the final CMA output file.

    Both counts are per patient unit: the numerator is patients carrying the
    variant, the denominator patients whose coverage includes the position.
    """

    contig: str
    start: int  # 1-based VCF position
    ref: str
    alt: str
    oncotree_types: list[str]
    oncotree_variant_counts: list[int]
    oncotree_patient_counts: list[int]
    studies: list[str]
    study_variant_counts: list[int]
    study_patient_counts: list[int]


@dataclass
class PatientRow:
    """One row of the per-patient parquet output.

    One row per variant x patient unit: ``(patient, oncotree)`` is the unit
    key, so a patient with two OncoTree codes can appear twice for the same
    variant -- once per cancer type -- while several samples of one patient
    carrying it produce a single row.  Depth and VAF come from the sample
    observation the collapse kept (deepest supporting call).
    """

    contig: str
    start: int  # 1-based VCF position
    ref: str
    alt: str
    patient: str
    oncotree: str
    study: str
    alt_depth: int | None
    total_depth: int | None
    vaf: float | None


@dataclass
class VariantTypeStats:
    """Counts of variant classes, plus Ti/Tv ratio for SNPs."""

    snp: int = 0
    insertion: int = 0
    deletion: int = 0
    mnp: int = 0
    other: int = 0
    titv_ratio: float | None = None


@dataclass
class PatientVariantDistribution:
    """Summary statistics for covered-variant counts per patient unit."""

    patients_with_zero: int
    min: int
    p25: float
    median: float
    mean: float
    p75: float
    p95: float
    max: int


@dataclass
class TmbDistribution:
    """Distribution of mutations-per-megabase across patients within a study."""

    n_patients: int
    min: float
    p25: float
    median: float
    mean: float
    p75: float
    p95: float
    max: float


@dataclass
class PanelLiftoverStats:
    """Before/after coverage for one panel after a coordinate liftover."""

    bp_before: int
    bp_after: int
    bp_lost: int
    pct_lost: float


@dataclass
class LiftoverStats:
    """Liftover statistics for one study, keyed by panel name."""

    study: str
    panels: dict[str, PanelLiftoverStats]
    total_bp_before: int
    total_bp_after: int
    total_bp_lost: int
    total_pct_lost: float


@dataclass
class RefValidationStats:
    """Ref-allele validation counts after liftover."""

    study: str
    kept: int      # ref already matched hg38
    rc_fixed: int  # revcomp(ref) matched; both ref and alt were flipped
    dropped: int   # neither matched; variant excluded
    left_normalized: int = 0  # indels whose pos/ref/alt shifted during left-normalization
    indels_anchored: int = 0  # MAF '-'-encoded indels rewritten to anchored VCF ref/alt


@dataclass
class PanelStats:
    """Coverage and TMB statistics for one panel within a panelled study.

    ``n_patients`` counts patient units *attributed* to this panel: a unit
    assayed on several panels is attributed to its largest one, so the per-panel
    counts still sum to the study total.  Its own TMB denominator remains the
    union of its panels (``PatientCoverageRecord.coverage_bp``), which is why
    that can exceed ``coverage_bp`` here -- the panel's own footprint.
    """

    n_patients: int
    coverage_bp: int
    tmb_per_mb: TmbDistribution | None = field(default=None)
    patients_below_min_tmb_coverage: int = field(default=0)


@dataclass
class StudyStats:
    """Per-study QC statistics, counted in patient units (post-collapse)."""

    total_patients: int
    patients_with_any_mutation: int
    patients_with_covered_mutation: int
    total_mutation_records: int
    unique_variants: int
    covered_unique_variants: int
    coverage_bp: int
    variant_types: VariantTypeStats = field(default_factory=VariantTypeStats)
    tmb_per_mb: TmbDistribution | None = field(default=None)
    panels: dict[str, PanelStats] = field(default_factory=dict)
    mutations_with_bad_read_data: int = field(default=0)


@dataclass
class TopVariantEntry:
    """One entry in a top-variant frequency table."""

    contig: str
    start: int
    ref: str
    alt: str
    carrier_count: int
    covered_patients: int
    fraction: float
    gene: str | None = None
    hgvs: str | None = None


@dataclass
class PatientCoverageRecord:
    """Per-patient-unit coverage metadata emitted by collation for post-filter stats."""

    patient: str
    oncotree: str
    study: str
    panel: str | None   # None for non-panelled studies; largest panel if several
    #: Base pairs assayed for this unit -- the union of its samples' panels.
    coverage_bp: int
    #: Footprint of ``panel`` itself, for per-panel reporting.  None when the
    #: record predates this field or the study is unpanelled.
    panel_coverage_bp: int | None = None
    #: The study's own sample ids that were merged into this unit -- how a count
    #: is traced back to the rows of ``samples.tsv`` behind it.  Empty in records
    #: written before this field existed.
    sample_ids: list[str] = field(default_factory=list)


@dataclass
class PatientCollapseStats:
    """What one study's sample -> patient-unit collapse did.

    The atlas counts patients, but studies deliver samples, and several samples
    of one patient are common (GENIE re-biopsies, GDC multi-aliquot cases).
    These counts make the collapse auditable: how much of a study's apparent
    cohort was really repeat sampling, and how many patients carry more than one
    OncoTree code -- the case where patient x OncoTree units, rather than one
    unit per patient, is doing real work.
    """

    study: str
    #: Samples entering the collapse (i.e. surviving the OncoTree filter).
    input_samples: int
    #: Distinct patients among them.
    patients: int
    #: Units emitted -- patients, plus one extra per additional OncoTree code.
    patient_units: int
    #: Patients contributing more than one sample.
    multi_sample_patients: int
    #: Patients whose samples carry more than one distinct OncoTree code.
    multi_oncotree_patients: int
    #: How many of ``patient_units`` those patients account for -- the size of the
    #: inflation the patient x OncoTree unit causes, since a single-diagnosis
    #: patient yields one unit and these yield one per code.  A patient with two
    #: codes contributes 2 here, so the figure is always >= 2 x
    #: ``multi_oncotree_patients`` -- except under
    #: ``--exclude-multi-oncotree-patients``, where those patients are dropped
    #: rather than split and this is 0 while ``multi_oncotree_patients`` is not.
    units_from_multi_oncotree_patients: int
    #: Units whose samples span more than one coverage panel (union coverage).
    multi_panel_units: int
    #: Mutation records dropped because the same patient unit already carried
    #: that variant from another sample -- the "one variant per patient" step.
    collapsed_mutation_records: int
    #: Patients dropped entirely by --exclude-multi-oncotree-patients, and the
    #: samples they accounted for.  Zero unless that option is used.
    excluded_multi_oncotree_patients: int = 0
    excluded_multi_oncotree_samples: int = 0


@dataclass
class CollateDropoutStats:
    """Attrition/dropout statistics produced at collation time (pre-filter).

    Contains patient counts, coverage metadata, and collation-time dropout
    counts.  Variant quality metrics (TMB, top variants, variant types) are
    intentionally absent — those belong in AtlasStats, computed post-filter.

    Fields named "samples" count pre-collapse sample records; everything else
    counts patient units (see :class:`PatientCollapseStats`).
    """

    per_study: dict[str, StudyStats]   # variant_types / tmb_per_mb fields unused here
    unknown_samples_in_mutations: int
    unknown_mutation_records: int
    # Per-study count of samples excluded before indexing because their OncoTree
    # code was blank or not present in the MSK taxonomy (cannot be counted).
    samples_missing_oncotree: dict[str, int]
    patients_below_min_tmb_coverage: dict[str, int]
    total_unique_variants: int
    covered_unique_variants: int
    uncovered_unique_variants: int
    uncovered_carrier_mismatch: int
    oncotree_patient_counts: dict[str, int]
    #: Per-study sample -> patient-unit collapse accounting.
    patient_collapse: dict[str, PatientCollapseStats] = field(default_factory=dict)


@dataclass
class AtlasStats:
    """Content statistics computed from the final germline-filtered atlas.

    All variant quality metrics (TMB, top variants, variant types) reflect
    the post-germline-filter state of the atlas.
    """

    per_study: dict[str, StudyStats]  # covered_unique_variants, variant_types, tmb_per_mb, panels
    oncotree_patient_counts: dict[str, int]  # duplicated from dropout for self-contained rendering
    oncotree_covered_variant_counts: dict[str, int]
    variant_types: VariantTypeStats
    covered_variants_per_patient: PatientVariantDistribution
    top_variants: list[TopVariantEntry]
    top_variants_count: list[TopVariantEntry]
    top_variants_by_oncotree: dict[str, list[TopVariantEntry]]
    top_variants_by_oncotree_count: dict[str, list[TopVariantEntry]]
    total_unique_variants: int
    covered_unique_variants: int
    patients_below_min_tmb_coverage: dict[str, int]


@dataclass
class GermlineFilterStats:
    """Statistics for a germline-filter run."""

    total_input: int
    removed_pon_gdc: int
    removed_pon_gatk: int
    removed_freq_gnomad4: int
    removed_freq_alfa: int
    removed_freq_regeneron: int
    removed_freq_aou: int
    removed_freq_esp6500: int
    removed_freq_1000g: int
    rescued_hotspot: int
    total_retained: int

    @property
    def total_removed(self) -> int:
        return self.total_input - self.total_retained


@dataclass(frozen=True)
class VcfFilterCounts:
    """Per-variant-filter counts from parsing a single Mutect2 VCF.

    Tracks how many records were dropped at each filter step so callers can
    aggregate across files and report attrition without re-reading VCFs.
    """

    passed: int
    dropped_filter: int      # FILTER field not in {PASS, .}
    dropped_normal_gt: int   # normal genotype not all-ref (0/0)
    dropped_tumor_ref: int   # tumor genotype all-ref or all-missing
    dropped_low_ad: int      # tumor alt_depth < min_tumor_ad
    dropped_malformed: int   # records that raised a parse exception


@dataclass(frozen=True)
class StudyPrepStats:
    """Attrition statistics for a single study's data-preparation stage.

    Covers the period from raw downloaded files through to the mutations.tsv
    and samples.tsv consumed by collation.  Counts are in *mutation records*
    (variant × sample pairs), not unique genomic variants.

    ``dropped_samples`` means *removed from samples.tsv* — a reason listed there
    must account for part of ``input_samples - output_samples``.  A per-file
    problem that leaves the sample in the cohort with degraded or absent
    mutation data belongs in ``sample_warnings`` instead: those samples still
    count toward the prevalence denominator, so listing them as "dropped" both
    overstates attrition and contradicts the In/Out totals.
    """

    study: str
    input_mutation_records: int
    output_mutation_records: int
    dropped_mutation_records: dict[str, int]   # reason -> count
    input_samples: int
    output_samples: int
    dropped_samples: dict[str, int]            # reason -> count (open-ended)
    # Samples KEPT in samples.tsv whose mutation data is absent or degraded
    # (missing/corrupt/empty source file).  Not attrition — a data-quality
    # signal that the denominator includes samples the numerator cannot.
    sample_warnings: dict[str, int] = field(default_factory=dict)


class _ContigIndex:
    """Precomputed breakpoint-compressed coverage aggregate for one contig.

    Built via a sweep line over all interval start/end events.  Between
    consecutive breakpoints the set of covering groups is constant, so the
    aggregate (oncotree_counts, study_counts) and active group set are computed
    once at build time.  Point queries run in O(log B) via bisect, with no
    per-query iteration over intervals or dict accumulation.

    avoids the O(N) degradation that occurs when many intervals share identical
    (begin, end) coordinates — common in GENIE panel data.

    The aggregate counts **patient units**, and a unit may sit on several
    coverage groups -- a patient whose samples used different panels is covered
    wherever any of them is, the union.  Such a unit must still be counted once,
    so the sweep never sums per-group tallies.  It instead tracks, per *patient
    class* (the set of groups a unit sits on), how many of that class's groups
    are currently active, and applies the class's counts only on its 0 -> 1 and
    1 -> 0 transitions.  A per-group depth counter gives the same protection
    inside a single group, so overlapping intervals in one BED count once too.
    """

    __slots__ = ("_agg", "_bp", "_groups")

    def __init__(
        self,
        breakpoints: list[int],
        aggs: list[tuple[dict[str, int], dict[str, int]]],
        groups: list[frozenset[int]],
    ) -> None:
        self._bp = breakpoints
        self._agg = aggs
        self._groups = groups

    def query(
        self, position: int
    ) -> tuple[dict[str, int], dict[str, int], frozenset[int]]:
        """Return (oncotree_counts, study_counts, active_group_ids) at position."""
        i = bisect.bisect_right(self._bp, position) - 1
        if i < 0:
            return {}, {}, frozenset()
        return self._agg[i][0], self._agg[i][1], self._groups[i]

    def coverage_segments(self) -> list[tuple[int, int, dict[str, int]]]:
        """Return maximal non-overlapping regions with constant OncoTree counts.

        The terminal breakpoint has no bounded region after it and is omitted.
        Adjacent sweep regions with identical counts are coalesced because group
        identity is irrelevant to an exported aggregate denominator.
        """
        segments: list[tuple[int, int, dict[str, int]]] = []
        for i, start in enumerate(self._bp[:-1]):
            end = self._bp[i + 1]
            counts = self._agg[i][0]
            if end <= start or not counts:
                continue
            if segments and segments[-1][1] == start and segments[-1][2] == counts:
                previous_start, _previous_end, previous_counts = segments[-1]
                segments[-1] = (previous_start, end, previous_counts)
            else:
                segments.append((start, end, dict(counts)))
        return segments

    @classmethod
    def build(
        cls,
        intervals: list[tuple[int, int, int]],
        classes: list[tuple[frozenset[int], dict[str, int], dict[str, int]]],
    ) -> _ContigIndex:
        """Build from (start, end, group_id) tuples and the patient classes.

        Each class is ``(group_ids, oncotree_counts, study_counts)``: the units
        assayed on exactly that set of coverage groups, tallied by OncoTree code
        and by study.
        """
        events: list[tuple[int, int, int]] = []
        for start, end, gid in intervals:
            events.append((start, +1, gid))
            events.append((end, -1, gid))

        # Sort by position, then sign ascending so removals (-1) are processed
        # before additions (+1) at the same position.  This correctly handles
        # adjacent half-open intervals: [100,200) ends before [200,300) starts.
        events.sort(key=lambda e: (e[0], e[1]))

        classes_of_group: dict[int, list[int]] = defaultdict(list)
        for ci, (group_ids, _oc, _sc) in enumerate(classes):
            for gid in group_ids:
                classes_of_group[gid].append(ci)

        depth: dict[int, int] = defaultdict(int)
        class_active: list[int] = [0] * len(classes)
        running_oc: dict[str, int] = defaultdict(int)
        running_sc: dict[str, int] = defaultdict(int)
        active: set[int] = set()

        def _apply(ci: int, sign: int) -> None:
            _groups, oc, sc = classes[ci]
            for k, v in oc.items():
                running_oc[k] += sign * v
                if running_oc[k] == 0:
                    del running_oc[k]
            for k, v in sc.items():
                running_sc[k] += sign * v
                if running_sc[k] == 0:
                    del running_sc[k]

        breakpoints: list[int] = []
        aggs: list[tuple[dict[str, int], dict[str, int]]] = []
        groups: list[frozenset[int]] = []

        i = 0
        while i < len(events):
            pos = events[i][0]
            j = i
            while j < len(events) and events[j][0] == pos:
                _, sign, gid = events[j]
                before = depth[gid]
                after = before + sign
                depth[gid] = after
                if before == 0 and after == 1:
                    active.add(gid)
                    for ci in classes_of_group[gid]:
                        class_active[ci] += 1
                        if class_active[ci] == 1:
                            _apply(ci, +1)
                elif before == 1 and after == 0:
                    active.discard(gid)
                    for ci in classes_of_group[gid]:
                        class_active[ci] -= 1
                        if class_active[ci] == 0:
                            _apply(ci, -1)
                j += 1
            breakpoints.append(pos)
            aggs.append((dict(running_oc), dict(running_sc)))
            groups.append(frozenset(active))
            i = j

        return cls(breakpoints, aggs, groups)


class CoverageIndex:
    """Coverage index mapping genomic positions to covered patient units.

    All coordinates are 0-based half-open (BED convention).
    Callers must convert VCF 1-based positions before querying.

    The indexed entity is a :class:`PatientUnit`, not a sample: prevalence is
    per patient, so a patient's several samples contribute one numerator and one
    denominator.  A unit is registered against the *set* of coverage groups its
    samples were assayed on and counts as covered wherever any of them covers --
    see :class:`_ContigIndex` for how that union is aggregated without
    double-counting.

    Internally uses a precomputed breakpoint-compressed index rather than an
    interval tree.  After all add_coverage/add_patients calls, the first query
    triggers a sweep line build that precomputes aggregate counts for every
    maximal region.  Subsequent queries are O(log B) bisect lookups with no
    per-query dict work.
    """

    def __init__(self) -> None:
        self.patient_metadata: dict[str, PatientInfo] = {}   # unit_id -> metadata
        self._unit_groups: dict[str, frozenset[int]] = {}    # unit_id -> group ids
        self._group_ids: dict[tuple[str, str | None], int] = {}  # (study, panel) -> group id
        self._group_labels: dict[int, str] = {}              # group_id -> panel label
        self._group_study: dict[int, str] = {}               # group_id -> study
        self._next_group: int = 0
        self._pending: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
        self._index: dict[str, _ContigIndex] = {}
        self._built: bool = False
        self._classes: list[tuple[frozenset[int], dict[str, int], dict[str, int]]] = []
        self._group_bp: dict[int, int] = {}
        self._class_bp: dict[frozenset[int], int] = {}
        self._class_label: dict[frozenset[int], str | None] = {}
        self._bp_built: bool = False

    # --- Registration ------------------------------------------------------

    def add_coverage(
        self,
        study: str,
        intervals: list[Interval],
        panel: str | None = None,
    ) -> int:
        """Register one coverage design and return its group id.

        Args:
            study: Study the design belongs to.
            intervals: The design's regions.
            panel: Panel name for a panelled study; None when the study has a
                single design.  ``(study, panel)`` must be unique.
        """
        key = (study, panel)
        if key in self._group_ids:
            raise ValueError(
                f"Coverage design already registered for study {study!r}, panel {panel!r}"
            )
        group_id = self._next_group
        self._next_group += 1
        self._group_ids[key] = group_id
        self._group_study[group_id] = study
        if panel is not None:
            self._group_labels[group_id] = panel
        for iv in intervals:
            self._pending[iv.contig].append((iv.start, iv.end, group_id))
        self._built = False
        self._bp_built = False
        return group_id

    def add_patients(self, units: list[PatientUnit]) -> None:
        """Register patient units against the coverage designs they were assayed on.

        Raises:
            ValueError: If a unit id repeats, or names a panel with no
                registered coverage design.
        """
        for unit in units:
            group_ids = []
            for panel in unit.panels:
                gid = self._group_ids.get((unit.study, panel))
                if gid is None:
                    raise ValueError(
                        f"Patient {unit.patient} ({unit.study}) is assigned to panel "
                        f"{panel!r}, which has no registered coverage design"
                    )
                group_ids.append(gid)
            self._register_unit(unit, frozenset(group_ids))

    def _register_unit(self, unit: PatientUnit, groups: frozenset[int]) -> None:
        unit_id = unit.unit_id
        if unit_id in self.patient_metadata:
            raise ValueError(
                f"Duplicate patient unit: {unit.patient} / {unit.oncotree} "
                f"(patient identifiers must be unique across studies)"
            )
        self.patient_metadata[unit_id] = PatientInfo(
            patient=unit.patient,
            oncotree=unit.oncotree,
            study=unit.study,
            sample_ids=unit.sample_ids,
        )
        self._unit_groups[unit_id] = groups
        self._built = False
        self._bp_built = False

    def add_study(
        self,
        samples: list[Sample],
        intervals: list[Interval],
        label: str | None = None,
    ) -> None:
        """Add one coverage design plus one patient unit per sample.

        A convenience wrapper over :meth:`add_coverage` + :meth:`add_patients`
        for the one-sample-per-patient case (and for tests).  Callers whose
        studies have several samples per patient must collapse them first -- see
        :func:`cancer_mutation_atlas.collate.collapse_to_patients` -- since this
        method makes each sample its own unit.

        Args:
            label: Optional panel name for panelled studies. When set, the
                group is included in panel_group_info() results.

        Raises:
            ValueError: If a patient unit already exists.
        """
        study = samples[0].study if samples else ""
        group_id = self.add_coverage(study, intervals, panel=label)
        for s in samples:
            self._register_unit(
                PatientUnit(
                    patient=s.patient_id,
                    oncotree=s.oncotree,
                    study=s.study,
                    panels=frozenset({label}),
                    sample_ids=(s.sample_id,),
                ),
                frozenset({group_id}),
            )

    # --- Queries -----------------------------------------------------------

    def _build(self) -> None:
        classes: dict[frozenset[int], tuple[dict[str, int], dict[str, int]]] = {}
        for unit_id, groups in self._unit_groups.items():
            info = self.patient_metadata[unit_id]
            oc, sc = classes.setdefault(groups, ({}, {}))
            oc[info.oncotree] = oc.get(info.oncotree, 0) + 1
            sc[info.study] = sc.get(info.study, 0) + 1
        self._classes = [(groups, oc, sc) for groups, (oc, sc) in classes.items()]
        self._index = {
            contig: _ContigIndex.build(ivs, self._classes)
            for contig, ivs in self._pending.items()
        }
        self._built = True

    def query_at(
        self, contig: str, position: int
    ) -> tuple[dict[str, int], dict[str, int], frozenset[int]]:
        """Return (oncotree_counts, study_counts, active_group_ids) at position."""
        if not self._built:
            self._build()
        idx = self._index.get(contig)
        if idx is None:
            return {}, {}, frozenset()
        return idx.query(position)

    def aggregate_at(
        self, contig: str, position: int
    ) -> tuple[dict[str, int], dict[str, int]]:
        """Return (oncotree_counts, study_counts) for all patients covering position."""
        oc, sc, _ = self.query_at(contig, position)
        return oc, sc

    def coverage_segments(
        self,
    ) -> list[tuple[str, int, int, dict[str, int]]]:
        """Export disjoint BED-style regions and their direct OncoTree counts.

        Rows are maximal regions on which every OncoTree denominator is
        constant.  Counts retain the atlas's patient-by-diagnosis unit: no
        patient identifiers are exposed and no taxonomy roll-up is performed.
        """
        if not self._built:
            self._build()
        return [
            (contig, start, end, counts)
            for contig in sorted(self._index)
            for start, end, counts in self._index[contig].coverage_segments()
        ]

    def is_covered(self, unit_id: str, contig: str, position: int) -> bool:
        """Return True if the patient unit has coverage at the 0-based position."""
        _, _, active_groups = self.query_at(contig, position)
        return self.is_covered_from_groups(unit_id, active_groups)

    def is_covered_from_groups(self, unit_id: str, active_groups: frozenset[int]) -> bool:
        """Check coverage using a pre-fetched active_groups set from query_at.

        True when *any* of the unit's designs covers the position: a patient
        assayed on two panels is covered by their union.
        """
        groups = self._unit_groups.get(unit_id)
        return groups is not None and not groups.isdisjoint(active_groups)

    def get_metadata(self, unit_id: str) -> PatientInfo:
        """Look up metadata for a patient unit."""
        return self.patient_metadata[unit_id]

    # --- Coverage sizes ----------------------------------------------------

    def _build_bp(self) -> None:
        """Compute merged base pairs per coverage group and per patient class.

        Both are merged rather than summed raw: a design whose BED contains
        overlapping intervals assays those bases once, and a patient's union
        across panels counts shared bases once.
        """
        by_group: dict[int, list[tuple[str, int, int]]] = defaultdict(list)
        for contig, ivs in self._pending.items():
            for start, end, gid in ivs:
                by_group[gid].append((contig, start, end))

        # Merge each design once; a multi-panel class then unions the already
        # merged lists, so the cost stays linear in the panels a class spans
        # rather than re-merging raw intervals per class.
        merged_by_group = {gid: merge_intervals(ivs) for gid, ivs in by_group.items()}
        by_group.clear()

        self._group_bp = {
            gid: sum(end - start for _c, start, end in ivs)
            for gid, ivs in merged_by_group.items()
        }

        class_bp: dict[frozenset[int], int] = {}
        for groups in set(self._unit_groups.values()):
            if len(groups) == 1:
                (gid,) = tuple(groups)
                class_bp[groups] = self._group_bp.get(gid, 0)
            else:
                merged = merge_intervals(
                    [iv for gid in groups for iv in merged_by_group.get(gid, [])]
                )
                class_bp[groups] = sum(end - start for _c, start, end in merged)
        self._class_bp = class_bp
        self._class_label.clear()
        self._bp_built = True

    def _group_coverage_bp(self) -> dict[int, int]:
        """Return covered base pairs per group_id."""
        if not self._bp_built:
            self._build_bp()
        return self._group_bp

    def coverage_bp_by_study(self) -> dict[str, int]:
        """Return total design base pairs per study (summed over its panels)."""
        group_bp = self._group_coverage_bp()
        study_bp: dict[str, int] = defaultdict(int)
        for gid, bp in group_bp.items():
            study_bp[self._group_study[gid]] += bp
        return dict(study_bp)

    def coverage_bp_per_patient(self) -> dict[str, int]:
        """Return covered base pairs for each patient unit.

        That is the union of the designs the unit's samples were assayed on --
        equal to the panel's footprint for the single-panel majority, and larger
        for a patient whose samples used different panels.  More accurate than
        a per-study figure for studies with multiple panels of different sizes.
        """
        if not self._bp_built:
            self._build_bp()
        return {
            unit_id: self._class_bp.get(groups, 0)
            for unit_id, groups in self._unit_groups.items()
        }

    def patient_panel_label(self, unit_id: str) -> str | None:
        """Return the panel a unit is attributed to for per-panel reporting.

        A unit assayed on several panels is attributed to the largest of them
        (ties broken by name) so per-panel counts still partition the study.
        Its own coverage denominator stays the union -- see
        :meth:`coverage_bp_per_patient`.

        Memoized per *panel set* rather than per unit: the answer depends only on
        which designs the unit sits on, and collation asks for it once per unit in
        each of several passes.
        """
        groups = self._unit_groups.get(unit_id)
        if not groups:
            return None
        # Ask for the sizes first: that rebuilds (and so clears the cache) if a
        # design or unit was registered since the last query.
        group_bp = self._group_coverage_bp()
        if groups in self._class_label:
            return self._class_label[groups]
        labelled = [(gid, self._group_labels[gid]) for gid in groups if gid in self._group_labels]
        label = (
            max(labelled, key=lambda g: (group_bp.get(g[0], 0), g[1]))[1]
            if labelled
            else None
        )
        self._class_label[groups] = label
        return label

    def panel_group_info(self) -> list[tuple[str, str, int, int]]:
        """Return [(study, panel_label, n_patients, coverage_bp)] for labelled groups."""
        group_bp = self._group_coverage_bp()
        label_counts: dict[tuple[str, str], int] = defaultdict(int)
        for unit_id, info in self.patient_metadata.items():
            label = self.patient_panel_label(unit_id)
            if label is not None:
                label_counts[(info.study, label)] += 1
        return [
            (
                self._group_study[gid],
                label,
                label_counts.get((self._group_study[gid], label), 0),
                group_bp.get(gid, 0),
            )
            for gid, label in self._group_labels.items()
        ]
