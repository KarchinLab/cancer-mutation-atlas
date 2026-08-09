"""Core data structures for the Cancer Mutation Atlas."""

from __future__ import annotations

import bisect
from collections import defaultdict
from dataclasses import dataclass, field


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
    """A sample with metadata and optional panel."""

    sample_id: str
    oncotree: str
    study: str
    panel: str | None = None


@dataclass(frozen=True)
class SampleInfo:
    """Metadata for a single sample."""

    oncotree: str
    study: str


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
    """One row of the final CMA output file."""

    contig: str
    start: int  # 1-based VCF position
    ref: str
    alt: str
    oncotree_types: list[str]
    oncotree_variant_counts: list[int]
    oncotree_sample_counts: list[int]
    studies: list[str]
    study_variant_counts: list[int]
    study_sample_counts: list[int]


@dataclass
class SampleRow:
    """One row of the per-sample parquet output."""

    contig: str
    start: int  # 1-based VCF position
    ref: str
    alt: str
    sample: str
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
class SampleVariantDistribution:
    """Summary statistics for covered-variant counts per sample."""

    samples_with_zero: int
    min: int
    p25: float
    median: float
    mean: float
    p75: float
    p95: float
    max: int


@dataclass
class TmbDistribution:
    """Distribution of mutations-per-megabase across samples within a study."""

    n_samples: int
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
    """Coverage and TMB statistics for one panel within a panelled study."""

    n_samples: int
    coverage_bp: int
    tmb_per_mb: TmbDistribution | None = field(default=None)
    samples_below_min_tmb_coverage: int = field(default=0)


@dataclass
class StudyStats:
    """Per-study QC statistics."""

    total_samples: int
    samples_with_any_mutation: int
    samples_with_covered_mutation: int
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
    covered_samples: int
    fraction: float


@dataclass
class SampleCoverageRecord:
    """Per-sample coverage metadata emitted by collation for post-filter stats."""

    sample_id: str
    study: str
    panel: str | None   # None for non-panelled studies
    oncotree: str
    coverage_bp: int


@dataclass
class CollateDropoutStats:
    """Attrition/dropout statistics produced at collation time (pre-filter).

    Contains sample counts, coverage metadata, and collation-time dropout
    counts.  Variant quality metrics (TMB, top variants, variant types) are
    intentionally absent — those belong in AtlasStats, computed post-filter.
    """

    per_study: dict[str, StudyStats]   # variant_types / tmb_per_mb fields unused here
    unknown_samples_in_mutations: int
    unknown_mutation_records: int
    # Per-study count of samples excluded before indexing because their OncoTree
    # code was blank or not present in the MSK taxonomy (cannot be counted).
    samples_missing_oncotree: dict[str, int]
    samples_below_min_tmb_coverage: dict[str, int]
    total_unique_variants: int
    covered_unique_variants: int
    uncovered_unique_variants: int
    uncovered_carrier_mismatch: int
    oncotree_sample_counts: dict[str, int]


@dataclass
class AtlasStats:
    """Content statistics computed from the final germline-filtered atlas.

    All variant quality metrics (TMB, top variants, variant types) reflect
    the post-germline-filter state of the atlas.
    """

    per_study: dict[str, StudyStats]  # covered_unique_variants, variant_types, tmb_per_mb, panels
    oncotree_sample_counts: dict[str, int]   # duplicated from dropout for self-contained rendering
    oncotree_covered_variant_counts: dict[str, int]
    variant_types: VariantTypeStats
    covered_variants_per_sample: SampleVariantDistribution
    top_variants: list[TopVariantEntry]
    top_variants_count: list[TopVariantEntry]
    top_variants_by_oncotree: dict[str, list[TopVariantEntry]]
    top_variants_by_oncotree_count: dict[str, list[TopVariantEntry]]
    total_unique_variants: int
    covered_unique_variants: int
    samples_below_min_tmb_coverage: dict[str, int]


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


class _CoverageIndex:
    """Precomputed breakpoint-compressed coverage aggregate for one contig.

    Built via a sweep line over all interval start/end events.  Between
    consecutive breakpoints the set of covering groups is constant, so the
    aggregate (oncotree_counts, study_counts) and active group set are computed
    once at build time.  Point queries run in O(log B) via bisect, with no
    per-query iteration over intervals or dict accumulation.

    avoids the O(N) degradation that occurs when many intervals share identical
    (begin, end) coordinates — common in GENIE panel data.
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

    @classmethod
    def build(
        cls, intervals: list[tuple[int, int, dict[str, int], dict[str, int], int]]
    ) -> _CoverageIndex:
        """Build from (start, end, oncotree_counts, study_counts, group_id) tuples."""
        events: list[tuple[int, int, dict[str, int], dict[str, int], int]] = []
        for start, end, oc, sc, gid in intervals:
            events.append((start, +1, oc, sc, gid))
            events.append((end, -1, oc, sc, gid))

        # Sort by position, then sign ascending so removals (-1) are processed
        # before additions (+1) at the same position.  This correctly handles
        # adjacent half-open intervals: [100,200) ends before [200,300) starts.
        events.sort(key=lambda e: (e[0], e[1]))

        running_oc: dict[str, int] = defaultdict(int)
        running_sc: dict[str, int] = defaultdict(int)
        running_groups: set[int] = set()

        breakpoints: list[int] = []
        aggs: list[tuple[dict[str, int], dict[str, int]]] = []
        groups: list[frozenset[int]] = []

        i = 0
        while i < len(events):
            pos = events[i][0]
            j = i
            while j < len(events) and events[j][0] == pos:
                _, sign, oc, sc, gid = events[j]
                for k, v in oc.items():
                    running_oc[k] += sign * v
                    if running_oc[k] == 0:
                        del running_oc[k]
                for k, v in sc.items():
                    running_sc[k] += sign * v
                    if running_sc[k] == 0:
                        del running_sc[k]
                if sign > 0:
                    running_groups.add(gid)
                else:
                    running_groups.discard(gid)
                j += 1
            breakpoints.append(pos)
            aggs.append((dict(running_oc), dict(running_sc)))
            groups.append(frozenset(running_groups))
            i = j

        return cls(breakpoints, aggs, groups)


class CoverageIndex:
    """Coverage index mapping genomic positions to covered samples.

    All coordinates are 0-based half-open (BED convention).
    Callers must convert VCF 1-based positions before querying.

    Internally uses a precomputed breakpoint-compressed index rather than an
    interval tree.  After all add_study calls, the first query triggers a sweep
    line build that precomputes aggregate counts for every maximal region.
    Subsequent queries are O(log B) bisect lookups with no per-query dict work.
    """

    def __init__(self) -> None:
        self.sample_metadata: dict[str, SampleInfo] = {}
        self._sample_group: dict[str, int] = {}  # sample_id -> group_id
        self._group_labels: dict[int, str] = {}  # group_id -> panel label
        self._next_group: int = 0
        self._pending: dict[str, list[tuple[int, int, dict, dict, int]]] = defaultdict(
            list
        )
        self._index: dict[str, _CoverageIndex] = {}
        self._built: bool = False

    def add_study(
        self,
        samples: list[Sample],
        intervals: list[Interval],
        label: str | None = None,
    ) -> None:
        """Add a study's samples and coverage intervals.

        Args:
            label: Optional panel name for panelled studies. When set, the
                group is included in panel_group_info() results.

        Raises:
            ValueError: If a sample ID already exists.
        """
        group_id = self._next_group
        self._next_group += 1
        self._built = False
        if label is not None:
            self._group_labels[group_id] = label

        oc: dict[str, int] = defaultdict(int)
        sc: dict[str, int] = defaultdict(int)

        for s in samples:
            if s.sample_id in self.sample_metadata:
                raise ValueError(f"Duplicate sample identifier: {s.sample_id}")
            self.sample_metadata[s.sample_id] = SampleInfo(
                oncotree=s.oncotree, study=s.study
            )
            self._sample_group[s.sample_id] = group_id
            oc[s.oncotree] += 1
            sc[s.study] += 1

        agg_oc = dict(oc)
        agg_sc = dict(sc)
        for iv in intervals:
            self._pending[iv.contig].append(
                (iv.start, iv.end, agg_oc, agg_sc, group_id)
            )

    def _build(self) -> None:
        self._index = {
            contig: _CoverageIndex.build(ivs)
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
        """Return (oncotree_counts, study_counts) for all samples covering position."""
        oc, sc, _ = self.query_at(contig, position)
        return oc, sc

    def is_covered(self, sample_id: str, contig: str, position: int) -> bool:
        """Return True if sample_id has coverage at the given 0-based position."""
        _, _, active_groups = self.query_at(contig, position)
        gid = self._sample_group.get(sample_id)
        return gid is not None and gid in active_groups

    def is_covered_from_groups(
        self, sample_id: str, active_groups: frozenset[int]
    ) -> bool:
        """Check coverage using a pre-fetched active_groups set from query_at."""
        gid = self._sample_group.get(sample_id)
        return gid is not None and gid in active_groups

    def get_metadata(self, sample_id: str) -> SampleInfo:
        """Look up metadata for a sample."""
        return self.sample_metadata[sample_id]

    def _group_coverage_bp(self) -> dict[int, int]:
        """Return covered base pairs per group_id."""
        bp: dict[int, int] = defaultdict(int)
        for contig_intervals in self._pending.values():
            for start, end, _oc, _sc, gid in contig_intervals:
                bp[gid] += end - start
        return dict(bp)

    def _group_study_names(self) -> dict[int, str]:
        """Return study name per group_id (resolved from any sample in the group)."""
        result: dict[int, str] = {}
        for sid, gid in self._sample_group.items():
            if gid not in result:
                result[gid] = self.sample_metadata[sid].study
        return result

    def coverage_bp_by_study(self) -> dict[str, int]:
        """Return total interval base pairs per study (may include overlaps within a study)."""
        group_bp = self._group_coverage_bp()
        group_study = self._group_study_names()
        study_bp: dict[str, int] = defaultdict(int)
        for gid, bp in group_bp.items():
            study = group_study.get(gid)
            if study:
                study_bp[study] += bp
        return dict(study_bp)

    def coverage_bp_per_sample(self) -> dict[str, int]:
        """Return covered base pairs for each sample's specific panel/group.

        Samples sharing a panel (same add_study call) get the same value.
        This is more accurate than coverage_bp_by_study() for studies with
        multiple panels of different sizes.
        """
        group_bp = self._group_coverage_bp()
        return {sid: group_bp.get(gid, 0) for sid, gid in self._sample_group.items()}

    def sample_panel_label(self, sample_id: str) -> str | None:
        """Return the panel label for a sample's group, or None if unlabeled."""
        gid = self._sample_group.get(sample_id)
        return self._group_labels.get(gid) if gid is not None else None

    def panel_group_info(self) -> list[tuple[str, str, int, int]]:
        """Return [(study, panel_label, n_samples, coverage_bp)] for labelled groups."""
        group_bp = self._group_coverage_bp()
        group_study = self._group_study_names()
        group_counts: dict[int, int] = defaultdict(int)
        for gid in self._sample_group.values():
            group_counts[gid] += 1
        return [
            (
                group_study.get(gid, ""),
                label,
                group_counts.get(gid, 0),
                group_bp.get(gid, 0),
            )
            for gid, label in self._group_labels.items()
        ]
