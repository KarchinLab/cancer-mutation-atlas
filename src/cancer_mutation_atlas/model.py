"""Core data structures for the Cancer Mutation Atlas."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from intervaltree import IntervalTree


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


class IntervalTreeCounts:
    """Coverage index mapping genomic positions to covered samples.

    All coordinates are 0-based half-open (BED convention).
    Callers must convert VCF 1-based positions before querying.

    Each call to add_study pre-aggregates sample counts by oncotree and study
    into a single (oncotree_counts, study_counts) tuple stored in every interval
    for that group. aggregate_at() sums these tuples across all groups covering
    a position — O(intervals_at_position) rather than O(samples_at_position).

    is_covered() checks whether a specific sample's group has any interval
    covering a position using Python object identity on the stored tuple, so it
    needs no extra data structures beyond what's already in the main tree.
    """

    def __init__(self) -> None:
        self.sample_metadata: dict[str, SampleInfo] = {}
        self._trees: dict[str, IntervalTree] = {}  # data = (oncotree_counts, study_counts)
        self._sample_group: dict[str, str] = {}  # sample_id -> group_key
        self._group_agg: dict[str, tuple[dict[str, int], dict[str, int]]] = {}
        self._next_group: int = 0

    def add_study(
        self,
        samples: list[Sample],
        intervals: list[Interval],
    ) -> None:
        """Add a study's samples and coverage intervals.

        Raises:
            ValueError: If a sample ID already exists.
        """
        group_key = str(self._next_group)
        self._next_group += 1

        oncotree_counts: dict[str, int] = defaultdict(int)
        study_counts: dict[str, int] = defaultdict(int)

        for s in samples:
            if s.sample_id in self.sample_metadata:
                raise ValueError(f"Duplicate sample identifier: {s.sample_id}")
            self.sample_metadata[s.sample_id] = SampleInfo(oncotree=s.oncotree, study=s.study)
            self._sample_group[s.sample_id] = group_key
            oncotree_counts[s.oncotree] += 1
            study_counts[s.study] += 1

        # One shared tuple per group — stored by reference in every interval so
        # is_covered() can identify the group via Python object identity.
        agg_data: tuple[dict[str, int], dict[str, int]] = (
            dict(oncotree_counts),
            dict(study_counts),
        )
        self._group_agg[group_key] = agg_data

        for iv in intervals:
            if iv.contig not in self._trees:
                self._trees[iv.contig] = IntervalTree()
            self._trees[iv.contig].addi(iv.start, iv.end, agg_data)

    def aggregate_at(
        self, contig: str, position: int
    ) -> tuple[dict[str, int], dict[str, int]]:
        """Return (oncotree_counts, study_counts) summed over all groups covering position."""
        tree = self._trees.get(contig)
        if tree is None:
            return {}, {}
        oncotree_total: dict[str, int] = defaultdict(int)
        study_total: dict[str, int] = defaultdict(int)
        for interval in tree[position]:
            oc, sc = interval.data
            for k, v in oc.items():
                oncotree_total[k] += v
            for k, v in sc.items():
                study_total[k] += v
        return dict(oncotree_total), dict(study_total)

    def is_covered(self, sample_id: str, contig: str, position: int) -> bool:
        """Return True if sample_id's group has coverage at the given 0-based position."""
        group_key = self._sample_group.get(sample_id)
        if group_key is None:
            return False
        tree = self._trees.get(contig)
        if tree is None:
            return False
        group_agg = self._group_agg[group_key]
        # Object identity: each group's agg_data tuple is the same object in every
        # interval belonging to that group, so `is` distinguishes groups cheaply.
        return any(iv.data is group_agg for iv in tree[position])

    def get_metadata(self, sample_id: str) -> SampleInfo:
        """Look up metadata for a sample."""
        return self.sample_metadata[sample_id]
