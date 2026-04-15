"""Core data structures for the Cancer Mutation Atlas."""

from __future__ import annotations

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
    """

    def __init__(self) -> None:
        self.sample_metadata: dict[str, SampleInfo] = {}
        self.trees: dict[str, IntervalTree] = {}

    def add_study(
        self,
        samples: list[Sample],
        intervals: list[Interval],
    ) -> None:
        """Add a study's samples and coverage intervals.

        Raises:
            ValueError: If a sample ID already exists.
        """
        study_sample_ids: set[str] = set()
        for s in samples:
            if s.sample_id in self.sample_metadata:
                raise ValueError(f"Duplicate sample identifier: {s.sample_id}")
            self.sample_metadata[s.sample_id] = SampleInfo(oncotree=s.oncotree, study=s.study)
            study_sample_ids.add(s.sample_id)

        sample_set = frozenset(study_sample_ids)
        for iv in intervals:
            if iv.contig not in self.trees:
                self.trees[iv.contig] = IntervalTree()
            self.trees[iv.contig].addi(iv.start, iv.end, sample_set)

    def samples_at(self, contig: str, position: int) -> set[str]:
        """Return all sample IDs with coverage at a 0-based position."""
        tree = self.trees.get(contig)
        if tree is None:
            return set()
        result: set[str] = set()
        for interval in tree[position]:
            result.update(interval.data)
        return result

    def get_metadata(self, sample_id: str) -> SampleInfo:
        """Look up metadata for a sample."""
        return self.sample_metadata[sample_id]
