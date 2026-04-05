"""Core data structures for the Cancer Mutation Atlas."""

from __future__ import annotations

from dataclasses import dataclass
from intervaltree import IntervalTree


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
        samples: list[tuple[str, str, str]],
        intervals: list[tuple[str, int, int]],
    ) -> None:
        """Add a study's samples and coverage intervals.

        Args:
            samples: List of (sample_id, oncotree, study) tuples.
            intervals: List of (contig, start, end) tuples in BED coordinates.

        Raises:
            ValueError: If a sample ID already exists.
        """
        study_sample_ids: set[str] = set()
        for sample_id, oncotree, study in samples:
            if sample_id in self.sample_metadata:
                raise ValueError(f"Duplicate sample identifier: {sample_id}")
            self.sample_metadata[sample_id] = SampleInfo(oncotree=oncotree, study=study)
            study_sample_ids.add(sample_id)

        sample_set = frozenset(study_sample_ids)
        for contig, start, end in intervals:
            if contig not in self.trees:
                self.trees[contig] = IntervalTree()
            self.trees[contig].addi(start, end, sample_set)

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
