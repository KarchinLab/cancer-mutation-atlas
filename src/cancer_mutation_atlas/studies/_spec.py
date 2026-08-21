"""Study specification types and the invariants every study must satisfy.

The concrete studies live one-per-module beside this file (``tcga.py``,
``rebc.py``, …), each exporting a single ``SPEC``; ``__init__`` discovers them.
See that module for why the registry is split this way.

This module exists because study onboarding kept losing filters.  Each study's
prep-stage obligations previously existed only as *precedent* in some other
study's rule file, so a new study was written by copying a neighbour and
silently inherited whatever that neighbour happened to do.  CPTAC_open was
modelled on TCGA (got dedup, missed coverage padding); ALCHEMIST was modelled
partly on REBC (got the depth floor, missed coverage padding).

The fix is to make the decisions explicit and machine-checkable: every
:class:`StudyPolicy` field must be answered, "no" is a legitimate answer but has
to be typed deliberately, and the fields where "no" is usually wrong (see
:meth:`StudyPolicy.validate`) additionally demand a written exemption.  The
invariants that were actually violated in practice are enforced here, so
re-introducing either historical bug is an ImportError rather than a quietly
wrong denominator.

The same reasoning covers who a study's *patients* are.  Prevalence is per
patient, so collation collapses each study's samples onto patients before
counting anything (CMA-44); a study that never said where its patient ids come
from would have each of its samples silently counted as a separate patient.
``patient_id_source`` is therefore required, and ``aliquot_policy`` has lost
``select_one`` -- with patients as the counting unit, dropping a case's other
aliquot files can only lose real variants.
"""

from __future__ import annotations

from dataclasses import dataclass

# Multi-file-per-case handling.  A "case" is the study's sample unit; GDC may
# host several aliquot files per case.
#
# There is one policy, not a choice: everything a case has is merged.  Selecting
# one file per case -- TCGA's old tumour-type priority -- was a workaround for
# counting samples, where unioning two tumours' calls inflated that sample's
# apparent burden.  Collation now counts *patients* (see
# ``cancer_mutation_atlas.collate.collapse_to_patients``): a variant counts once
# per patient however many of their files carry it, so discarding a case's other
# aliquots only loses real variants.  ``select_one`` is therefore not a legal
# answer -- re-introducing it is an ImportError, not a quiet loss of sensitivity.
#
# The dedup after the union is one shared rule, not a per-study one:
# ``artifact_filter.dedupe_case_variants`` keeps the best-supported row for a
# variant, matching what ``collate._depth_rank`` does when a *patient's* samples
# repeat one.  Two stages collapse duplicates and they must agree, or the depth
# and VAF in atlas.per_patient.parquet would depend on which stage got there
# first.
ALIQUOT_POLICIES = frozenset({
    "single",      # exactly one source file per case; nothing to reconcile
    "merge_all",   # several exist, all are unioned under the case id, then deduped
})

# Cohort-level platform-artifact regime applied during prep.
ARTIFACT_FILTERS = frozenset({
    "none",
    "gdc_wgs",      # mismapping / slippage / unsupported recurrence + hotspot rescue
    "genie_panel",  # panel dropout + curated/computed site blacklist
})

# Per-row QC the *source* already expresses, which the study chooses to trust.
SOURCE_QC_FILTERS = frozenset({
    "none",              # source carries no per-row QC we act on
    "vcf_filter_pass",   # VCF FILTER must be PASS/.
    "gdc_filter_flags",  # named GDC_FILTER flags are dropped
})

COVERAGE_TYPES = frozenset({
    "panel",         # exon/target-only design; needs intron padding
    "whole_genome",  # no target boundary; padding is meaningless
})


@dataclass(frozen=True)
class StudyPolicy:
    """The prep-stage decisions every study must make explicitly.

    Every field is required.  There is no default for the substantive choices,
    because a default is precisely how a study silently skips a filter.
    """

    #: Does the source provide per-variant tumour alt depth?
    has_depth_data: bool
    #: Is the atlas-wide ``germline_filter.min_tumor_ad`` floor applied?
    min_tumor_ad: bool
    #: Exon/target design ("panel") or whole-genome?
    coverage_type: str
    #: Is ``coverage_pad_bp`` applied to the coverage design?
    coverage_padding: bool
    #: How several source files for one case are reconciled.
    aliquot_policy: str
    #: Where the ``patient`` column of samples.tsv comes from, in the source's
    #: own terms (e.g. "GDC case submitter_id", "GENIE PATIENT_ID").  Required:
    #: collation counts patients, so a study that never answered this would have
    #: every sample counted as its own patient.  Say so explicitly when the
    #: sample *is* the patient -- that is an answer, not an absence of one.
    patient_id_source: str
    #: Cohort-level artifact regime.
    artifact_filter: str
    #: Source-expressed per-row QC this study trusts.
    source_qc_filter: str
    #: Why this study's answers are what they are.  Required, non-empty.
    rationale: str
    #: Required iff depth data exists but the floor is not applied.  Forces the
    #: exemption to be argued rather than merely omitted.
    min_tumor_ad_exemption: str | None = None

    def validate(self, name: str) -> None:
        """Raise ValueError if this policy is incomplete or self-inconsistent."""
        if self.coverage_type not in COVERAGE_TYPES:
            raise ValueError(
                f"{name}: coverage_type={self.coverage_type!r} not in {sorted(COVERAGE_TYPES)}"
            )
        if self.aliquot_policy not in ALIQUOT_POLICIES:
            raise ValueError(
                f"{name}: aliquot_policy={self.aliquot_policy!r} not in {sorted(ALIQUOT_POLICIES)}"
            )
        if self.artifact_filter not in ARTIFACT_FILTERS:
            raise ValueError(
                f"{name}: artifact_filter={self.artifact_filter!r} not in {sorted(ARTIFACT_FILTERS)}"
            )
        if self.source_qc_filter not in SOURCE_QC_FILTERS:
            raise ValueError(
                f"{name}: source_qc_filter={self.source_qc_filter!r} not in "
                f"{sorted(SOURCE_QC_FILTERS)}"
            )
        if not self.rationale.strip():
            raise ValueError(f"{name}: rationale is required and must be non-empty")
        if not self.patient_id_source.strip():
            raise ValueError(
                f"{name}: patient_id_source is required and must be non-empty -- name the "
                "source field the samples.tsv 'patient' column is built from (collation "
                "counts patients, not samples)"
            )

        # Invariant 1 — the CPTAC_open / ALCHEMIST bug.  A target-based design is
        # tight to the coding exons; hybrid-capture reads routinely extend past
        # that boundary and are called accurately there, so an unpadded panel
        # denominator under-counts covered sequence and pushes real near-exon
        # calls into collate's uncovered bucket.
        if self.coverage_type == "panel" and not self.coverage_padding:
            raise ValueError(
                f"{name}: coverage_type='panel' requires coverage_padding=True "
                "(exon-tight designs must be padded by coverage_pad_bp; see "
                "workflow/README.md 'Intron padding')"
            )
        # Padding a whole-genome design is meaningless, not merely unnecessary.
        if self.coverage_type == "whole_genome" and self.coverage_padding:
            raise ValueError(
                f"{name}: coverage_type='whole_genome' cannot use coverage_padding "
                "(there is no target boundary to pad)"
            )

        # Invariant 2 — the TCGA / FM / CPTAC_open bug.  Skipping the shared
        # depth floor where depth exists is allowed, but must be argued.
        if (
            self.has_depth_data
            and not self.min_tumor_ad
            and not (self.min_tumor_ad_exemption or "").strip()
        ):
            raise ValueError(
                f"{name}: has_depth_data=True with min_tumor_ad=False requires a "
                "non-empty min_tumor_ad_exemption explaining why the atlas-wide "
                "floor does not apply"
            )
        if not self.has_depth_data and self.min_tumor_ad:
            raise ValueError(
                f"{name}: min_tumor_ad=True is impossible with has_depth_data=False"
            )
        if self.min_tumor_ad and self.min_tumor_ad_exemption:
            raise ValueError(
                f"{name}: min_tumor_ad_exemption is meaningless when min_tumor_ad=True"
            )


#: Manifest keys a study needs when its coverage BED is per-panel (BED4 col 4)
#: and samples.tsv carries a matching `panel` column.
PANEL_MANIFEST_EXTRA: dict[str, object] = {
    "coverage_panel_col": 3,
    "sample_panel_col": "panel",
}


@dataclass(frozen=True)
class StudySpec:
    """Everything the selection-aware rules need to know about one study."""

    name: str
    #: Subdirectory under prepared/ holding this study's outputs.
    dir: str
    #: Does this study produce a liftover_stats.json?
    has_liftover: bool
    #: Extra keys merged into this study's manifest.json entry.
    manifest_extra: dict[str, object]
    #: Additional cma_manifest inputs, as templates taking {metadata_dir}.
    extra_manifest_input_templates: tuple[str, ...]
    policy: StudyPolicy

    def extra_manifest_inputs(self, metadata_dir: str) -> list[str]:
        return [t.format(metadata_dir=metadata_dir) for t in self.extra_manifest_input_templates]

    def data_dir(self, base: str) -> str:
        """Where this study's downloaded source files live under base_dir.

        Derived rather than declared per study in the Snakefile preamble: that
        preamble was a contiguous block of `<STUDY>_DATA_DIR = ...` lines, which
        is precisely the region two parallel study branches both append to.
        """
        return f"{base}/data/{self.dir}"
