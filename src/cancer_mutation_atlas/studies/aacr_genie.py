"""AACR GENIE -- multi-panel tumour-only targeted sequencing (hg19 input).

One module per study, so onboarding a new study is a new file rather than an
edit to a shared list -- parallel study branches then merge without conflict.
"""

from __future__ import annotations

from ._spec import PANEL_MANIFEST_EXTRA, StudyPolicy, StudySpec

SPEC = StudySpec(
    name="AACR_genie",
    dir="AACR_genie/v20",
    has_liftover=True,
    manifest_extra=dict(PANEL_MANIFEST_EXTRA),
    extra_manifest_input_templates=(),
    policy=StudyPolicy(
        has_depth_data=True,
        min_tumor_ad=False,
        min_tumor_ad_exemption=(
            "Contributor depth reporting is uneven across GENIE centres and a "
            "shared floor has not been validated against it; GENIE's artifact "
            "regime is the panel dropout + site blacklist instead.  Revisit once "
            "the t_alt_count completeness/depth distribution is characterised."
        ),
        coverage_type="panel",
        coverage_padding=True,
        aliquot_policy="single",
        patient_id_source="GENIE PATIENT_ID (data_clinical_sample.txt)",
        artifact_filter="genie_panel",
        source_qc_filter="none",
        rationale=(
            "Multi-panel tumour-only targeted sequencing, hg19 input.  Artifact "
            "control is cohort-level (whole-panel dropout plus curated and "
            "data-driven site blacklists) rather than per-row depth.  One file "
            "per sample, but ~12% of patients contribute several samples (CMA-66), "
            "so this is the study where the patient collapse does the most work: "
            "those samples are unioned at collation, over the union of their "
            "panels, and counted once."
        ),
    ),
)
