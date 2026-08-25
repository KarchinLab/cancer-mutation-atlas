"""FM -- Foundation Medicine FM-AD aggregated MAFs, tumour-only targeted panel.

One module per study, so onboarding a new study is a new file rather than an
edit to a shared list -- parallel study branches then merge without conflict.
"""

from __future__ import annotations

from ._spec import StudyPolicy, StudySpec

SPEC = StudySpec(
    name="FM",
    dir="FM",
    has_liftover=True,
    manifest_extra={},
    extra_manifest_input_templates=(),
    policy=StudyPolicy(
        has_depth_data=True,
        min_tumor_ad=True,
        coverage_type="panel",
        coverage_padding=True,
        aliquot_policy="single",
        patient_id_source="GDC case submitter_id; the sample is the tumour sample barcode, one per case for FM",
        artifact_filter="none",
        source_qc_filter="gdc_filter_flags",
        rationale=(
            "FoundationOne aggregated MAFs, tumour-only, exactly one file per case. "
            "FM's own gdc_pon/common_in_gnomAD flags are trusted at prep time (the "
            "shared germline filter still runs afterwards as a backstop).  Coverage "
            "is reconstructed from GENIE bait disclosures because GDC hosts no "
            "per-case panel metadata for FM-AD."
        ),
    ),
)
