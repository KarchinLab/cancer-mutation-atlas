"""CPTAC_open -- GDC ensemble masked WXS MAFs, one capture kit consortium-wide.

One module per study, so onboarding a new study is a new file rather than an
edit to a shared list -- parallel study branches then merge without conflict.
"""

from __future__ import annotations

from ._spec import StudyPolicy, StudySpec

SPEC = StudySpec(
    name="CPTAC_open",
    dir="CPTAC_open",
    has_liftover=False,
    manifest_extra={},
    extra_manifest_input_templates=(),
    policy=StudyPolicy(
        has_depth_data=True,
        min_tumor_ad=True,
        coverage_type="panel",
        coverage_padding=True,
        aliquot_policy="merge_all",
        patient_id_source="GDC case submitter_id; the sample is the tumour sample barcode",
        artifact_filter="none",
        source_qc_filter="none",
        rationale=(
            "Same GDC ensemble masked MAF product as TCGA.  All of a case's aliquot "
            "MAFs are merged to maximise per-patient sensitivity, with the depth floor "
            "applied per aliquot before the merge. "
            "One capture kit consortium-wide, so a single coverage design and no "
            "panel column."
        ),
    ),
)
