"""REBC -- GDC MuTect2 whole-genome calls with matched normals (hg38 native).

One module per study, so onboarding a new study is a new file rather than an
edit to a shared list -- parallel study branches then merge without conflict.
"""

from __future__ import annotations

from ._spec import StudyPolicy, StudySpec

SPEC = StudySpec(
    name="REBC",
    dir="REBC",
    has_liftover=False,
    manifest_extra={},
    extra_manifest_input_templates=(),
    policy=StudyPolicy(
        has_depth_data=True,
        min_tumor_ad=True,
        coverage_type="whole_genome",
        coverage_padding=False,
        aliquot_policy="single",
        patient_id_source="GDC case submitter_id; the sample is the tumour sample barcode",
        artifact_filter="gdc_wgs",
        source_qc_filter="vcf_filter_pass",
        rationale=(
            "GDC MuTect2 WGS with matched normals.  Whole-genome coverage has no "
            "target boundary to pad.  WGS is the one setting where the sequence-"
            "context artifact classes (repeat mismapping, slippage, unsupported "
            "recurrence) dominate, so the gdc_wgs regime applies here and not to "
            "the selected-region studies."
        ),
    ),
)
