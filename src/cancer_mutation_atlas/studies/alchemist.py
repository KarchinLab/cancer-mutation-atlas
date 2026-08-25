"""ALCHEMIST -- GDC open-access ensemble masked WXS MAFs, single capture design.

One module per study, so onboarding a new study is a new file rather than an
edit to a shared list -- parallel study branches then merge without conflict.
"""

from __future__ import annotations

from ._spec import PANEL_MANIFEST_EXTRA, StudyPolicy, StudySpec

SPEC = StudySpec(
    name="ALCHEMIST",
    dir="ALCHEMIST",
    has_liftover=False,
    manifest_extra=dict(PANEL_MANIFEST_EXTRA),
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
            "Same GDC ensemble masked MAF product as TCGA and CPTAC_open, merging "
            "all of a case's aliquots with the depth floor applied per aliquot "
            "first.  Single Nextera Rapid Capture Exome v1.2 design for every case "
            "(no per-case kit resolution exists yet)."
        ),
    ),
)
