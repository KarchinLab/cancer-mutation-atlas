"""TCGA -- GDC ensemble masked WXS MAFs, per-capture-design coverage (hg38 native).

One module per study, so onboarding a new study is a new file rather than an
edit to a shared list -- parallel study branches then merge without conflict.
"""

from __future__ import annotations

from ._spec import PANEL_MANIFEST_EXTRA, StudyPolicy, StudySpec

SPEC = StudySpec(
    name="TCGA",
    dir="TCGA",
    has_liftover=False,
    manifest_extra=dict(PANEL_MANIFEST_EXTRA),
    extra_manifest_input_templates=("{metadata_dir}/capture_kits.TCGA.csv",),
    policy=StudyPolicy(
        has_depth_data=True,
        min_tumor_ad=True,
        coverage_type="panel",
        coverage_padding=True,
        aliquot_policy="select_one",
        artifact_filter="none",
        source_qc_filter="none",
        rationale=(
            "GDC ensemble masked WXS MAFs; GDC's own masking already removes the "
            "germline/PoN class.  One MAF per case is selected (primary > "
            "new-primary > recurrent > metastatic) rather than merged, so a case's "
            "count is not the union of biologically distinct tumours.  Coverage is "
            "per capture design, with an intersection fallback."
        ),
    ),
)
