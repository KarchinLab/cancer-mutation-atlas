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
        aliquot_policy="merge_all",
        patient_id_source="GDC case submitter_id (TCGA-XX-XXXX); the sample is the\n            tumour sample barcode, so a case with a primary and a metastasis is\n            two samples of one patient",
        artifact_filter="none",
        source_qc_filter="none",
        rationale=(
            "GDC ensemble masked WXS MAFs; GDC's own masking already removes the "
            "germline/PoN class.  All of a case's aliquot MAFs are merged, with the "
            "depth floor applied per aliquot first -- the former select-one rule "
            "(primary > new-primary > recurrent > metastatic) existed to stop a "
            "sample's count becoming the union of biologically distinct tumours, "
            "which counting patients rather than samples now handles.  Coverage is "
            "per MAF: Broad agilent_1.1 for MC3 samples, whose open calls GDC masked "
            "to it, else the MAF's own capture design."
        ),
    ),
)
