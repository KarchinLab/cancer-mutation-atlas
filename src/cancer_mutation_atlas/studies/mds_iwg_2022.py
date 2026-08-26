"""MDS IWG 2022 -- IPSS-M derivation cohort from cBioPortal."""

from __future__ import annotations

from ._spec import StudyPolicy, StudySpec

SPEC = StudySpec(
    name="mds_iwg_2022",
    dir="mds_iwg_2022",
    has_liftover=False,
    manifest_extra={},
    extra_manifest_input_templates=(),
    policy=StudyPolicy(
        has_depth_data=True,
        min_tumor_ad=True,
        coverage_type="panel",
        coverage_padding=True,
        aliquot_policy="single",
        patient_id_source=(
            "cBioPortal PATIENT_ID from data_clinical_sample.txt; SAMPLE_ID is the "
            "assayed tumour sample and repeated samples are collapsed to the patient"
        ),
        artifact_filter="none",
        source_qc_filter="none",
        rationale=(
            "Bernard et al. 2022 IPSS-M derivation cohort: tumour-only unmatched "
            "targeted profiling with no source germline flags, so germline removal "
            "is entirely the shared atlas germline_filter. WHO_2016 plus MDS_TYPE "
            "are mapped through the human-reviewed oncotree_mapping.MDS_IWG.csv. "
            "All 15,685 source calls fall within the padded MDSIWG152 gene tiles, "
            "so the genes-only IWG-PM design is the denominator; rsID genotyping, "
            "CNV and Y-loss probe tiles in the larger design are excluded."
        ),
    ),
)
