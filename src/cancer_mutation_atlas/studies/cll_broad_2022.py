"""CLL Broad 2022 -- multi-cohort CLL WES/WGS meta-analysis."""

from __future__ import annotations

from ._spec import StudyPolicy, StudySpec

SPEC = StudySpec(
    name="cll_broad_2022",
    dir="cll_broad_2022",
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
            "sequenced tumour specimen and repeated specimens collapse to the patient"
        ),
        artifact_filter="none",
        source_qc_filter="none",
        rationale=(
            "Knisbacher et al. 2022 combines matched tumour-normal WES and WGS across "
            "six cohorts. The cBioPortal mutation-data list defines the 1,075 sequenced "
            "samples; it is used instead of all 1,154 registered clinical samples. The "
            "REST mutation profile contains 30,238 GRCh37 records for the 984 WES "
            "samples. Its 55 NOTCH1 calls in 54 samples show that the separate 293-sample "
            "NOTCH1 3'UTR targeted assay is not mixed into this profile. Broad ICE is the "
            "single denominator: CMA-81 found it contains 99.98% of calls in every source "
            "cohort while alternative exome designs do not; WGS covers that footprint too. "
            "The native-hg38 ICE targets are padded by coverage_pad_bp before collation."
        ),
    ),
)
