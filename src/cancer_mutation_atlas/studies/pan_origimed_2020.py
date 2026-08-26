"""pan_origimed_2020 -- OrigiMed CSYS pan-cancer targeted sequencing."""

from __future__ import annotations

from ._spec import StudyPolicy, StudySpec

SPEC = StudySpec(
    name="pan_origimed_2020",
    dir="pan_origimed_2020",
    has_liftover=False,
    manifest_extra={},
    extra_manifest_input_templates=(),
    policy=StudyPolicy(
        has_depth_data=False,
        min_tumor_ad=False,
        coverage_type="panel",
        coverage_padding=True,
        aliquot_policy="single",
        patient_id_source=(
            "cBioPortal PATIENT_ID from data_clinical_sample.txt; SAMPLE_ID and "
            "PATIENT_ID are distinct identifiers but form a one-to-one mapping "
            "across all 10,194 cases (one tumour per patient)"
        ),
        artifact_filter="none",
        source_qc_filter="none",
        rationale=(
            "Cao et al. 2020 is tumour-only profiling of 10,194 Chinese cancers "
            "with the study-wide OrigiMed CSYS 450-gene panel. The REST mutation "
            "profile provides no tumour allele-depth fields, so the atlas depth "
            "floor cannot be applied. It has "
            "profile has 93,876 GRCh37, 3 native-GRCh38, and 10 unset-build rows, "
            "which are split per row before liftOver. Coverage is reconstructed "
            "from 449 coding gene models (PCA3 is non-coding) and padded by "
            "coverage_pad_bp. It is an approximate denominator: selected introns, "
            "the likely TERT promoter target, and multi-isoform coding sequence are "
            "not faithfully represented. With no matched normals or source germline "
            "flag, germline removal is entirely deferred to the shared filter."
        ),
    ),
)
