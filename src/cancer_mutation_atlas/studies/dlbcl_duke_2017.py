"""DLBCL Duke 2017 -- Reddy et al. WES cohort from cBioPortal."""

from __future__ import annotations

from ._spec import StudyPolicy, StudySpec

SPEC = StudySpec(
    name="dlbcl_duke_2017",
    dir="dlbcl_duke_2017",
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
            "PATIENT_ID are identical strings for every case -- one tumour sample "
            "per patient"
        ),
        artifact_filter="none",
        source_qc_filter="none",
        rationale=(
            "Reddy et al. 2017 (Cell): 1,001 DLBCL WES cases, 400 with a paired "
            "normal per the study description -- that split isn't recoverable from "
            "cBioPortal's files (Matched_Norm_Sample_Barcode and the t/n depth "
            "columns are blank on all 7,105 mutation rows), so the atlas depth "
            "floor cannot be applied and germline removal is entirely the shared "
            "germline_filter. All 1,001 samples are WXS on one design, Agilent "
            "SureSelect Human All Exon V5, confirmed against the live "
            "data_gene_panel_matrix.txt/case lists rather than assumed. NCBI_Build "
            "is per-ROW, not per-file: of 6,936 REST records, 6,935 are GRCh37 and "
            "1 is native GRCh38 (an IRF4 call), so dlbcl_duke_2017_mutations_prep "
            "splits by row (cbioportal_prep.split_by_build) like prad_p1000/"
            "pan_origimed_2020, not a single hard liftover. Coverage is agilent_v5 "
            "(AstraZeneca-NGS/reference_data, native hg38, CMA-79), padded by "
            "coverage_pad_bp; it needs no liftover of its own."
        ),
    ),
)
