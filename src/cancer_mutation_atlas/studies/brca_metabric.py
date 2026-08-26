"""METABRIC breast cancer targeted sequencing from cBioPortal."""

from __future__ import annotations

from ._spec import StudyPolicy, StudySpec

SPEC = StudySpec(
    name="brca_metabric",
    dir="brca_metabric",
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
            "cBioPortal PATIENT_ID from data_clinical_sample.txt; METABRIC has one "
            "tumour sample per patient (2,509 samples and 2,509 patients)"
        ),
        artifact_filter="none",
        source_qc_filter="none",
        rationale=(
            "METABRIC targeted 173 genes. Only the 2,433 samples assigned "
            "genePanelId=METABRIC_173 by cBioPortal are retained; the 76 unassigned "
            "samples are excluded from both numerator and denominator. NCBI_Build is "
            "handled per mutation row: GRCh37 calls are lifted and the two audited "
            "GRCh38 calls pass through unchanged. Coverage is reconstructed from the "
            "173-gene cBioPortal list using RefSeq Select coding exons in native hg38 "
            "and the atlas-wide coverage_pad_bp, not the paper's assay-layout +/-500 bp. "
            "This denominator is an approximation calibrated against MDSIWG152 at "
            "94.1% recall and 92.7% precision for 15 bp padding."
        ),
    ),
)
