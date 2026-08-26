"""prad_p1000 -- cBioPortal REST API, WES matched tumor-normal (Armenia 2018).

The first cBioPortal-sourced study (CMA-82); see
``cancer_mutation_atlas.cbioportal_prep`` and ``scripts/cbioportal_download.py``
for the shared download/parse half every later cBioPortal study reuses.

One module per study, so onboarding a new study is a new file rather than an
edit to a shared list -- parallel study branches then merge without conflict.
"""

from __future__ import annotations

from ._spec import StudyPolicy, StudySpec

SPEC = StudySpec(
    name="prad_p1000",
    dir="prad_p1000",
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
            "cBioPortal PATIENT_ID (data_clinical_sample.txt); this study's "
            "SAMPLE_ID and PATIENT_ID are identical strings for every case -- one "
            "tumour sample per patient, confirmed against the live API"
        ),
        artifact_filter="none",
        source_qc_filter="none",
        rationale=(
            "Armenia et al. 2018 (Nat Genet): 1013 prostate WES tumor/normal pairs, "
            "matched-normal calling, one sample per patient. NCBI_Build is per-ROW, "
            "not per-file -- of 61,495 mutation records, 61,441 are GRCh37, 52 are "
            "already GRCh38, and 2 are unset; prad_p1000_mutations splits on it "
            "(cbioportal_prep.split_by_build) so the 52 native-hg38 rows are never "
            "lifted a second time and the 2 unset rows are dropped and counted "
            "rather than guessed at. Coverage is the authors' own intersected WES "
            "target BED (prad_p1000_wes_intersect, banked by CMA-76 -- the file "
            "that literally generated their published calls, not a proxy design), "
            "regenerated here with coverage_pad_bp applied pre-liftover per the "
            "atlas-wide design (see workflow/README.md)."
        ),
    ),
)
