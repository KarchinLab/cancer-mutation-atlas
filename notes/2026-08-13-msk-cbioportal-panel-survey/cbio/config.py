"""
Configuration for the cBioPortal MSK mutation-panel survey.

Edit STUDIES to add/remove studies. Edit MIN_TUMOR_PATIENTS to change the
per-study inclusion threshold (step 3 of the analysis).
"""

import os
from pathlib import Path

# -----------------------------------------------------------------------
# Studies to survey (cBioPortal study IDs)
# -----------------------------------------------------------------------
STUDIES = [
    "msk_impact_50k_2026",
    "msk_ch_2023",
    "msk_met_2021",
    "msk_chord_2024",
    "msk_ch_2020",
    "msk_impact_2017",
    "sarcoma_msk_2022",
    "msk_ctdna_vte_2024",
    "pancan_mimsi_msk_2024",
    "mds_mskcc_2020",
    "breast_msk_2025",
    "pdac_msk_2024",
    "luad_mskcc_2023_met_organotropism",
    "prostate_msk_2024",
    "sarcoma_mskcc_2022",
    "prad_msk_stopsack_2021",
    "heme_msk_impact_2022",
    "ucec_ancestry_cds_msk_2023",
    "breast_msk_2018",
    "tmb_mskcc_2018",
    "crc_eo_2020",
    "prad_cdk12_mskcc_2020",
    "prad_pik3r1_msk_2021",
    "hcc_msk_2024",
    "biliary_tract_msk_2026",
    "nsclc_ctdx_msk_2022",
    "breast_ink4_msk_2021",
    "crc_msk_2017",
]

# RESOLVED (live run 2026-08-13): "sarcoma_msk_2022" and "sarcoma_mskcc_2022"
# are two *distinct* studies, not aliases:
#   sarcoma_msk_2022   = "Soft Tissue and Bone Sarcoma (MSK, Nat Commun 2022)",
#                        7,494 samples, Foundation Medicine platform (not IMPACT)
#   sarcoma_mskcc_2022 = "Sarcoma (MSK, Nat Commun. 2022)",
#                        2,138 samples, MSK-IMPACT
# Both are kept.

# -----------------------------------------------------------------------
# Study-level analyte overrides (step 2)
# -----------------------------------------------------------------------
# The cBioPortal `sampleType` field returned by /studies/{id}/samples is NOT a
# usable signal: it is the literal string "Primary Solid Tumor" for 100% of
# samples in 100% of these 28 studies, including the blood and ctDNA cohorts.
# Verified against the live API on 2026-08-13. Classification therefore runs off
# the study's own sample-level clinical attributes (SAMPLE_CLASS, SPECIMEN_TYPE,
# SAMPLE_TYPE).
#
# Five studies publish none of those attributes at all, so the analyte type is
# only recoverable as a study-level fact from the study description. Those facts
# are recorded here verbatim with their evidence.
STUDY_LEVEL_ANALYTE = {
    "msk_ch_2020": (
        "blood_normal",
        (
            'desc: "Clonal hematopoiesis mutations identified in blood samples from'
            ' 24,146 patients whose tumor-blood pairs were analyzed using MSK-IMPACT."'
        ),
    ),
    "msk_ch_2023": (
        "blood_normal",
        (
            'desc: "Targeted sequencing of 47,532 patient samples ... and their matched'
            ' normals to identify clonal hematopoiesis mutations using MSK-IMPACT."'
        ),
    ),
    "msk_ctdna_vte_2024": (
        "cfdna_ctdna",
        (
            'desc: "Targeted sequencing of 5,567 cancer patient ctDNA samples via'
            ' MSK-ACCESS." (all 5,567 samples sit on the ACCESS129 panel)'
        ),
    ),
    "mds_mskcc_2020": (
        "heme_marrow_blood",
        (
            'name: "Myelodysplastic (MSK, 2020)" - myeloid neoplasm, so the malignant'
            " material is marrow/blood rather than a solid-tumor biopsy."
            " JUDGMENT CALL: see README."
        ),
    ),
    "sarcoma_msk_2022": (
        "tumor_unspecified",
        (
            'desc: "Targeted sequencing of 7,494 soft tissue and bone sarcoma samples'
            ' using the Foundation Medicine platform." Tumor tissue, but the study'
            " publishes no per-sample primary-vs-metastatic breakdown."
        ),
    ),
}

# -----------------------------------------------------------------------
# Which classified categories count as "tumor biopsy" for steps 3-5
# -----------------------------------------------------------------------
# The request says "Only primary and metastatic tumors should be included."
# `tumor_recurrence` (SAMPLE_TYPE "Local Recurrence"/"Recurrence") and
# `tumor_unspecified` (SAMPLE_CLASS=Tumor but SAMPLE_TYPE missing/"Unknown")
# are direct patient tumor biopsies too, so they are included by default.
# Drop them from this set for the strictest reading.
TUMOR_BIOPSY_CATEGORIES = {
    "tumor_primary",
    "tumor_metastasis",
    "tumor_recurrence",
    "tumor_unspecified",
}

# -----------------------------------------------------------------------
# cBioPortal instance
# -----------------------------------------------------------------------
BASE_URL = "https://www.cbioportal.org/api"

# -----------------------------------------------------------------------
# Analysis parameters
# -----------------------------------------------------------------------
# Step 3: exclude studies with fewer than this many *patients* who have at
# least one qualifying tumor-biopsy sample (primary or metastatic tumor,
# sequenced - i.e. has mutation data).
MIN_TUMOR_PATIENTS = 1000

# Sample-level clinical attributes we try to pull for every study (not all
# studies will have all of these - the download step records which ones
# actually exist per study).
CLINICAL_ATTRS_OF_INTEREST = [
    "SAMPLE_TYPE",
    "SPECIMEN_TYPE",
    "SAMPLE_CLASS",
    "SPECIMEN_PRESERVATION_TYPE",
    "SOMATIC_STATUS",
    "GENE_PANEL",
    "ONCOTREE_CODE",
    "CANCER_TYPE",
    "SAMPLE_COLLECTION_SOURCE",
]

# -----------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent

# Raw per-study downloads: ~131 MB for the 28 studies, so this is gitignored
# and never committed. Set CBIO_METADATA_DIR to keep it outside the repo
# entirely (e.g. on scratch), otherwise it lands beside this note.
METADATA_DIR = Path(os.environ.get("CBIO_METADATA_DIR", PROJECT_ROOT / "metadata"))

# Final tables / matrix. The three small summary tables here ARE committed;
# master_sample_table.csv (25 MB) is gitignored - regenerate it with
# `python -m cbio.classify_and_build_matrix`.
OUTPUT_DIR = Path(os.environ.get("CBIO_OUTPUT_DIR", PROJECT_ROOT / "output"))
