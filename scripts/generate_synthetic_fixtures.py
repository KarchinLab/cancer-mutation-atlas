#!/usr/bin/env python3
"""Generate fully synthetic Snakemake integration-test fixtures.

Unlike the old subsampling approach, this script fabricates everything from
scratch using public genomic coordinates (well-known cancer hotspot sites in
EGFR, TP53, and KRAS).  No real patient data is read or embedded.

The committed fixture files under test_data/snakemake/ are the OUTPUT of
running this script with --tools-dir pointing at a bootstrapped tools
directory (liftOver binary + chain file + hg38.fa).  The ref alleles embedded
in the committed files are real (looked up from hg38.fa), so the workflow's
ref-validation step produces deterministic output.

Usage
-----
    # First time: generate and commit fixtures (needs liftOver + hg38.fa)
    uv run python scripts/generate_synthetic_fixtures.py \\
        --tools-dir /path/to/test_base/tools \\
        --out test_data/snakemake

    # Verify fixtures are still valid (same flag, won't overwrite if matches)
    uv run python scripts/generate_synthetic_fixtures.py \\
        --tools-dir /path/to/test_base/tools \\
        --out test_data/snakemake --verify

Run integration tests with:
    BASE_DIR=/path/to/test_base pytest -m snakemake_integration

TOOLS_DIR must contain:
    liftOver                        (UCSC liftOver binary)
    hg19ToHg38.over.chain.gz        (chain file)
    hg38.fa + hg38.fa.fai           (reference genome, indexed by samtools)

Data design
-----------
GENIE — 5 samples, 2 panels, hg19 input (exercising liftover):

  Panel SYNPANEL_A  chr7:55,086,725–55,275,031  (~188 kb, EGFR gene body)
    Samples: SYN_GENIE_0001 (LUAD), SYN_GENIE_0002 (LUAD), SYN_GENIE_0003 (SKCM)
    Coverage > 100 kb → TMB is computable for these samples.

  Panel SYNPANEL_B  chr17:7,571,720–7,590,868  (~19 kb, TP53)
               +   chr12:25,357,723–25,403,870  (~46 kb, KRAS)
    Samples: SYN_GENIE_0004 (COAD), SYN_GENIE_0005 (blank oncotree)
    Coverage ~65 kb < 100 kb → samples_below_min_tmb_coverage triggered.

  Mutations in MAF (hg19) designed to exercise every attrition counter:
    ┌──────────────────┬────────────┬───────────────────────────────────────────┐
    │ Sample           │ Position   │ Purpose                                   │
    ├──────────────────┼────────────┼───────────────────────────────────────────┤
    │ SYN_GENIE_0001   │ EGFR_1     │ covered → appears in atlas                │
    │ SYN_GENIE_0002   │ EGFR_2     │ covered → appears in atlas                │
    │ SYN_GENIE_0003   │ EGFR_1     │ same hotspot, different sample            │
    │ SYN_GENIE_0004   │ TP53_1     │ covered in Panel B                        │
    │ SYN_GENIE_0005   │ KRAS_1     │ covered in Panel B (blank oncotree)       │
    │ SYN_GENIE_0001   │ CHR2_OUT   │ outside any panel → uncovered_unique_vars │
    │ SYN_GHOST_0001   │ EGFR_2     │ not in clinical → unknown_samples_in_muts │
    │ SYN_GENIE_0002   │ EGFR_3     │ alt_depth > total_depth → bad_read_data   │
    │ SYN_GENIE_0001   │ chr7 polyA │ MAF '-' insertion → anchored + normalized │
    │ SYN_GENIE_0003   │ chr7 polyA │ MAF '-' deletion  → anchored + normalized │
    └──────────────────┴────────────┴───────────────────────────────────────────┘

REBC — 2 samples, one VCF per case (hg38 native, WGS coverage):
    SYN-REBC-0001: 5 variants, 3 pass all filters, 1 dropped_filter, 1 dropped_normal_gt
    SYN-REBC-0002: 5 variants, 5 pass filters, 1 of those dropped_low_ad
    Net: 7 covered variants from REBC in the atlas.

TCGA -- 3 cases / 4 tumour samples, 4 aliquot MAFs (hg38 native, WXS ensemble
masked MAFs):
    TCGA-AA-0001 (COAD, agilent_v2): TWO tumour samples, so the one case whose
        sample and patient ids differ -- a Primary Tumor MAF (chr7 EGFR,
        barcode ...-01A) and a Metastatic MAF (chr10 PTEN, barcode ...-06A).
        Each keeps its own sample id through prep; collation unions them into
        the single patient TCGA-AA-0001 and counts each variant once.
    TCGA-BB-0002 (GB, vcrome):         single Primary Tumor MAF (chr17 TP53).
    TCGA-CC-0003 (LUAD, intersection): single Primary Tumor MAF (chr3 CTNNB1).
    Precomputed (bypass network, mirroring REBC): metadata.TCGA.txt + dropped
        (GDC API + oncotree), capture_kits.TCGA.csv (GDC BAM query), and the
        per-panel capture_kits/<panel>.bed (download + liftover).
        tcga_coverage / tcga_samples / tcga_mutations run for real.
    Net: 4 covered variants from TCGA in the atlas, over 3 patient units (both
    of TCGA-AA-0001's samples contribute, provided its design covers both loci).

FM — 3 cases, one aggregated MAF per case (hg38 native mutations; coverage
     reconstructed from synthetic GENIE-style panel disclosures + liftover):
    SYN-FM-0001 (LUAD): 4 rows —
      - a MAF '-'-encoded insertion at the exact poly-A locus GENIE's
        fixture already proves anchors + left-normalizes correctly
        (chr7:55,035,524-55,035,532, written directly in hg38 since FM
        mutations need no liftover) -> kept
      - a plain SNV reusing REBC case 1's validated chr9:107,545,380 ref (A) -> kept
      - a NonExonic-flagged SNV (chr13:32,953,886) -> kept (NonExonic alone
        is a positional annotation, not a germline flag)
      - a gdc_pon-flagged SNV (chr15:89,857,671) -> dropped by fm_mutations
        (FM's own germline/PoN assessment is now trusted at prep time)
    SYN-FM-0002 (BRCNOS): 3 rows —
      - 1 unique row (chr11:534,287, reusing REBC case 2's validated ref G),
        written twice (exact duplicate) -> exercises variants_deduped /
        duplicate_variant_in_maf; 1 unique row survives
      - a common_in_gnomAD-flagged SNV (chr5:1,295,184, GDC_FILTER combined
        as 'NonExonic;common_in_gnomAD' to exercise ';'-split parsing) -> dropped
    SYN-FM-0003 (KIDNEY): metadata only — an 'Annotated Somatic Mutation'
        row with no matching 'Aggregated Somatic Mutation' file, so it's
        dropped by fm_samples/fm_mutations (no_aggregated_maf counter).
    Net: 4 unique variants survive into FM's mutations.tsv (indel + SNV1 +
    NonExonic SNV from case 1, deduped SNV2 from case 2).
    Coverage: 9 synthetic genie_combined.bed rows across 3 institutions
    (DUKE/VICC/WAKE) x 3 FMI panel generations (T5A/T7/DX1), all sub-windows
    of the same EGFR gene body GENIE's own panel already uses. Each
    generation's regions union to a shared core at chr7:55,150,000-55,170,000
    (hg19) plus generation-only regions that the final 3-way intersection
    correctly excludes — see FM_PANEL_INTERVALS below for the exact layout.
"""

from __future__ import annotations

import argparse
import gzip
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import TypedDict

# ---------------------------------------------------------------------------
# Genomic constants — hg19 coordinates at well-characterised cancer hotspots
# ---------------------------------------------------------------------------

# Each entry: (chrom_hg19, pos_hg19_1based, hg19_ref, synthetic_alt, description)
# hg19_ref values are verified against hg19 reference; hg38_ref is looked up at
# runtime from the post-liftover position.
# Coordinates and alleles confirmed from COSMIC / ClinVar / cBioPortal.

EGFR_1 = dict(chrom="chr7", pos=55_259_515, ref_hg19="T", alt="G",
               note="EGFR L858R (hg19)")
EGFR_2 = dict(chrom="chr7", pos=55_249_071, ref_hg19="C", alt="T",
               note="EGFR T790M (hg19)")
EGFR_3 = dict(chrom="chr7", pos=55_249_071, ref_hg19="C", alt="G",
               note="EGFR T790M site, alt allele (for bad-read-data row)")
TP53_1 = dict(chrom="chr17", pos=7_578_406, ref_hg19="C", alt="T",
               note="TP53 R175H (hg19, minus-strand gene: genomic C>T)")
KRAS_1 = dict(chrom="chr12", pos=25_398_284, ref_hg19="C", alt="T",
               note="KRAS G12D (hg19, minus-strand gene: genomic C>T)")
# Outside-panel position (chr2, far from any panel)
CHR2_OUT = dict(chrom="chr2", pos=198_266_834, ref_hg19="T", alt="A",
                note="Outside all panels; tests uncovered_unique_variants")

# Panel coverage regions (hg19, 1-based closed, i.e. genie_combined.bed format)
PANEL_A_INTERVALS = [
    # EGFR full gene body — ~188 kb → TMB computable (> 100 kb)
    dict(chrom="7", start=55_086_725, end=55_275_031, panel="SYNPANEL_A"),
]
PANEL_B_INTERVALS = [
    # TP53 full gene body — ~19 kb
    dict(chrom="17", start=7_571_720, end=7_590_868, panel="SYNPANEL_B"),
    # KRAS full gene body — ~46 kb
    # Total Panel B: ~65 kb < 100 kb → samples_below_min_tmb_coverage
    dict(chrom="12", start=25_357_723, end=25_403_870, panel="SYNPANEL_B"),
]

# REBC VCF data: hg38 positions.
# Each entry: (chrom, pos_1based, ref, alt, filter, normal_gt, tumor_ad_ref, tumor_ad_alt)
# Ref alleles at round-number positions in well-sequenced chromosomal regions
# are set to 'A' here as a safe placeholder; the script will verify/update
# them from hg38.fa when --tools-dir is supplied.
REBC_CASE1_VARIANTS = [
    # (chrom, pos_hg38, placeholder_ref, alt, filter, normal_gt_alleles, normal_ref_ad, tumor_ref_ad, tumor_alt_ad)
    # 3 variants that pass all filters → in atlas
    ("chr1",  115_258_748, "A", "T", "PASS", "0/0", 30, 10, 25),  # well-known chr1 pos
    ("chr3",   41_266_086, "C", "A", "PASS", "0/0", 20,  8, 12),
    # 1 dropped_filter
    ("chr5",   1_295_184, "G", "A", "germline", "0/0", 15,  5,  8),
    # 1 dropped_normal_gt
    ("chr7",   55_191_822, "T", "G", "PASS", "0/1",  5,  5,  8),  # EGFR L858R hg38
    # 1 extra that passes (total 3 passing from case 1)
    ("chr9",   107_545_380, "A", "G", "PASS", "0/0", 18,  6, 15),
]
REBC_CASE2_VARIANTS = [
    # 4 that pass all filters → in atlas
    ("chr11",   534_287, "C", "T", "PASS", "0/0", 22, 10, 18),
    ("chr13",  32_953_886, "A", "G", "PASS", "0/0", 25, 12, 22),
    ("chr15",  89_857_671, "G", "T", "PASS", "0/0", 18,  8, 15),  # real ref=C; alt=T
    ("chr17",   7_674_232, "G", "A", "PASS", "0/0", 20,  9,  9),  # TP53 R175H hg38
    # 1 dropped_low_ad (alt_depth=3 < min_tumor_ad=5)
    ("chr19",  10_974_456, "C", "C", "PASS", "0/0", 20, 17,  3),  # real ref=T; alt=C
]

# Synthetic deterministic UUIDs for REBC file IDs
_REBC_UUID1 = "a1b2c3d4-e5f6-7890-abcd-ef1234567890"
_REBC_UUID2 = "b2c3d4e5-f6a7-8901-bcde-f12345678901"

# ---------------------------------------------------------------------------
# TCGA fixture data -- hg38 native (WXS ensemble masked MAFs, no liftover)
# ---------------------------------------------------------------------------
# TCGA is the most involved study to fixture because of two extra mechanisms
# REBC/FM don't have (see workflow/rules/TCGA.smk):
#
#   1. Sample vs patient identity (tcga_samples / tcga_mutations): GDC may have
#      several aliquot MAFs per case, from more than one tumour sample.  Rows are
#      keyed by tumor_sample_barcode and the case is recorded as the patient, so
#      collation is what unions them.  Case TCGA-AA-0001 has TWO MAFs (a Primary
#      Tumor and a Metastatic sample) with a different variant in each; both
#      reach mutations.tsv, under different sample ids and one patient.
#
#   2. Capture-kit -> coverage-design assignment.  Normally tcga_capture_kits
#      queries GDC BAM read-group metadata and tcga_capture_kit_beds downloads
#      Broad's target BEDs from OpenPBTA (+ lifts them) at run time.
#      Both are bypassed here exactly as REBC bypasses its live UCSC coverage
#      call: capture_kits.TCGA.csv and the assembled per-design BEDs under
#      prepared/TCGA/capture_kits/ are precomputed and committed, so tcga_coverage
#      and tcga_samples run for real against them (no network).  OncoTree codes
#      are likewise baked into the precomputed metadata.TCGA.txt (bypassing the
#      GDC API + cbioportal/oncotree_mapping resolution), same as REBC/FM.
#
# Positions are hg38 (TCGA has_liftover=False) and reuse loci already verified by
# the REBC/GENIE fixtures where possible; placeholder refs are overwritten from
# hg38.fa when --tools-dir is supplied (same path as REBC).
# Each variant entry: (chrom, pos_1based, placeholder_ref, alt).

# Case TCGA-AA-0001 (COAD, agilent_v2) -- TWO aliquot MAFs to exercise the merge.
_TCGA_AA_PRIMARY_VARIANTS = [
    ("chr7", 55_191_822, "T", "G"),    # EGFR L858R (hg38) -- Primary Tumor aliquot
]
_TCGA_AA_MET_VARIANTS = [
    ("chr10", 87_864_470, "A", "C"),   # PTEN region -- Metastatic aliquot (merged in)
]
# Case TCGA-BB-0002 (GB, vcrome) -- single Primary Tumor MAF.
_TCGA_BB_VARIANTS = [
    ("chr17", 7_674_232, "C", "A"),    # TP53 R175H (hg38) -- verified locus
]
# Case TCGA-CC-0003 (LUAD, intersection fallback) -- single Primary Tumor MAF.
_TCGA_CC_VARIANTS = [
    ("chr3", 41_266_086, "G", "T"),    # CTNNB1 region (hg38) -- verified locus
]

class _TcgaFile(TypedDict):
    """One synthetic TCGA aliquot MAF and the metadata row that describes it."""

    uuid: str
    file_name: str
    submitter_id: str
    barcode: str
    sample_type: str
    project_id: str
    disease_type: str
    primary_site: str
    primary_diagnosis: str
    tissue: str
    oncotree: str
    variants: list[tuple[str, int, str, str]]


# Synthetic deterministic UUIDs for the four TCGA MAF files.
_TCGA_UUID_AA_PRIMARY = "c3d4e5f6-a7b8-9012-cdef-123456789abc"
_TCGA_UUID_AA_MET = "d4e5f6a7-b8c9-0123-def0-23456789abcd"
_TCGA_UUID_BB = "e5f6a7b8-c9d0-1234-ef01-3456789abcde"
_TCGA_UUID_CC = "f6a7b8c9-d0e1-2345-f012-456789abcdef"

# One record per aliquot MAF file.  `barcode`/`sample_type` drive the
# multi-aliquot selection in tcga_mutations; the remaining fields populate the
# precomputed metadata.TCGA.txt (no commas anywhere -- it is a plain CSV).
_TCGA_FILES: list[_TcgaFile] = [
    {"uuid": _TCGA_UUID_AA_PRIMARY,
     "file_name": "TCGA-AA-0001.primary.wxs.aliquot_ensemble_masked.maf.gz",
     "submitter_id": "TCGA-AA-0001",
     "barcode": "TCGA-AA-0001-01A-01D-A000-10", "sample_type": "Primary Tumor",
     "project_id": "TCGA-COAD", "disease_type": "Colon Adenocarcinoma",
     "primary_site": "Colon", "primary_diagnosis": "Adenocarcinoma NOS",
     "tissue": "Colon NOS", "oncotree": "COAD",
     "variants": _TCGA_AA_PRIMARY_VARIANTS},
    {"uuid": _TCGA_UUID_AA_MET,
     "file_name": "TCGA-AA-0001.metastatic.wxs.aliquot_ensemble_masked.maf.gz",
     "submitter_id": "TCGA-AA-0001",
     "barcode": "TCGA-AA-0001-06A-01D-A000-10", "sample_type": "Metastatic",
     "project_id": "TCGA-COAD", "disease_type": "Colon Adenocarcinoma",
     "primary_site": "Colon", "primary_diagnosis": "Adenocarcinoma NOS",
     "tissue": "Colon NOS", "oncotree": "COAD",
     "variants": _TCGA_AA_MET_VARIANTS},
    {"uuid": _TCGA_UUID_BB,
     "file_name": "TCGA-BB-0002.primary.wxs.aliquot_ensemble_masked.maf.gz",
     "submitter_id": "TCGA-BB-0002",
     "barcode": "TCGA-BB-0002-01A-01D-A000-10", "sample_type": "Primary Tumor",
     "project_id": "TCGA-GBM", "disease_type": "Glioblastoma",
     "primary_site": "Brain", "primary_diagnosis": "Glioblastoma",
     "tissue": "Brain NOS", "oncotree": "GB",
     "variants": _TCGA_BB_VARIANTS},
    {"uuid": _TCGA_UUID_CC,
     "file_name": "TCGA-CC-0003.primary.wxs.aliquot_ensemble_masked.maf.gz",
     "submitter_id": "TCGA-CC-0003",
     "barcode": "TCGA-CC-0003-01A-01D-A000-10", "sample_type": "Primary Tumor",
     "project_id": "TCGA-LUAD", "disease_type": "Lung Adenocarcinoma",
     "primary_site": "Lung", "primary_diagnosis": "Adenocarcinoma NOS",
     "tissue": "Lung NOS", "oncotree": "LUAD",
     "variants": _TCGA_CC_VARIANTS},
]

# Capture-kit -> design assignment (precomputed capture_kits.TCGA.csv).  Bypasses
# the live GDC BAM read-group query in tcga_capture_kits.  kit_name is cosmetic
# here (the design is already resolved); kept comma-free for the plain CSV.
# (submitter_id, kit_name, kit_safe_name, design_source)
_TCGA_CAPTURE_KITS = [
    ("TCGA-AA-0001", "SureSelect Human All Exon 38 Mb v2", "agilent_v2", "kit_name"),
    ("TCGA-BB-0002", "VCRome", "vcrome", "kit_name"),
    # no resolvable kit -> intersection fallback
    ("TCGA-CC-0003", "", "intersection", "fallback"),
]

# Per-design hg38 coverage BEDs (BED3, 0-based half-open), precomputed to bypass
# the OpenPBTA downloads + liftover in tcga_capture_kit_beds.  Each design's
# single ~150 kb interval spans that design's case's variant locus and clears the
# 100 kb TMB-coverage floor, so the covered TCGA variants reach the atlas.
# design -> list of (chrom, start0, end)
_TCGA_DESIGN_BEDS = {
    "agilent_v2":   [("chr7", 55_150_000, 55_300_000)],   # covers EGFR chr7:55,191,822
    "vcrome":       [("chr17", 7_600_000, 7_750_000)],    # covers TP53 chr17:7,674,232
    "intersection": [("chr3", 41_200_000, 41_350_000)],   # covers CTNNB1 chr3:41,266,086
}

# ---------------------------------------------------------------------------
# FM (Foundation Medicine) constants
# ---------------------------------------------------------------------------

# hg38-native (FM mutations need no liftover). Both positions reuse loci
# already proven correct by the committed REBC/GENIE fixtures rather than
# resolving new ref alleles, so these fixtures don't need a --tools-dir run
# to be correct:
#   - chr9:107,545,380 ref=A is REBC case 1's 5th variant (see
#     REBC_CASE1_VARIANTS below) — confirmed in the committed VCF.
#   - chr11:534,287 ref=G is REBC case 2's 1st variant.
#   - chr7:55,035,524-55,035,532 (poly-A run, anchor C at 55,035,523) is
#     where GENIE's own hg19 MAF '-' insertion (chr7:55,103,225) lifts over to
#     — see _write_genie_maf. Writing it directly at the post-liftover hg38
#     position exercises the same anchor_maf_indel + left_normalize path
#     without needing a liftOver run for FM (its mutations are hg38-native).
FM_SNV_1 = dict(chrom="chr9", pos=107_545_380, ref="A", alt="C")
FM_SNV_2 = dict(chrom="chr11", pos=534_287, ref="G", alt="C")
FM_INDEL_INS = dict(chrom="chr7", pos=55_035_532, ref="-", alt="A")
# GDC_FILTER exercises: FM's own germline/PoN assessment is now trusted at
# prep time (fm_mutations), so these three rows exercise that path.
#   - NonExonic alone is a positional annotation, not a QC flag -> kept.
#   - gdc_pon / common_in_gnomAD (the latter combined with NonExonic, to
#     exercise ';'-delimited multi-flag parsing) -> dropped.
# Ref alleles reuse REBC case 2's already-validated chr13:32,953,886 (A) and
# chr15:89,857,671 (C), and REBC case 1's chr5:1,295,184 (G).
FM_SNV_NONEXONIC = dict(chrom="chr13", pos=32_953_886, ref="A", alt="T", gdc_filter="NonExonic")
FM_SNV_GDC_PON = dict(chrom="chr15", pos=89_857_671, ref="C", alt="A", gdc_filter="gdc_pon")
FM_SNV_COMMON_GNOMAD = dict(chrom="chr5", pos=1_295_184, ref="G", alt="T",
                             gdc_filter="NonExonic;common_in_gnomAD")

# Synthetic FMI panel-generation disclosures (hg19, 1-based closed — same
# genie_combined.bed format/convention as PANEL_A/B_INTERVALS), all
# sub-windows of the same chr7 EGFR gene body GENIE's own SYNPANEL_A already
# uses (55,086,725-55,275,031), so they're expected to liftover as reliably.
#
# Per generation, DUKE+VICC overlap/touch and merge into one contiguous
# block that fully covers the shared core (55,150,000-55,170,000); WAKE
# contributes a generation-only region elsewhere that the final 3-way
# intersection (fm_coverage_hg19) must exclude:
#
#   T5A union = [55,090,000-55,100,000] u [55,140,000-55,175,000]
#   T7  union = [55,145,000-55,180,000] u [55,200,000-55,210,000]
#   DX1 union = [55,150,000-55,170,000] u [55,220,000-55,230,000] u [55,240,000-55,250,000]
#   intersection(T5A, T7, DX1) == [55,150,000-55,170,000], 20,001bp
#   + default coverage_pad_bp=15 padding -> [55,149,985-55,170,015], 20,031bp
#   (the expected fm_coverage_hg19 output)
FM_PANEL_INTERVALS = [
    dict(chrom="7", start=55_140_000, end=55_160_000, panel="DUKE-F1-T5A"),
    dict(chrom="7", start=55_155_000, end=55_175_000, panel="VICC-01-T5A"),
    dict(chrom="7", start=55_090_000, end=55_100_000, panel="WAKE-CLINICAL-T5A"),
    dict(chrom="7", start=55_145_000, end=55_165_000, panel="DUKE-F1-T7"),
    dict(chrom="7", start=55_160_000, end=55_180_000, panel="VICC-01-T7"),
    dict(chrom="7", start=55_200_000, end=55_210_000, panel="WAKE-CLINICAL-T7"),
    dict(chrom="7", start=55_150_000, end=55_170_000, panel="DUKE-F1-DX1"),
    dict(chrom="7", start=55_220_000, end=55_230_000, panel="VICC-01-DX1"),
    dict(chrom="7", start=55_240_000, end=55_250_000, panel="WAKE-CLINICAL-DX1"),
]

_FM_UUID1 = "c3d4e5f6-a7b8-9012-cdef-123456789012"
_FM_UUID2 = "d4e5f6a7-b8c9-0123-defa-234567890123"
_FM_UUID3 = "e5f6a7b8-c9d0-1234-efab-345678901234"

# ---------------------------------------------------------------------------
# Ref allele lookup via liftOver + pyfaidx
# ---------------------------------------------------------------------------

def _liftover_positions(
    positions_hg19: list[tuple[str, int]],
    liftover_bin: Path,
    chain: Path,
) -> dict[tuple[str, int], tuple[str, int]]:
    """Lift a list of (chrom, pos_1based_hg19) to (chrom, pos_1based_hg38).

    Returns a dict mapping each input (chrom_hg19, pos_hg19) → (chrom_hg38, pos_hg38).
    Positions that fail to lift are absent from the result.
    """
    bed_lines = [f"{chrom}\t{pos-1}\t{pos}\t{chrom}:{pos}\n"
                 for chrom, pos in positions_hg19]
    with tempfile.TemporaryDirectory() as td:
        bed_in = Path(td) / "in.bed"
        bed_out = Path(td) / "out.bed"
        bed_unmapped = Path(td) / "unmapped.bed"
        bed_in.write_text("".join(bed_lines))
        subprocess.run(
            [str(liftover_bin), str(bed_in), str(chain), str(bed_out), str(bed_unmapped)],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        result: dict[tuple[str, int], tuple[str, int]] = {}
        for line in bed_out.read_text().splitlines():
            if not line.strip():
                continue
            chrom38, start0, _end, name = line.split("\t")
            orig_chrom, orig_pos_s = name.rsplit(":", 1)
            result[(orig_chrom, int(orig_pos_s))] = (chrom38, int(start0) + 1)
    return result


def _lookup_refs_hg38(
    positions_hg38: list[tuple[str, int]],
    fasta: Path,
) -> dict[tuple[str, int], str]:
    """Look up reference alleles at hg38 positions using pyfaidx."""
    try:
        from pyfaidx import Fasta
    except ImportError:
        print("WARNING: pyfaidx not available; skipping ref allele lookup.", file=sys.stderr)
        return {}

    fa = Fasta(str(fasta))
    result: dict[tuple[str, int], str] = {}
    for chrom, pos in positions_hg38:
        try:
            seq = fa[chrom][pos - 1 : pos]  # 0-based slice → 1 base
            result[(chrom, pos)] = str(seq).upper()
        except (KeyError, IndexError):
            pass
    return result


def _resolve_hg38_refs(
    site_dicts: list[dict],
    tools_dir: Path | None,
) -> dict[str, str]:
    """For each site dict, return a mapping site_key → hg38_ref_allele.

    If tools_dir is None or lookup fails, returns empty dict (callers fall
    back to the hg19_ref value as a best-effort placeholder).
    """
    if tools_dir is None:
        return {}

    liftover_bin = tools_dir / "liftOver"
    chain = tools_dir / "hg19ToHg38.over.chain.gz"
    fasta = tools_dir / "hg38.fa"
    if not (liftover_bin.exists() and chain.exists() and fasta.exists()):
        print(
            f"WARNING: tools missing in {tools_dir}; ref alleles will be hg19 values.",
            file=sys.stderr,
        )
        return {}

    positions_hg19 = [(s["chrom"], s["pos"]) for s in site_dicts]
    liftmap = _liftover_positions(positions_hg19, liftover_bin, chain)

    positions_hg38 = [liftmap[(s["chrom"], s["pos"])]
                      for s in site_dicts
                      if (s["chrom"], s["pos"]) in liftmap]
    refs_hg38 = _lookup_refs_hg38(positions_hg38, fasta)

    result: dict[str, str] = {}
    for s in site_dicts:
        key_hg19 = (s["chrom"], s["pos"])
        if key_hg19 in liftmap:
            key_hg38 = liftmap[key_hg19]
            if key_hg38 in refs_hg38:
                result[s["note"]] = refs_hg38[key_hg38]
    return result


def _resolve_rebc_refs(
    case_variants: list[tuple],
    tools_dir: Path | None,
) -> dict[tuple[str, int], str]:
    """Look up hg38 ref alleles for REBC variants (already in hg38)."""
    if tools_dir is None:
        return {}
    fasta = tools_dir / "hg38.fa"
    if not fasta.exists():
        return {}
    positions = [(row[0], row[1]) for row in case_variants]
    return _lookup_refs_hg38(positions, fasta)


# ---------------------------------------------------------------------------
# GENIE file writers
# ---------------------------------------------------------------------------

def _write_genie_clinical(out_dir: Path) -> None:
    """Write data_clinical_sample.txt (GENIE format with # comment header)."""
    out = out_dir / "data" / "AACR_genie" / "v20" / "data_clinical_sample.txt"
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "# SAMPLE_ID: unique sample identifier\n",
        "# ONCOTREE_CODE: OncoTree cancer type code (blank = missing)\n",
        "# SEQ_ASSAY_ID: sequencing panel identifier\n",
        "SAMPLE_ID\tONCOTREE_CODE\tSEQ_ASSAY_ID\tPATIENT_ID\n",
        # Panel A samples (EGFR gene body, ~188 kb → TMB computable)
        "SYN_GENIE_0001\tLUAD\tSYNPANEL_A\tSYN_PATIENT_0001\n",
        "SYN_GENIE_0002\tLUAD\tSYNPANEL_A\tSYN_PATIENT_0002\n",
        "SYN_GENIE_0003\tSKCM\tSYNPANEL_A\tSYN_PATIENT_0003\n",
        # Panel B samples (TP53 + KRAS, ~65 kb → below TMB threshold)
        "SYN_GENIE_0004\tCOAD\tSYNPANEL_B\tSYN_PATIENT_0004\n",
        # Blank oncotree → exercises samples_missing_oncotree
        "SYN_GENIE_0005\t\tSYNPANEL_B\tSYN_PATIENT_0005\n",
    ]
    out.write_text("".join(lines))
    print(f"  GENIE clinical  → {out}")


def _write_genie_maf(
    out_dir: Path,
    hg38_refs: dict[str, str],
) -> None:
    """Write data_mutations_extended.txt (minimal MAF, hg19 coords)."""
    out = out_dir / "data" / "AACR_genie" / "v20" / "data_mutations_extended.txt"
    out.parent.mkdir(parents=True, exist_ok=True)

    # Use hg19 ref for MAF (the workflow lifts over coords and then validates
    # ref against hg38; we deliberately use hg19 ref in the MAF so that the
    # liftover + RC-fix path is exercised when hg38_refs are unavailable).
    # When hg38_refs ARE available we still write hg19 ref in the MAF input,
    # because that is what GENIE actually provides; the pipeline is expected to
    # handle any ref mismatch via RC-fix.  Hence `hg38_refs` goes unread here —
    # the parameter is kept so this writer matches the other _write_* helpers.
    def hg19_ref(site: dict) -> str:
        return site["ref_hg19"]

    rows = [
        ("Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele\t"
         "Tumor_Seq_Allele2\tTumor_Sample_Barcode\tt_alt_count\tt_depth\n"),
        # Covered in Panel A → appear in atlas
        (f"EGFR\t7\t{EGFR_1['pos']}\t{hg19_ref(EGFR_1)}\t{EGFR_1['alt']}\t"
         f"SYN_GENIE_0001\t20\t100\n"),
        (f"EGFR\t7\t{EGFR_2['pos']}\t{hg19_ref(EGFR_2)}\t{EGFR_2['alt']}\t"
         f"SYN_GENIE_0002\t15\t80\n"),
        # Same hotspot as EGFR_1, different sample
        (f"EGFR\t7\t{EGFR_1['pos']}\t{hg19_ref(EGFR_1)}\t{EGFR_1['alt']}\t"
         f"SYN_GENIE_0003\t10\t50\n"),
        # Covered in Panel B
        (f"TP53\t17\t{TP53_1['pos']}\t{hg19_ref(TP53_1)}\t{TP53_1['alt']}\t"
         f"SYN_GENIE_0004\t8\t40\n"),
        # Covered in Panel B; sample has blank oncotree
        (f"KRAS\t12\t{KRAS_1['pos']}\t{hg19_ref(KRAS_1)}\t{KRAS_1['alt']}\t"
         f"SYN_GENIE_0005\t5\t30\n"),
        # Outside all panels → uncovered_unique_variants at collation
        (f"UNKNOWN\t2\t{CHR2_OUT['pos']}\t{hg19_ref(CHR2_OUT)}\t{CHR2_OUT['alt']}\t"
         f"SYN_GENIE_0001\t5\t20\n"),
        # Ghost sample (not in clinical file) → unknown_samples_in_mutations
        (f"EGFR\t7\t{EGFR_2['pos']}\t{hg19_ref(EGFR_2)}\t{EGFR_2['alt']}\t"
         f"SYN_GHOST_0001\t3\t10\n"),
        # Bad read data: alt_depth (50) > total_depth (30) → mutations_with_bad_read_data
        (f"EGFR\t7\t{EGFR_3['pos']}\t{hg19_ref(EGFR_3)}\t{EGFR_3['alt']}\t"
         f"SYN_GENIE_0002\t50\t30\n"),
        # MAF '-'-encoded indels in the verified poly-A run.  hg19 chr7:55103225
        # liftOvers to hg38 chr7:55035532, the last base of an 8-A run
        # (hg38 55035524-55035532 = A, preceded by C at 55035523).  These rows
        # are written in GDC MAF encoding (a literal '-' on the inserted/deleted
        # side) so that the validate-refs anchoring step (anchor_maf_indel) is
        # exercised end-to-end.  Both anchor against hg38 and then left-normalize
        # back to the C anchor at 55035523.
        #   insertion: ref='-', alt='A'  →  55035523 C>CA   (covered, Panel A)
        "EGFR\t7\t55103225\t-\tA\tSYN_GENIE_0001\t10\t50\n",
        #   deletion:  ref='A', alt='-'  →  55035523 CA>C   (covered, Panel A)
        "EGFR\t7\t55103225\tA\t-\tSYN_GENIE_0003\t12\t60\n",
    ]
    out.write_text("".join(rows))
    print(f"  GENIE MAF       → {out}")


def _write_genie_coverage(out_dir: Path) -> None:
    """Write genie_combined.bed (GENIE coverage panel format, hg19 1-based).

    Also carries the synthetic FM_PANEL_INTERVALS rows — fm_coverage_hg19
    reads this same file for its FoundationOne-derived SEQ_ASSAY_IDs, exactly
    like the real data/AACR_genie/v20/genie_combined.bed bundles panels from
    many institutions (including the ones FM's coverage design is built
    from) in one file."""
    out = out_dir / "data" / "AACR_genie" / "v20" / "genie_combined.bed"
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = ["Chromosome\tStart_Position\tEnd_Position\tSEQ_ASSAY_ID\tincludeInPanel\n"]
    for ivl in PANEL_A_INTERVALS + PANEL_B_INTERVALS + FM_PANEL_INTERVALS:
        rows.append(
            f"{ivl['chrom']}\t{ivl['start']}\t{ivl['end']}\t{ivl['panel']}\ttrue\n"
        )
    out.write_text("".join(rows))
    print(f"  GENIE coverage  → {out}  ({len(FM_PANEL_INTERVALS)} FM panel rows included)")


# ---------------------------------------------------------------------------
# REBC file writers
# ---------------------------------------------------------------------------

def _build_vcf(
    tumor_id: str,
    normal_id: str,
    variants: list[tuple],
    ref_overrides: dict[tuple[str, int], str],
) -> str:
    """Build a MuTect2-style VCF string.

    variants: list of (chrom, pos_1based, placeholder_ref, alt, filter,
                       normal_gt, normal_ref_ad, tumor_ref_ad, tumor_alt_ad)
    """
    lines = [
        "##fileformat=VCFv4.2",
        f"##tumor_sample={tumor_id}",
        f"##normal_sample={normal_id}",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FILTER=<ID=germline,Description="Evidence indicates this site is germline, not somatic">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for ref and alt alleles">',
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{normal_id}\t{tumor_id}",
    ]
    for chrom, pos, placeholder_ref, alt, filt, normal_gt, norm_ref_ad, tum_ref_ad, tum_alt_ad in variants:
        actual_ref = ref_overrides.get((chrom, pos), placeholder_ref)
        normal_ad = f"{norm_ref_ad},0"
        tumor_ad = f"{tum_ref_ad},{tum_alt_ad}"
        lines.append(
            f"{chrom}\t{pos}\t.\t{actual_ref}\t{alt}\t.\t{filt}\t.\t"
            f"GT:AD\t{normal_gt}:{normal_ad}\t0/1:{tumor_ad}"
        )
    return "\n".join(lines) + "\n"


def _write_vcf_gz(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as f:
        f.write(content)


def _write_rebc_vcfs(
    out_dir: Path,
    rebc1_refs: dict[tuple[str, int], str],
    rebc2_refs: dict[tuple[str, int], str],
) -> tuple[str, str, str, str]:
    """Write two synthetic MuTect2 VCFs and return (uuid1, fname1, uuid2, fname2)."""
    rebc_data_dir = out_dir / "data" / "REBC"

    # Case 1
    vcf1_content = _build_vcf(
        tumor_id="SYN-REBC-0001",
        normal_id="SYN_NORMAL_0001",
        variants=REBC_CASE1_VARIANTS,
        ref_overrides=rebc1_refs,
    )
    fname1 = "SYN_REBC_0001.mutect2.vcf.gz"
    vcf1_path = rebc_data_dir / _REBC_UUID1 / fname1
    _write_vcf_gz(vcf1_path, vcf1_content)
    print(f"  REBC VCF 1      → {vcf1_path}")

    # Case 2
    vcf2_content = _build_vcf(
        tumor_id="SYN-REBC-0002",
        normal_id="SYN_NORMAL_0002",
        variants=REBC_CASE2_VARIANTS,
        ref_overrides=rebc2_refs,
    )
    fname2 = "SYN_REBC_0002.mutect2.vcf.gz"
    vcf2_path = rebc_data_dir / _REBC_UUID2 / fname2
    _write_vcf_gz(vcf2_path, vcf2_content)
    print(f"  REBC VCF 2      → {vcf2_path}")

    return _REBC_UUID1, fname1, _REBC_UUID2, fname2


def _write_rebc_manifest(
    out_dir: Path,
    uuid1: str, fname1: str,
    uuid2: str, fname2: str,
) -> None:
    manifests_dir = out_dir / "Manifests"
    manifests_dir.mkdir(parents=True, exist_ok=True)
    path = manifests_dir / "gdc_manifest.REBC.txt"
    path.write_text(
        "id\tfilename\tmd5\tsize\tstate\n"
        f"{uuid1}\t{fname1}\t{'0'*32}\t0\treleased\n"
        f"{uuid2}\t{fname2}\t{'0'*32}\t0\treleased\n"
    )
    print(f"  REBC manifest   → {path}")


def _write_rebc_metadata(
    out_dir: Path,
    uuid1: str, fname1: str,
    uuid2: str, fname2: str,
) -> None:
    """Write pre-computed metadata.REBC.txt, bypassing the GDC API at test time.

    Column order is significant: the Snakemake awk rule expects
    col3=workflow_type and col4=data_type (1-based, comma-separated).

    Files go into precomputed/ rather than prepared/ so they are not caught
    by the .gitignore rule that excludes the Snakemake output directory.
    The test runner copies precomputed/ → prepared/ before invoking Snakemake.
    """
    metadata_dir = out_dir / "precomputed" / "metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)
    path = metadata_dir / "metadata.REBC.txt"
    # tumor_sample_barcode is appended, not inserted: the awk rule keys on
    # col3/col4 by position.  rebc_samples and rebc_mutations both build the CMA
    # sample id from it (artifact_filter.gdc_sample_ids), so it must be present.
    path.write_text(
        "submitter_id,file_id,workflow_type,data_type,oncotree_code,"
        "case_id,primary_diagnosis,tissue_or_organ_of_origin,file_name,"
        "tumor_sample_barcode,tumor_sample_type\n"
        f"SYN-REBC-0001,{uuid1},GATK4 MuTect2,Raw Simple Somatic Mutation,"
        f'THPA,SYNTHETIC,"Papillary adenocarcinoma, NOS",Thyroid gland,{fname1},'
        f"SYN-REBC-0001-01A,Primary Tumor\n"
        f"SYN-REBC-0002,{uuid2},GATK4 MuTect2,Raw Simple Somatic Mutation,"
        f'THPA,SYNTHETIC,"Papillary adenocarcinoma, NOS",Thyroid gland,{fname2},'
        f"SYN-REBC-0002-01A,Primary Tumor\n"
    )
    print(f"  REBC metadata   → {path}")

    # Also write the companion dropped.REBC.csv that the rebc_metadata Snakemake
    # rule would normally produce alongside metadata.REBC.txt.  Pre-populating
    # both outputs of that rule prevents Snakemake from re-running the GDC API
    # call at test time.
    dropped_path = metadata_dir / "dropped.REBC.csv"
    dropped_path.write_text(
        "submitter_id,file_id,reason\n"  # empty — no cases were dropped
    )
    print(f"  REBC dropped    → {dropped_path}")


# hg38 chromosome sizes (autosomes + X + Y).  Used to write a simplified WGS
# coverage BED that avoids the live UCSC download the real rebc_coverage rule
# performs.  Values from UCSC hg38.chrom.sizes as of GRCh38/hg38 (Dec 2013).
_HG38_CHROM_SIZES = {
    "chr1": 248_956_422, "chr2": 242_193_529, "chr3": 198_295_559,
    "chr4": 190_214_555, "chr5": 181_538_259, "chr6": 170_805_979,
    "chr7": 159_345_973, "chr8": 145_138_636, "chr9": 138_394_717,
    "chr10": 133_797_422, "chr11": 135_086_622, "chr12": 133_275_309,
    "chr13": 114_364_328, "chr14": 107_043_718, "chr15": 101_991_189,
    "chr16": 90_338_345, "chr17": 83_257_441, "chr18": 80_373_285,
    "chr19": 58_617_616, "chr20": 64_444_167, "chr21": 46_709_983,
    "chr22": 50_818_468, "chrX": 156_040_895, "chrY": 57_227_415,
}


def _chrom_sort_key(c: str) -> tuple[int, int, str]:
    n = c[3:]
    return (0, int(n), "") if n.isdigit() else (1, 0, n)


def _write_rebc_coverage(out_dir: Path) -> None:
    """Write a simplified WGS coverage BED (whole chromosomes, no gap subtraction).

    Pre-populating this file prevents the rebc_coverage Snakemake rule from
    downloading UCSC chrom.sizes and gap.txt.gz at integration-test time.
    The simplification (no centromere/telomere gaps) is intentional — it gives
    predictable per-sample coverage_bp values for TMB assertions.
    """
    coverage_dir = out_dir / "precomputed" / "REBC"
    coverage_dir.mkdir(parents=True, exist_ok=True)
    path = coverage_dir / "coverage.bed"
    lines = []
    for chrom in sorted(_HG38_CHROM_SIZES, key=_chrom_sort_key):
        lines.append(f"{chrom}\t0\t{_HG38_CHROM_SIZES[chrom]}\n")
    path.write_text("".join(lines))
    total_bp = sum(_HG38_CHROM_SIZES.values())
    print(f"  REBC coverage   → {path}  ({total_bp:,} bp total)")


# ---------------------------------------------------------------------------
# TCGA file writers
# ---------------------------------------------------------------------------

def _resolve_tcga_refs(tools_dir: Path | None) -> dict[tuple[str, int], str]:
    """Look up hg38 ref alleles for every TCGA variant (already hg38, no liftover)."""
    if tools_dir is None:
        return {}
    fasta = tools_dir / "hg38.fa"
    if not fasta.exists():
        return {}
    positions = [
        (chrom, pos)
        for rec in _TCGA_FILES
        for (chrom, pos, _ref, _alt) in rec["variants"]
    ]
    return _lookup_refs_hg38(positions, fasta)


def _build_tcga_maf(rec: _TcgaFile, refs: dict[tuple[str, int], str]) -> str:
    """Build a minimal GDC-style ensemble masked MAF for one aliquot.

    Written in GDC conventions the tcga_mutations rule expects: a leading
    '#'-comment line (skipped via comment='#'), a tab-separated header, and
    chromosomes WITHOUT the 'chr' prefix (the rule re-adds it).  Only the six
    columns tcga_mutations reads are meaningful; the rest are realistic filler.
    """
    lines = [
        "#version gdc-1.0.0",
        "\t".join([
            "Hugo_Symbol", "Chromosome", "Start_Position", "Reference_Allele",
            "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "t_alt_count", "t_depth",
        ]),
    ]
    for chrom, pos, placeholder_ref, alt in rec["variants"]:
        ref = refs.get((chrom, pos), placeholder_ref)
        gdc_chrom = chrom.removeprefix("chr")
        lines.append("\t".join([
            "SYN", gdc_chrom, str(pos), ref, alt, rec["barcode"], "30", "100",
        ]))
    return "\n".join(lines) + "\n"


def _write_tcga_mafs(
    out_dir: Path,
    refs: dict[tuple[str, int], str],
) -> None:
    """Write the four synthetic TCGA aliquot MAFs under data/TCGA/<uuid>/<name>."""
    tcga_data_dir = out_dir / "data" / "TCGA"
    for rec in _TCGA_FILES:
        path = tcga_data_dir / rec["uuid"] / rec["file_name"]
        _write_vcf_gz(path, _build_tcga_maf(rec, refs))
        print(f"  TCGA MAF        -> {path}  ({rec['sample_type']})")


def _write_tcga_manifest(out_dir: Path) -> None:
    """Write gdc_manifest.TCGA.txt pointing at the four synthetic MAFs by UUID."""
    manifests_dir = out_dir / "Manifests"
    manifests_dir.mkdir(parents=True, exist_ok=True)
    path = manifests_dir / "gdc_manifest.TCGA.txt"
    rows = ["id\tfilename\tmd5\tsize\tstate\n"]
    for rec in _TCGA_FILES:
        rows.append(f"{rec['uuid']}\t{rec['file_name']}\t{'0'*32}\t0\treleased\n")
    path.write_text("".join(rows))
    print(f"  TCGA manifest   -> {path}")


# Columns produced by scripts/gdc-uuid-oncotree.py (metadata.TCGA.txt).  tcga
# rules read: submitter_id, file_id, file_name, tumor_sample_type,
# tumor_sample_barcode (tcga_mutations) and submitter_id, oncotree_code
# (tcga_samples); the rest are faithful filler so the precomputed file matches
# the real GDC-derived shape.
_TCGA_METADATA_COLUMNS = [
    "file_id", "file_name", "workflow_type", "data_type", "experimental_strategy",
    "access", "case_id", "submitter_id", "project_id", "disease_type",
    "primary_site", "primary_diagnosis", "tissue_or_organ_of_origin",
    "oncotree_code", "tumor_sample_barcode", "tumor_sample_type",
]


def _write_tcga_metadata(out_dir: Path) -> None:
    """Write precomputed metadata.TCGA.txt + dropped.TCGA.csv (bypass GDC API).

    These are the two outputs of the tcga_metadata rule.  Pre-populating both
    stops Snakemake from re-running the GDC files/cases API queries and the
    cbioportal/oncotree_mapping resolution at test time (same approach as REBC).
    """
    metadata_dir = out_dir / "precomputed" / "metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)

    rows = [",".join(_TCGA_METADATA_COLUMNS) + "\n"]
    for rec in _TCGA_FILES:
        values = {
            "file_id": rec["uuid"],
            "file_name": rec["file_name"],
            "workflow_type": "Aliquot Ensemble Somatic Variant Merging and Masking",
            "data_type": "Masked Somatic Mutation",
            "experimental_strategy": "WXS",
            "access": "open",
            "case_id": f"SYNTHETIC-{rec['submitter_id']}",
            "submitter_id": rec["submitter_id"],
            "project_id": rec["project_id"],
            "disease_type": rec["disease_type"],
            "primary_site": rec["primary_site"],
            "primary_diagnosis": rec["primary_diagnosis"],
            "tissue_or_organ_of_origin": rec["tissue"],
            "oncotree_code": rec["oncotree"],
            "tumor_sample_barcode": rec["barcode"],
            "tumor_sample_type": rec["sample_type"],
        }
        rows.append(",".join(values[c] for c in _TCGA_METADATA_COLUMNS) + "\n")
    path = metadata_dir / "metadata.TCGA.txt"
    path.write_text("".join(rows))
    print(f"  TCGA metadata   -> {path}")

    dropped_path = metadata_dir / "dropped.TCGA.csv"
    dropped_path.write_text(",".join([*_TCGA_METADATA_COLUMNS, "reason"]) + "\n")
    print(f"  TCGA dropped    -> {dropped_path}")


def _write_tcga_capture_kits(out_dir: Path) -> None:
    """Write precomputed capture_kits.TCGA.csv, capture_kits_by_maf.TCGA.csv and
    capture_kits_table.TCGA.tsv (bypass GDC BAM read-group query).

    Outputs of the tcga_capture_kits rule, plus capture_panels_by_maf.TCGA.csv
    (tcga_capture_panels), which bypasses the MC3 sample list.  tcga_coverage and
    tcga_samples read each MAF's panel from it and run for real.
    """
    metadata_dir = out_dir / "precomputed" / "metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)
    path = metadata_dir / "capture_kits.TCGA.csv"
    rows = ["submitter_id,kit_name,kit_target_region,kit_safe_name,design_source,n_designs_seen\n"]
    for submitter_id, kit_name, kit_safe_name, source in _TCGA_CAPTURE_KITS:
        rows.append(f"{submitter_id},{kit_name},,{kit_safe_name},{source},1\n")
    path.write_text("".join(rows))
    print(f"  TCGA kits       -> {path}")

    path = metadata_dir / "capture_kits_by_maf.TCGA.csv"
    design = {sid: d for sid, _, d, _ in _TCGA_CAPTURE_KITS}
    rows = ["file_id,submitter_id,bam_file_ids,target_beds,designs,excluded,excluded_target\n"]
    for rec in _TCGA_FILES:
        sid = rec["submitter_id"]
        rows.append(f"{rec['uuid']},{sid},,,{design[sid]},False,\n")
    path.write_text("".join(rows))
    print(f"  TCGA kits/MAF   -> {path}")

    # Output of tcga_capture_panels.  The synthetic tumour samples are not in MC3,
    # so each MAF's panel is its design, matching the precomputed design BEDs.
    path = metadata_dir / "capture_panels_by_maf.TCGA.csv"
    rows = ["file_id,submitter_id,tumor_sample_barcode,design,in_mc3,panel,excluded,excluded_target\n"]
    for rec in _TCGA_FILES:
        sid = rec["submitter_id"]
        rows.append(f"{rec['uuid']},{sid},{rec['barcode']},{design[sid]},False,{design[sid]},False,\n")
    path.write_text("".join(rows))
    print(f"  TCGA panels     -> {path}")

    path = metadata_dir / "capture_kits_table.TCGA.tsv"
    rows = ["design\tdesign_source\ttarget_bed\tkit_name\tcases\n"]
    for _, kit_name, kit_safe_name, source in sorted(_TCGA_CAPTURE_KITS, key=lambda r: r[2]):
        rows.append(f"{kit_safe_name}\t{source}\t(none)\t{kit_name or '(none)'}\t1\n")
    path.write_text("".join(rows))
    print(f"  TCGA kits table -> {path}")


def _write_tcga_capture_kit_beds(out_dir: Path) -> None:
    """Write precomputed per-panel hg38 BEDs (bypass the source download + liftover).

    This is the directory output of the tcga_capture_kit_beds rule
    (prepared/TCGA/capture_kits/<panel>.bed).  Pre-populating it lets tcga_coverage
    assemble coverage.bed for real without the network downloads and liftover the
    real rule performs.  A .snakemake_timestamp marker is written so Snakemake
    treats the copied directory as a completed directory output.
    """
    kit_dir = out_dir / "precomputed" / "TCGA" / "capture_kits"
    kit_dir.mkdir(parents=True, exist_ok=True)
    for design, intervals in _TCGA_DESIGN_BEDS.items():
        bed_path = kit_dir / f"{design}.bed"
        bed_path.write_text(
            "".join(f"{chrom}\t{start}\t{end}\n" for chrom, start, end in intervals)
        )
        print(f"  TCGA {design:12s}-> {bed_path}")
    # Snakemake writes this marker inside directory() outputs; committing it makes
    # the copied directory look like a finished output rather than a stale one.
    (kit_dir / ".snakemake_timestamp").write_text("")


# ---------------------------------------------------------------------------
# FM file writers
# ---------------------------------------------------------------------------

def _write_fm_mutations(out_dir: Path) -> tuple[str, str, str, str]:
    """Write two synthetic FM-AD aliquot MAFs (hg38-native, one per case).

    Returns (uuid1, fname1, uuid2, fname2) for the manifest/metadata writers.
    SYN-FM-0003 has no MAF at all — see _write_fm_metadata."""
    fm_data_dir = out_dir / "data" / "FM"

    maf_header = (
        "#version gdc-1.0.0\n"
        "#annotation.spec gdc-2.0.0-fmi\n"
        "Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele\t"
        "Tumor_Seq_Allele2\tt_alt_count\tt_depth\tGDC_FILTER\n"
    )

    def _row(gene: str, site: dict, alt_count: int, depth: int) -> str:
        gdc_filter = site.get("gdc_filter", "")
        return (
            f"{gene}\t{site['chrom']}\t{site['pos']}\t{site['ref']}\t"
            f"{site['alt']}\t{alt_count}\t{depth}\t{gdc_filter}\n"
        )

    # Case 1: MAF '-' insertion (anchors + left-normalizes) + a plain SNV +
    # a NonExonic-flagged SNV (kept, proves NonExonic alone isn't a germline
    # flag) + a gdc_pon-flagged SNV (dropped -- FM's own germline assessment).
    maf1_rows = (
        _row("EGFR", FM_INDEL_INS, 10, 50)
        + _row("UNKNOWN", FM_SNV_1, 12, 60)
        + _row("UNKNOWN", FM_SNV_NONEXONIC, 15, 70)
        + _row("UNKNOWN", FM_SNV_GDC_PON, 20, 80)
    )
    fname1 = "syn-fm-0001.targeted_sequencing.aliquot.maf.gz"
    path1 = fm_data_dir / _FM_UUID1 / fname1
    _write_vcf_gz(path1, maf_header + maf1_rows)
    print(f"  FM MAF 1        → {path1}")

    # Case 2: the same variant listed twice → variants_deduped, plus a
    # common_in_gnomAD-flagged SNV (dropped) written with a combined
    # 'NonExonic;common_in_gnomAD' GDC_FILTER to exercise ';'-split parsing.
    dup_row = _row("UNKNOWN", FM_SNV_2, 9, 40)
    maf2_rows = dup_row + dup_row + _row("UNKNOWN", FM_SNV_COMMON_GNOMAD, 11, 55)
    fname2 = "syn-fm-0002.targeted_sequencing.aliquot.maf.gz"
    path2 = fm_data_dir / _FM_UUID2 / fname2
    _write_vcf_gz(path2, maf_header + maf2_rows)
    print(f"  FM MAF 2        → {path2}")

    return _FM_UUID1, fname1, _FM_UUID2, fname2


def _write_fm_manifest(
    out_dir: Path,
    uuid1: str, fname1: str,
    uuid2: str, fname2: str,
    uuid3: str, fname3: str,
) -> None:
    manifests_dir = out_dir / "Manifests"
    manifests_dir.mkdir(parents=True, exist_ok=True)
    path = manifests_dir / "gdc_manifest.FM.txt"
    path.write_text(
        "id\tfilename\tmd5\tsize\tstate\n"
        f"{uuid1}\t{fname1}\t{'0'*32}\t0\treleased\n"
        f"{uuid2}\t{fname2}\t{'0'*32}\t0\treleased\n"
        f"{uuid3}\t{fname3}\t{'0'*32}\t0\treleased\n"
    )
    print(f"  FM manifest     → {path}")


def _write_fm_metadata(
    out_dir: Path,
    uuid1: str, fname1: str,
    uuid2: str, fname2: str,
    uuid3: str, fname3: str,
) -> None:
    """Write pre-computed metadata.FM.txt, bypassing the GDC API at test time.

    Matches the real gdc-uuid-oncotree.py column schema (order doesn't matter
    to fm_*.smk rules — every column is read by name, not position, unlike
    REBC's mutect2_list awk filter). SYN-FM-0003 gets only an 'Annotated
    Somatic Mutation' row (no 'Aggregated Somatic Mutation' — i.e. no
    downloaded MAF), so fm_samples/fm_mutations drop it entirely, exercising
    the no_aggregated_maf prep-stats counter.

    Files go into precomputed/ rather than prepared/ so they are not caught
    by the .gitignore rule that excludes the Snakemake output directory. The
    test runner copies precomputed/ → prepared/ before invoking Snakemake."""
    metadata_dir = out_dir / "precomputed" / "metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)
    path = metadata_dir / "metadata.FM.txt"
    header = (
        "file_id,file_name,workflow_type,data_type,experimental_strategy,access,"
        "case_id,submitter_id,project_id,disease_type,primary_site,primary_diagnosis,"
        "tissue_or_organ_of_origin,oncotree_code,tumor_sample_barcode,tumor_sample_type\n"
    )
    rows = (
        f"{uuid1},{fname1},FoundationOne Variant Aggregation and Masking,"
        "Aggregated Somatic Mutation,Targeted Sequencing,controlled,"
        "SYN-FM-CASE-0001,SYN-FM-0001,FM-AD,Non-Small Cell Carcinoma,"
        'Bronchus and lung,"Adenocarcinoma, NOS","Lung, NOS",LUAD,'
        "SYN-FM-0001_sample,Primary Tumor\n"

        f"{uuid2},{fname2},FoundationOne Variant Aggregation and Masking,"
        "Aggregated Somatic Mutation,Targeted Sequencing,controlled,"
        'SYN-FM-CASE-0002,SYN-FM-0002,FM-AD,"Epithelial Neoplasms, NOS",'
        'Breast,"Carcinoma, NOS","Breast, NOS",BRCNOS,'
        "SYN-FM-0002_sample,Primary Tumor\n"

        f"{uuid3},{fname3},FoundationOne Annotation,"
        "Annotated Somatic Mutation,Targeted Sequencing,controlled,"
        'SYN-FM-CASE-0003,SYN-FM-0003,FM-AD,"Epithelial Neoplasms, NOS",'
        'Kidney,"Carcinoma, NOS","Kidney, NOS",KIDNEY,'
        "SYN-FM-0003_sample,Primary Tumor\n"
    )
    path.write_text(header + rows)
    print(f"  FM metadata     → {path}")

    dropped_path = metadata_dir / "dropped.FM.csv"
    dropped_path.write_text("submitter_id,file_id,reason\n")  # empty — nothing dropped
    print(f"  FM dropped      → {dropped_path}")


# ---------------------------------------------------------------------------
# Germline resource stubs
# ---------------------------------------------------------------------------

def _write_germline_resources(out_dir: Path) -> None:
    """Write pre-populated germline resource stubs to bypass download rules.

    These files are outputs of the Snakemake rules ``germline_cancer_hotspots``
    and ``germline_gatk_pon``.  By committing header-only stubs, the integration
    tests avoid both the Excel-to-TSV conversion (which needs a valid XLS) and
    the GATK PoN download (which needs a live URL).

    cancer_hotspots.tsv — empty (header only); load_cancer_hotspots() returns
        an empty frozenset, meaning no variants are rescued by the hotspot filter.

    gatk_pon.vcf.gz — empty (header only); load_pon_vcf() returns an empty
        frozenset, meaning no variants are removed by the PoN filter.
    """
    resources_dir = out_dir / "precomputed" / "resources"
    resources_dir.mkdir(parents=True, exist_ok=True)

    # cancer_hotspots.tsv — columns from cancerhotspots.org v2 XLS format
    hotspots_path = resources_dir / "cancer_hotspots.tsv"
    hotspots_path.write_text(
        "Hugo_Symbol\tReference_Amino_Acid\tAmino_Acid_Position\t"
        "Variant_Amino_Acid\tTumor_Count\tTumor_Type_Composition\t"
        "Chromosome\tStart_Position\tEnd_Position\t"
        "Reference_Allele\tVariant_Allele\n"
    )
    print(f"  Hotspots stub   → {hotspots_path}")
    import json

    (resources_dir / "cancer_hotspots.audit.json").write_text(json.dumps([{
        "gene": "SYNTHETIC_UNRESOLVED", "position": "1", "change": "M",
        "sheet": "SNV-hotspots", "source_positions": "", "alleles": [],
        "issues": ["Synthetic fixture intentionally supplies no rescue alleles"],
    }], indent=2) + "\n")

    # gatk_pon.vcf.gz — minimal valid VCF, no variant rows
    pon_path = resources_dir / "gatk_pon.vcf.gz"
    pon_vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    with gzip.open(pon_path, "wt") as f:
        f.write(pon_vcf)
    print(f"  GATK PoN stub   → {pon_path}")


# ---------------------------------------------------------------------------
# Config template
# ---------------------------------------------------------------------------

_CONFIG_TEMPLATE = """\
# Snakemake integration-test config.
# base_dir, liftover_bin, liftover_chain, reference_fasta are injected by
# the test runner (tests/test_snakemake_workflow.py).
base_dir: "__BASE_DIR__"
liftover_bin: "tools/liftOver"
liftover_chain: "tools/hg19ToHg38.over.chain.gz"
reference_fasta: "tools/hg38.fa"
oc_bin: "/dev/null"

germline_filter:
  af_threshold: 0.0004
  min_tumor_ad: 5
  cancer_hotspots_xls: "/dev/null"
  gdc_pon_url: null
  oc_modules: {}
"""


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--tools-dir", type=Path, default=None,
        help="Path to tools/ containing liftOver, hg19ToHg38.over.chain.gz, "
             "hg38.fa (+ .fai).  If omitted, ref alleles fall back to hg19 values.",
    )
    parser.add_argument(
        "--out", default="test_data/snakemake", type=Path,
        help="Output directory for committed fixture files.",
    )
    parser.add_argument(
        "--verify", action="store_true",
        help="Print a diff of what would change rather than writing files "
             "(useful to check if committed fixtures are still up-to-date).",
    )
    args = parser.parse_args()

    tools_dir: Path | None = args.tools_dir.resolve() if args.tools_dir else None
    out_dir: Path = args.out.resolve()

    print(f"Output dir : {out_dir}")
    print(f"Tools dir  : {tools_dir or '(none — ref alleles will be hg19 values)'}")
    print()

    # Resolve hg38 ref alleles for GENIE hotspot positions
    genie_sites = [EGFR_1, EGFR_2, EGFR_3, TP53_1, KRAS_1, CHR2_OUT]
    print("=== Resolving GENIE ref alleles ===")
    if tools_dir is not None:
        hg38_refs = _resolve_hg38_refs(genie_sites, tools_dir)
        if hg38_refs:
            for note, allele in hg38_refs.items():
                print(f"  {note:55s} → hg38 ref = {allele}")
        else:
            print("  (lookup failed; using hg19 ref values as fallback)")
    else:
        hg38_refs = {}
        print("  (no --tools-dir; using hg19 ref values as fallback)")
    print()

    # Resolve hg38 ref alleles for REBC VCF positions (already hg38)
    print("=== Resolving REBC ref alleles ===")
    rebc1_refs = _resolve_rebc_refs(REBC_CASE1_VARIANTS, tools_dir)
    rebc2_refs = _resolve_rebc_refs(REBC_CASE2_VARIANTS, tools_dir)
    for (chrom, pos), ref in {**rebc1_refs, **rebc2_refs}.items():
        print(f"  {chrom}:{pos:>12,}  → {ref}")
    if not rebc1_refs and not rebc2_refs:
        print("  (no --tools-dir; using placeholder ref alleles)")
    print()

    # Resolve hg38 ref alleles for TCGA MAF positions (already hg38)
    print("=== Resolving TCGA ref alleles ===")
    tcga_refs = _resolve_tcga_refs(tools_dir)
    for (chrom, pos), ref in tcga_refs.items():
        print(f"  {chrom}:{pos:>12,}  -> {ref}")
    if not tcga_refs:
        print("  (no --tools-dir; using placeholder ref alleles)")
    print()

    if args.verify:
        print("--verify not yet implemented; run without --verify to write files.")
        return

    out_dir.mkdir(parents=True, exist_ok=True)

    print("=== GENIE ===")
    _write_genie_clinical(out_dir)
    _write_genie_maf(out_dir, hg38_refs)
    _write_genie_coverage(out_dir)
    print()

    print("=== REBC ===")
    uuid1, fname1, uuid2, fname2 = _write_rebc_vcfs(out_dir, rebc1_refs, rebc2_refs)
    _write_rebc_manifest(out_dir, uuid1, fname1, uuid2, fname2)
    _write_rebc_metadata(out_dir, uuid1, fname1, uuid2, fname2)
    _write_rebc_coverage(out_dir)
    print()

    print("=== TCGA ===")
    _write_tcga_mafs(out_dir, tcga_refs)
    _write_tcga_manifest(out_dir)
    _write_tcga_metadata(out_dir)
    _write_tcga_capture_kits(out_dir)
    _write_tcga_capture_kit_beds(out_dir)
    print()

    print("=== FM ===")
    fm_uuid1, fm_fname1, fm_uuid2, fm_fname2 = _write_fm_mutations(out_dir)
    fm_uuid3 = _FM_UUID3
    fm_fname3 = "syn-fm-0003.targeted_sequencing.annotated_somatic_mutation.vcf.gz"
    _write_fm_manifest(out_dir, fm_uuid1, fm_fname1, fm_uuid2, fm_fname2, fm_uuid3, fm_fname3)
    _write_fm_metadata(out_dir, fm_uuid1, fm_fname1, fm_uuid2, fm_fname2, fm_uuid3, fm_fname3)
    print()

    print("=== Germline resource stubs ===")
    _write_germline_resources(out_dir)
    print()

    print("=== Config template ===")
    config_path = out_dir / "config.template.yaml"
    config_path.write_text(_CONFIG_TEMPLATE)
    print(f"  Config template → {config_path}")
    print()

    print("Done.")
    print()
    print("Expected attrition counters (integration tests will assert these):")
    print("  GENIE collation dropout:")
    print("    unknown_mutation_records                == 1  (SYN_GHOST_0001)")
    print("    per_study.AACR_genie.samples_missing_oncotree == 1  (SYN_GENIE_0005)")
    print("    uncovered_unique_variants               >= 1  (CHR2_OUT position)")
    print("    per_study.AACR_genie.patients_below_min_tmb_coverage == 2  (Panel B)")
    print("    per_study.AACR_genie.mutations_with_bad_read_data   >= 1")
    print("  REBC VCF drop counts:")
    print("    dropped_filter   == 1  (FILTER=germline in case 1)")
    print("    dropped_normal_gt == 1  (normal GT=0/1 in case 1)")
    print("    dropped_low_ad   == 1  (alt_depth=3 in case 2)")
    print("  TCGA sample vs patient identity:")
    print("    samples.tsv rows          == 4  (TCGA-AA-0001 has 2 tumour samples)")
    print("    distinct patients         == 3")
    print("    extra_aliquot_mafs_merged == 0  (no replicate aliquots of one sample)")
    print("    variants_output           == 4  (EGFR + PTEN + TP53 + CTNNB1)")
    print("    samples (all 3 cases kept, every design has a BED)")
    print("  FM prep stats:")
    print("    input_samples == 3, output_samples == 2  (SYN-FM-0003 has no aggregated MAF)")
    print("    dropped_samples.no_aggregated_maf == 1")
    print("    dropped_mutation_records.fm_flagged_gdc_pon == 1")
    print("    dropped_mutation_records.fm_flagged_common_in_gnomad == 1")
    print("    dropped_mutation_records.duplicate_variant_in_maf == 1  (case 2's duplicate row)")
    print("    mutations.tsv row count == 4")
    print("  FM coverage (fm_coverage_hg19, pre-liftover):")
    print("    intersection(T5A, T7, DX1) == chr7:55,150,000-55,170,000 (hg19, 20,001bp)")
    print("    + coverage_pad_bp=15 (default) -> 20,031bp pre-liftover")
    print()
    print("Commit test_data/snakemake/ to the repo, then run:")
    print("  BASE_DIR=/path/to/test_base pytest -m snakemake_integration")


if __name__ == "__main__":
    main()
