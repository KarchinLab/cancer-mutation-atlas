# Workflow for creating the Cancer Mutation Atlas

This snakemake workflow processes already-downloaded datasets into the CMA.

## Setup

The base directory should have downloads in this structure:

```text
<base_dir>
├── data
│   ├── AACR_genie
│   ├── ALCHEMIST
│   ├── CPTAC
│   ├── FM
│   ├── REBC
│   └── TCGA
├── Manifests
│   ├── gdc_manifest.2026-01-23.141018.txt
│   ├── gdc_manifest.ALCHEMIST_missing.txt
│   ├── gdc_manifest.ALCHEMIST.txt
│   ├── gdc_manifest.CPTAC.txt
│   ├── gdc_manifest.FM.txt
│   └── gdc_manifest.REBC.txt
└── tools
    ├── hg19ToHg38.over.chain.gz
    ├── hg38.fa
    ├── hg38.fa.fai
    ├── hotspots_v2.xls
    └── liftOver
```

The directory `scripts/gdc_download` has sbatch scripts for performing the GDC
downloads. Note that these often must be repeated.

To install the tools, run the provided bootstrap script (requires `wget` and `samtools`):

```bash
bash workflow/bootstrap_tools.sh
```

Or install each tool manually:

```bash
# liftOver binary (Linux x86_64)
wget https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver -P tools/
chmod +x tools/liftOver

# hg19→hg38 chain file
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz -P tools/

# hg38 reference FASTA — canonical chromosomes (chr1–22, X, Y, M); ~825 MB compressed, ~3.1 GB uncompressed
# Requires samtools to build the .fai index afterwards.
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz -P tools/
gunzip tools/hg38.fa.gz
samtools faidx tools/hg38.fa
```

`tools/hotspots_v2.xls` can be fetched with:

```bash
wget https://www.cancerhotspots.org/files/hotspots_v2.xls -P tools/
```

If the server rejects the automated download, visit
[cancerhotspots.org/files/hotspots_v2.xls](https://www.cancerhotspots.org/files/hotspots_v2.xls)
in a browser and save the file to `tools/hotspots_v2.xls` manually.

## Running the workflow

To see a dry run of all commands that would be run, without running any of them, run this command with the working directory set to the same directory that contains this README.md and the Snakefile.

```bash
snakemake -n -p
```

The default `config.yaml` defines the base_directory to be `../../..`, which was the case for the initial runs on discover. If any of the required input files are not there, the dry run will fail to launch.

To create the atlas, run:

```bash
snakemake -j 1
```

## Outputs

All outputs are written to `prepared/` (configurable via `config.yaml`):

| File | Description |
|---|---|
| `atlas.tsv` | Germline-filtered atlas: one row per variant with per-oncotree and per-study counts |
| `atlas.oncotree.parquet` | Germline-filtered: one row per variant × OncoTree type with frequency |
| `atlas.study.parquet` | Germline-filtered: one row per variant × study with frequency |
| `atlas.per_sample.parquet` | Germline-filtered: one row per variant × sample with depth and VAF (nullable) |
| `atlas.germline_unfiltered.tsv` | Pre-filter atlas (all somatic calls before germline removal) |
| `atlas.germline_unfiltered.oncotree.parquet` | Pre-filter: one row per variant × OncoTree type |
| `atlas.germline_unfiltered.study.parquet` | Pre-filter: one row per variant × study |
| `atlas.germline_unfiltered.per_sample.parquet` | Pre-filter: one row per variant × sample with depth and VAF (nullable) |
| `exploration.ipynb` | Executed exploration notebook |
| `exploration.html` | HTML render of the exploration notebook |
| `qc_report.html` | QC report with per-study statistics and liftover summary |
| `stats.json` | Collation statistics (source for QC report) |
| `AACR_genie/liftover_stats.json` | GENIE hg19→hg38 liftover statistics |

## Dependency graph

![Dependency graph of all rules in the snakefile](atlas_workflow.svg)

---

## Study Data Documentation

The sections below describe the source data, processing steps, and caveats for each
study currently included in the atlas. Each section uses a cross-study table so that
differences between studies are easy to compare and new studies can be added as new rows.

### Data Sources

| Study | Consortium / Database | Cancer Type | Sequencing | Access Tier | Download Method | Manifest |
|---|---|---|---|---|---|---|
| AACR_genie | [AACR Project GENIE](https://www.aacr.org/professionals/research/aacr-project-genie/) | Pan-cancer (multiple) | Targeted panel | Open (registration required) | AACR data portal / Synapse — data release bundle | n/a |
| REBC | [GDC](https://portal.gdc.cancer.gov/) | Papillary thyroid carcinoma (THPA) | WGS | Controlled access | `gdc-client` via GDC manifest | `Manifests/gdc_manifest.REBC.txt` |

### Reference Genome & Liftover

All CMA outputs use **GRCh38 (hg38)**. Studies that provide hg19 coordinates require a
liftover step before collation.

| Study | Input Genome | Liftover Required | Method | Stats Output |
|---|---|---|---|---|
| AACR_genie | hg19 | Yes | UCSC `liftOver` + `hg19ToHg38.over.chain.gz` | `prepared/AACR_genie/liftover_stats.json` |
| REBC | hg38 | No | — | — |

Liftover is applied to both mutations and coverage intervals. A small fraction of
intervals may be lost; unmapped intervals are dropped. Per-panel liftover statistics
are recorded in `liftover_stats.json` and surfaced in the QC report.

### Tumor/Normal Calling & Mutation Extraction

| Study | Variant Caller | Source Format | Source File | Filters Applied | Snakemake Rules |
|---|---|---|---|---|---|
| AACR_genie | Various (per institution) | MAF | `data/AACR_genie/data_mutations_extended.txt` | None — mutations are taken as-is from the GENIE MAF | `genie_mutations_hg19` → `genie_liftover_mutations` → `genie_mutations_tsv` |
| REBC | GATK4 MuTect2 | Raw somatic VCF (one per case) | `data/REBC/<file_id>/<file_name>` | `data_type = Raw Simple Somatic Mutation`; min alt depth = 5 reads | `rebc_mutect2_list` → `rebc_mutations` |

### Coverage

Coverage files define the genomic regions where a mutation would be confidently called
if present. They form the denominator for prevalence calculations.

| Study | Coverage Type | Source | Caveats | Snakemake Rules |
|---|---|---|---|---|
| AACR_genie | Per-panel targeted BED | `data/AACR_genie/genomic_information.txt`, filtered to `includeInPanel == True`; hg19 1-based closed intervals lifted to hg38 | Multiple panels tracked by `SEQ_ASSAY_ID`; each sample belongs to exactly one panel. The manifest sets `coverage_panel_col: 3` and `sample_panel_col: "panel"` so collation matches each sample to its panel's intervals. | `genie_coverage_hg19` → `genie_liftover_coverage` |
| REBC | Whole-genome BED | hg38 autosomes + X/Y minus UCSC assembly gap regions; downloaded at pipeline run time from UCSC | No per-sample coverage dropout tracking | `rebc_coverage` |

### Sample Identification & OncoTree Mapping

| Study | Sample ID Field | Source File | OncoTree Source | Fallback | Snakemake Rules |
|---|---|---|---|---|---|
| AACR_genie | `SAMPLE_ID` | `data/AACR_genie/data_clinical_sample.txt` | `ONCOTREE_CODE` column (provided directly) | — | `genie_samples` |
| REBC | `submitter_id` (GDC case-level ID) | GDC API (queried by `scripts/gdc-uuid-oncotree.py`) | `diagnoses.oncotree_id` from GDC files API; secondary lookup via GDC cases API | `workflow/oncotree_mapping.REBC.csv` — add rows here for diagnoses GDC hasn't annotated | `rebc_metadata` → `rebc_samples` |

Note for REBC: MuTect2 VCFs carry an aliquot-level `##tumor_sample=` barcode. The
workflow substitutes the case-level `submitter_id` so that mutations and samples join
on the same identifier.
