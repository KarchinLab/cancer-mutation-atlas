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
| AACR_genie | Various (per institution) | MAF | `data/AACR_genie/data_mutations_extended.txt` | Whole-panel dropout + site-level blacklist — see [AACR-GENIE Artifact Filtering](#aacr-genie-artifact-filtering) below | `genie_panel_freq_stats` → `genie_panel_dropout_list` → `genie_site_blacklist` → `genie_filter_maf` → `genie_mutations_hg19` → `genie_liftover_mutations` → `genie_mutations_tsv` |
| REBC | GATK4 MuTect2 | Raw somatic VCF (one per case) | `data/REBC/<file_id>/<file_name>` | `data_type = Raw Simple Somatic Mutation`; min alt depth = 5 reads | `rebc_mutect2_list` → `rebc_mutations` |

#### AACR-GENIE Artifact Filtering

AACR-GENIE pools targeted-panel calls from many institutions whose calling
pipelines differ substantially, and most panels have no matched-normal
sequencing. Variants that would be filtered at calling time by a rigorous
tumour/normal pipeline therefore survive into the MAF as platform artifacts.
Two filters run before liftover to remove them.

**1. Whole-panel dropout** ([`select_blacklisted_panels`](../src/cancer_mutation_atlas/artifact_filter.py))
removes a panel's samples *and* their mutations entirely (so they affect neither
prevalence numerator nor denominator). Two rules, OR-combined:

| Rule | Trigger |
|---|---|
| Small panel without matched normals | `n_samples < min_samples` AND `n_samples_with_normal == 0` |
| High artifact ratio | `n_var_gt5pct / n_unique_variants > max_artifact_ratio` |

A small panel that has matched-normal sequencing is *rescued* — its calling has
its own QC. The selected panels are written to `panel_dropout_list.tsv` with a
`reason` column.

**2. Site-level blacklist** ([`select_site_blacklist`](../src/cancer_mutation_atlas/artifact_filter.py))
removes individual `(panel, variant)` calls. A variant observed at carrier
frequency `> site_blacklist_freq_threshold` in *any* one panel is treated as a
platform artifact and removed from every panel that lacks matched-normal
sequencing (the assumption being that panels with normals filtered it out at
calling time and we propagate that filter to the rest). The data-driven entries
are union'd with hand-curated entries in
[`workflow/resources/genie_panel_blacklist.tsv`](resources/genie_panel_blacklist.tsv)
before being applied — use the curated TSV for surgical additions
(`panel="*"` is a cross-panel wildcard).

**Configuration** (`workflow/config.yaml`, under `genie_artifact_filter`):

| Key | Default | Meaning |
|---|---|---|
| `panel_dropout.min_samples` | `50` | Threshold for rule 1 of whole-panel dropout |
| `panel_dropout.max_artifact_ratio` | `0.01` | Threshold for rule 2 of whole-panel dropout |
| `site_blacklist_freq_threshold` | `0.05` | Carrier-frequency cutoff for an artifact site |
| `panel_blacklist` | `resources/genie_panel_blacklist.tsv` | Hand-curated site-level overrides |

**Outputs** (all under `prepared/AACR_genie/`):

| File | Contents |
|---|---|
| `panel_freq_stats_summary.tsv` | One row per panel: counts at 5/10/25/50/75% carrier-frequency tiers, `n_samples_with_normal` |
| `panel_freq_stats_variants.tsv` | One row per (panel, variant) at ≥1% freq, with `is_indel` flag |
| `panel_dropout_list.tsv` | The whole-panel-dropout selections, with `reason` |
| `site_blacklist.tsv` | Data-driven (panel, site) entries from rule 2 |
| `artifact_filter_stats.json` | Per-rule MAF drop counts (`rows_removed_blacklisted_panel`, `rows_removed_site_blacklist`, …) |
| `samples_dropout_stats.json` | Sample-level drop counts from `genie_samples` |
| `panel_blacklist_analysis.html` | Executed [analysis notebook](notebooks/genie_panel_blacklist_analysis.ipynb) showing what the workflow selected and why |

In `genie_filter_maf` the whole-panel filter runs first, then the site filter is
applied to the survivors only; drop counts are attributed accordingly (no double
counting).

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
