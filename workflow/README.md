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
    └── liftOver
```

The directory `scripts/gdc_download` has sbatch scripts for performing the GDC
downloads. Note that these often must be repeated.

To install the tools, do the following:

```bash
# Binary (Linux x86_64)
wget https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver -P tools/
chmod +x tools/liftOver

# Chain file
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz -P tools/
```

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
| `atlas.tsv` | Main atlas: one row per variant with per-oncotree and per-study counts |
| `atlas.oncotree.parquet` | One row per variant × OncoTree type with frequency |
| `atlas.study.parquet` | One row per variant × study with frequency |
| `atlas.per_sample.parquet` | One row per variant × sample with depth and VAF (nullable) |
| `exploration.ipynb` | Executed exploration notebook |
| `exploration.html` | HTML render of the exploration notebook |
| `qc_report.html` | QC report with per-study statistics and liftover summary |
| `stats.json` | Collation statistics (source for QC report) |
| `AACR_genie/liftover_stats.json` | GENIE hg19→hg38 liftover statistics |

## Dependency graph

![Dependency graph of all rules in the snakefile](atlas_workflow.svg)
