# Workflow for creating the Cancer Mutation Atlas

This snakemake workflow processes already-downloaded datasets into the CMA.

# Setup

The base directory should have downloads in this structure:

```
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

To try a dry run from this directory, do

```
snakemake -n
```

The default `config.yaml` defines the base_directory to be `../../..`, which was the case for the initial runs on discover.


