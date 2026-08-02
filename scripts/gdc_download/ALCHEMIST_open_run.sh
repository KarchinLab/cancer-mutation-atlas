#!/bin/bash
#SBATCH --job-name=CMA_ALCHEMIST_open_run
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=/projects/karchin-lab-hpc/cancer_mutation_atlas/logs/slurm-ALCHEMIST_open-%j.out
#SBATCH --error=/projects/karchin-lab-hpc/cancer_mutation_atlas/logs/slurm-ALCHEMIST_open-%j.err
#SBATCH --mail-type=end
#SBATCH --mail-user=cvaske1@jhu.edu

# Download ALCHEMIST open-access ensemble masked MAF files (WXS, "Aliquot
# Ensemble Somatic Variant Merging and Masking" workflow -- same pipeline as
# TCGA's masked MAFs).
#
# Uses the parallel curl downloader instead of `gdc-client` (see TCGA_run.sh --
# gdc-client hits a multiprocessing/pickle bug with -n > 1 on this environment).
# These files are open-access, so no token is needed.  The downloader is
# resumable (skips files already present with a matching md5).  Files land in
# data/ALCHEMIST/<file_id>/<file_name>, alongside (not conflicting with) the
# controlled raw-VCF files ALCHEMIST_run.sh already downloaded there.
#
# Prerequisites:
#   1. Generate the manifest:
#        uv run --extra workflow scripts/gdc_alchemist_maf_manifest.py \
#            Manifests/gdc_manifest.ALCHEMIST_open.txt

ROOT=/projects/karchin-lab-hpc/cancer_mutation_atlas
SCRIPTS="$ROOT/src/cancer-mutation-atlas/scripts"  # adjust if your checkout differs

bash "$SCRIPTS/gdc_download/gdc_parallel_download.sh" \
    "$ROOT/Manifests/gdc_manifest.ALCHEMIST_open.txt" \
    "$ROOT/data/ALCHEMIST" \
    8
