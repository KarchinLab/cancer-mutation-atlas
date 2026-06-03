#!/bin/bash
#SBATCH --job-name=CMA_TCGA_download
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=/projects/karchin-lab-hpc/cancer_mutation_atlas/logs/slurm-TCGA-%j.out
#SBATCH --error=/projects/karchin-lab-hpc/cancer_mutation_atlas/logs/slurm-TCGA-%j.err
#SBATCH --mail-type=end
#SBATCH --mail-user=cvaske1@jh.edu

# Download TCGA open-access ensemble masked MAF files.
#
# Uses a parallel curl downloader instead of `gdc-client`, which hits a
# multiprocessing/pickle bug with `-n > 1` on this environment.  These files
# are open-access, so no token is needed.  The downloader is resumable
# (skips files already present with a matching md5).
#
# Prerequisites:
#   1. Generate the manifest:
#        uv run scripts/gdc_tcga_maf_manifest.py Manifests/gdc_manifest.TCGA.txt

ROOT=/projects/karchin-lab-hpc/cancer_mutation_atlas
SCRIPTS="$ROOT/src/cancer-mutation-atlas/scripts"  # adjust if your checkout differs

bash "$SCRIPTS/gdc_download/gdc_parallel_download.sh" \
    "$ROOT/Manifests/gdc_manifest.TCGA.txt" \
    "$ROOT/data/TCGA" \
    8
