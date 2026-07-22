#!/bin/bash
#SBATCH --job-name=CMA_CPTAC_open_download
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=/projects/karchin-lab-hpc/cancer_mutation_atlas/logs/slurm-CPTAC_open-%j.out
#SBATCH --error=/projects/karchin-lab-hpc/cancer_mutation_atlas/logs/slurm-CPTAC_open-%j.err
#SBATCH --mail-type=end
#SBATCH --mail-user=cvaske1@jh.edu

# Download CPTAC_open open-access ensemble masked MAF files (same GDC
# pipeline TCGA's masked MAFs come from: "Aliquot Ensemble Somatic Variant
# Merging and Masking").
#
# This is a separate CMA study, CPTAC_open, from the existing
# (controlled-access) CPTAC download set up via CPTAC_run.sh -- kept side by
# side rather than replacing it, so both may coexist under data/CPTAC/ and
# data/CPTAC_open/.
#
# Uses a parallel curl downloader instead of `gdc-client`, which hits a
# multiprocessing/pickle bug with `-n > 1` on this environment.  These files
# are open-access, so no token is needed.  The downloader is resumable
# (skips files already present with a matching md5).
#
# Prerequisites:
#   1. Generate the manifest:
#        uv run --extra workflow scripts/gdc_cptac_open_maf_manifest.py Manifests/gdc_manifest.CPTAC_open.txt

ROOT=/projects/karchin-lab-hpc/cancer_mutation_atlas
SCRIPTS="$ROOT/src/cancer-mutation-atlas/scripts"  # adjust if your checkout differs

bash "$SCRIPTS/gdc_download/gdc_parallel_download.sh" \
    "$ROOT/Manifests/gdc_manifest.CPTAC_open.txt" \
    "$ROOT/data/CPTAC_open" \
    8
