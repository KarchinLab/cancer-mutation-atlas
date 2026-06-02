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
# Prerequisites:
#   1. Generate the manifest:
#        uv run scripts/gdc_tcga_maf_manifest.py Manifests/gdc_manifest.TCGA.txt
#   2. Ensure gdc-client is installed and on PATH (no token needed for open-access).

cd /projects/karchin-lab-hpc/cancer_mutation_atlas/data/TCGA/

module load anaconda3
source activate
conda activate gdc_dl

gdc-client download \
    -m /projects/karchin-lab-hpc/cancer_mutation_atlas/Manifests/gdc_manifest.TCGA.txt \
    -n 8
