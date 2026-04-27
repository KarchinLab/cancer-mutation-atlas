#!/bin/bash
#SBATCH --job-name=CMA_ALCHEMIST_run
#SBATCH --cpus-per-task=4
#SBATCH --mem=80G
#SBATCH --time=48:00:00
#SBATCH --output=/projects/karchin-lab-hpc/cancer_mutation_atlas/logs/slurm-ALCHEMIST-%j.out
#SBATCH --error=/projects/karchin-lab-hpc/cancer_mutation_atlas/logs/slurm-ALCHEMIST-%j.err
#SBATCH --mail-type=end # Send email at job completion
#SBATCH --mail-user=jwehr3@jh.edu # Email address for notifications


cd /projects/karchin-lab-hpc/cancer_mutation_atlas/data/ALCHEMIST/

module load anaconda3
source activate
conda activate gdc_dl


gdc-client download -m /projects/karchin-lab-hpc/cancer_mutation_atlas/Manifests/gdc_manifest.ALCHEMIST.txt  -t /projects/karchin-lab-hpc/cancer_mutation_atlas/token/gdc-user-token.2026-01-27T22_14_54.793Z.txt
