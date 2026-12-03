#!/bin/bash
#SBATCH --job-name=align_rnaseq
#SBATCH --array=0-283                         # number of folders
#SBATCH --cpus-per-task=8                  # cpus per task
#SBATCH --mem=80G                            # memory allocated (per array job)
#SBATCH --time=48:00:00

source ~/.bashrc
set -euo pipefail

# Sample folders
SAMPLE_FOLDERS=(/path/to/project/data/processed/validation_run/inputs/rna_bams/*/)

SAMPLE_FOLDER=${SAMPLE_FOLDERS[$SLURM_ARRAY_TASK_ID]}

# script
/path/to/project/rna/align_bams.sh "$SAMPLE_FOLDER" "$SLURM_CPUS_PER_TASK"