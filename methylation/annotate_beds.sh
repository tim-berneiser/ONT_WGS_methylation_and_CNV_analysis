#!/bin/bash
#SBATCH --job-name=annotate_bed
#SBATCH --cpus-per-task=4                  # cpus per task
#SBATCH --mem=16G                            # memory allocated (per array job)
#SBATCH --time=48:00:00


source ~/.bashrc
set -eo pipefail
eval "$(conda shell.bash hook)"
conda activate ont
set -u

SAMPLE_LIST=(/path/to/project/data/processed/validation_run/inputs/bed_files/*_cpg_probability.bed)
SAMPLE=${SAMPLE_LIST[$((SLURM_ARRAY_TASK_ID - 1))]}
input="$SAMPLE"
sample="$(basename "$input" _cpg_probability.bed)"
OUTPUT_DIR="/path/to/project/data/processed/validation_run/annotated_beds"
SCREEN_ANNOT="/path/to/project/data/reference_files/screen_regulatory/screen_PLS_pELS_dELS.bed"
mkdir -p "$OUTPUT_DIR"
SCREEN_OUT="${OUTPUT_DIR}/${sample}_cpg_probability_screen.bed"
bedtools intersect -header -a "$input" -b "$SCREEN_ANNOT" -wa -wb > "$SCREEN_OUT"
