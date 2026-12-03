#!/bin/bash
#SBATCH --job-name=base_calling_mpn
#SBATCH --cpus-per-task=24                   # cpus per task
#SBATCH --mem=50G                            # memory allocated (per array job)
#SBATCH --time=48:00:00
#SBATCH --gres=gpu:2                         # gpus per JOB in the array

set -euo pipefail
MODEL="/path/to/dorado/models/dna_r9.4.1_e8_sup@v3.3"
MOD_MODEL="/path/to/dorado/models/dna_r9.4.1_e8_sup@v3.3_5mCG_5hmCG@v0"
NCORE="${SLURM_CPUS_PER_TASK}"
ANALYSIS_DIR="/path/to/analysis_results"
SAMPLE_LIST=("$ANALYSIS_DIR"/pod5/*/*.pod5)
SAMPLE=${SAMPLE_LIST[$((SLURM_ARRAY_TASK_ID - 1))]}
OUTPUT_FOLDER="$ANALYSIS_DIR/inputs/bam_files/$(basename "$SAMPLE" .pod5)"
mkdir -p "$OUTPUT_FOLDER"
bash "/path/to/project/sequencing/ont_call.sh" "$SAMPLE" "$OUTPUT_FOLDER" "$MODEL" "$MOD_MODEL" "$NCORE"
