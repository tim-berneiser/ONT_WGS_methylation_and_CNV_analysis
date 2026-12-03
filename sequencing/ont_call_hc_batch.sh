#!/bin/bash
#SBATCH --job-name=base_calling_hc
#SBATCH --cpus-per-task=24                   # cpus per task
#SBATCH --mem=50G                            # memory allocated (per array job)
#SBATCH --time=48:00:00
#SBATCH --gres=gpu:2                         # gpus per JOB in the array

set -euo pipefail
MODEL="/path/to/dorado/models/dna_r10.4.1_e8.2_400bps_sup@v5.0.0"
MOD_MODEL="/path/to/dorado/models/dna_r10.4.1_e8.2_400bps_sup@v5.0.0_5mCG_5hmCG@v1"
NCORE="${SLURM_CPUS_PER_TASK}"
SAMPLE_LIST=(/path/to/control_pod5/*/*/*/{pod5,pod5_pass}/)
SAMPLE=${SAMPLE_LIST[$((SLURM_ARRAY_TASK_ID - 1))]}
ANALYSIS_DIR="/path/to/analysis_results"
OUTPUT_FOLDER="$ANALYSIS_DIR/inputs/bam_files/$(basename "$(dirname "$SAMPLE")")"
mkdir -p "$OUTPUT_FOLDER"
bash "/path/to/project/sequencing/ont_call.sh" "$SAMPLE" "$OUTPUT_FOLDER" "$MODEL" "$MOD_MODEL" "$NCORE"
