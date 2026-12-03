#!/bin/bash
#SBATCH --job-name=cnv_calling
#SBATCH --cpus-per-task=8                   # cpus per task
#SBATCH --array=1-53
#SBATCH --mem=64G                            # memory allocated (per array job)
#SBATCH --time=48:00:00

source ~/.bashrc
set -eo pipefail
eval "$(conda shell.bash hook)"
conda activate qdnaseq
set -u

ANALYSIS_DIR="/path/to/analysis_results"
# Before running, symlink each MPN BAM and its index into $ANALYSIS_DIR/inputs/ace_bam_files/<pat_id>/.
BAM_LIST=("$ANALYSIS_DIR"/inputs/ace_bam_files/*/*.bam)
BAM_FILE=${BAM_LIST[$((SLURM_ARRAY_TASK_ID - 1))]}

sample_name="$(basename "$(dirname "$BAM_FILE")")"
OUTPUT_DIR="$ANALYSIS_DIR/cnv_calling/single_calls/${sample_name}/"
mkdir -p "$OUTPUT_DIR"

Rscript /path/to/project/cnv/calculate_cnvs_ace_1000kbp.R "$OUTPUT_DIR" "$BAM_FILE" "$sample_name"