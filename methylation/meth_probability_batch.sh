#!/bin/bash
#SBATCH --job-name=meth-prob
#SBATCH --cpus-per-task=32                   # cpus per task
#SBATCH --mem=300G                            # memory allocated (per array job)
#SBATCH --time=48:00:00

source ~/.bashrc
set -eo pipefail
eval "$(conda shell.bash hook)"
conda activate ont
set -u

SAMPLE_LIST=(/path/to/project/data/processed/validation_run/inputs/bam_files/*/*.bam)
SAMPLE=${SAMPLE_LIST[$((SLURM_ARRAY_TASK_ID - 1))]}
input="$SAMPLE"
sample="$(basename "$(dirname "$input")")"
OUTPUT_DIR="/path/to/project/data/processed/validation_run/inputs/bed_files"
mkdir -p "$OUTPUT_DIR"
BED_OUT="${OUTPUT_DIR}/${sample}_cpg_probability.bed"
HIST_OUT="${OUTPUT_DIR}/${sample}_mod_qual_distribution.tsv"
modkit extract full "$input" - --mapped --ignore h \
    --ref "/path/to/reference/hg38_no_alt/hg38_no_alt.fna" \
    --cpg --suppress-progress -t "${SLURM_CPUS_PER_TASK:?}" \
    | python3 "/path/to/project/methylation/meth_probability.py" \
        --bed-out "$BED_OUT" --hist-out "$HIST_OUT"
