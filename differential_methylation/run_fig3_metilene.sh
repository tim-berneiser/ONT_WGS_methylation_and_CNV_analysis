#!/bin/bash
#SBATCH --job-name=metilene_fig3
#SBATCH --cpus-per-task=40
#SBATCH --mem=40G
#SBATCH --time=48:00:00
set -euo pipefail

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate metilene3
set -u

RESULT_DIR="/path/to/project/data/processed/validation_run/metilene/hc_vs_mf"
METILENE="/path/to/metilene3/metilene3.py"
GENE_SETS="/path/to/reference/human_msigdb_hs_symbols_v2026-1.gmt"
REFERENCE="/path/to/reference/hg38_no_alt/hg38_no_alt.fna"

python /path/to/project/differential_methylation/fig3_metilene.py
cd "$RESULT_DIR"
python "$METILENE" -i "$RESULT_DIR/input_from_beds/methylation_table.tsv" \
    -g "$RESULT_DIR/input_from_beds/sample_type.tsv" -o "$RESULT_DIR/" -t "$SLURM_CPUS_PER_TASK" \
    -p True -anno hg38 -gsea "$GENE_SETS" -refs "$REFERENCE" -d 0.1 -D 0.5 -pdrl True
