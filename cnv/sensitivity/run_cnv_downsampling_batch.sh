#!/bin/bash
#SBATCH --job-name=ace-cnv-sensitivity
#SBATCH --array=1-1749
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=48:00:00

source ~/.bashrc
set -eo pipefail
conda activate qdnaseq
set -u
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

ANALYSIS_DIR="/path/to/analysis_results"
# Before running, symlink each MPN BAM and its index into $ANALYSIS_DIR/inputs/ace_bam_files/<pat_id>/.
BAMS=("$ANALYSIS_DIR"/inputs/ace_bam_files/*/*.bam)
DEPTHS=(5.6 5.4 5.2 5.0 4.8 4.6 4.4 4.2 4.0 3.8 3.6 3.4 3.2 3.0 2.8 2.6 2.4 2.2 2.0 1.8 1.6 1.4 1.2 1.0 0.9 0.8 0.7 0.6 0.5 0.4 0.3 0.2 0.1)
TASK=$((SLURM_ARRAY_TASK_ID - 1))
BAM=${BAMS[$((TASK / ${#DEPTHS[@]}))]}
DEPTH=${DEPTHS[$((TASK % ${#DEPTHS[@]}))]}
python "/path/to/project/cnv/sensitivity/run_cnv_downsampling_task.py" "$BAM" "$DEPTH"
