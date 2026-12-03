#!/bin/bash
#SBATCH --job-name=cpg-rskc-prep
#SBATCH --cpus-per-task=8
#SBATCH --mem=250G
#SBATCH --time=48:00:00


source ~/.bashrc
set -eo pipefail
eval "$(conda shell.bash hook)"
conda activate methylation_py
set -u

# Create rskc input cpg matrix
python "/path/to/project/clustering/01_prepare_cpg_rskc_input.py"
