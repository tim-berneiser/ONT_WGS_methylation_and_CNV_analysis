#!/bin/bash
#SBATCH --job-name=cpg-rskc
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=48:00:00


source ~/.bashrc
set -eo pipefail
eval "$(conda shell.bash hook)"
conda activate methylation_py
set -u

export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
export POLARS_MAX_THREADS=1

python "/path/to/project/clustering/02_rskc_cpg_consensus_clustering.py" \
    --input-matrix "/path/to/project/data/processed/validation_run/clustering/rskc_input/cpg_beta_matrix.tsv" \
    --feature-metadata "/path/to/project/data/processed/validation_run/clustering/rskc_input/cpg_metadata.tsv" \
    --output-dir "/path/to/project/data/processed/validation_run/clustering/rskc_consensus_results/alpha_0/num_features_10000_ncl_3" \
    --num-features 10000 --ncl 3 --iterations 1000 --alpha 0 \
    --l1 12 --seed 1
