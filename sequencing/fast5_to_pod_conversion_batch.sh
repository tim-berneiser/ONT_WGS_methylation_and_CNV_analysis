#!/bin/bash
#SBATCH --job-name=convertfast5
#SBATCH --cpus-per-task=4                   # cpus per task
#SBATCH --mem=16G                            # memory allocated (per array job)
#SBATCH --time=48:00:00

set -euo pipefail
SAMPLE_LIST=(/path/to/fast5/*/*/fast5_pass)
SAMPLE=${SAMPLE_LIST[$((SLURM_ARRAY_TASK_ID - 1))]}
bash "/path/to/project/sequencing/fast5_to_pod_conversion.sh" "$SAMPLE" "/path/to/project/data/pod5"
