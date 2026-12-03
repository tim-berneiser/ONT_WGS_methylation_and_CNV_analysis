#!/usr/bin/env bash
source ~/.bashrc
set -eo pipefail
eval "$(conda shell.bash hook)"
conda activate ont
set -u

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 FAST5_DIRECTORY OUTPUT_ROOT" >&2
    exit 1
fi

input="$1"
output_folder="$2"

sample="$(basename "$(dirname "$(dirname "$input")")")"

output="${output_folder}/${sample}/${sample}.pod5"

mkdir -p "${output_folder}/${sample}"
pod5 convert fast5 "$input"/*.fast5 --output "$output"
