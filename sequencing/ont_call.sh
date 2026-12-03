#!/usr/bin/env bash
source ~/.bashrc
set -eo pipefail
eval "$(conda shell.bash hook)"
conda activate ont
set -u

if [[ $# -ne 5 ]]; then
    echo "Usage: $0 POD5_INPUT OUTPUT_FOLDER MODEL MOD_MODEL NCORE" >&2
    exit 1
fi

pod5="$1"
output_folder="$2"
model="$3"
mod_model="$4"
ncore="$5"
sample="$(basename "$output_folder")"

ref="/path/to/reference/hg38_no_alt/hg38_no_alt.fna"
output="${output_folder}/${sample}"

mkdir -p "$output_folder"
dorado basecaller "$model" "$pod5" --modified-bases-models "$mod_model" --reference "$ref" > "${output}_out.bam"
dorado summary "${output}_out.bam" > "${output}_summary.tsv"
samtools sort -@ "$ncore" "${output}_out.bam" -o "${output}.bam"
samtools index -@ "$ncore" "${output}.bam"
rm -- "${output}_out.bam"
