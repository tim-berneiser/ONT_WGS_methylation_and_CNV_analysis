#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

ANALYSIS_DIR="/path/to/analysis_results"
BAM_DIR="$ANALYSIS_DIR/inputs/bam_files"
OUT="$ANALYSIS_DIR/coverage_qc"
THREADS=8
MAPQ=20

BAMS=("$BAM_DIR"/*/*.bam)

mkdir -p "$OUT"
out_file="$OUT/sample_read_lengths.tsv"

printf 'sample\tmean_read_length_bp\n' > "$out_file"

for bam in "${BAMS[@]}"; do
    sample="$(basename "$(dirname "$bam")")"
    echo "Processing $sample" >&2
    mean=$(samtools view -@ "$THREADS" -q "$MAPQ" -F 0xF04 "$bam" |
        awk '$10 != "*" {bases += length($10); reads++}
             END {if (reads) printf "%.6f\n", bases / reads; else print "NA"}')
    printf '%s\t%s\n' "$sample" "$mean" >> "$out_file"
done
