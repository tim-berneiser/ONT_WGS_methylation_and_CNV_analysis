#!/usr/bin/env bash
set -euo pipefail

BAM_DIR="/path/to/project/data/processed/validation_run/inputs/bam_files"
OUT="/path/to/project/data/processed/validation_run/coverage_qc"
THREADS=8
MAPQ=20

BAMS=("$BAM_DIR"/*/*.bam)

mkdir -p "$OUT/mosdepth"
printf 'sample\tprimary_mapped_reads\tmean_coverage\n' > "$OUT/sample_metrics.tsv"
printf 'sample\tdepth\tfraction_covered\n' > "$OUT/coverage_distribution.tsv"

for bam in "${BAMS[@]}"; do
    sample="$(basename "$(dirname "$bam")")"
    prefix="$OUT/mosdepth/$sample"
    echo "Processing $sample" >&2

    MOSDEPTH_PRECISION=6 mosdepth --threads "$THREADS" --no-per-base \
        --mapq "$MAPQ" "$prefix" "$bam"

    reads=$(samtools view -@ "$THREADS" -c -q "$MAPQ" -F 0xF04 "$bam")
    mean=$(awk -F '\t' '$1 == "total" {print $4; exit}' "$prefix.mosdepth.summary.txt")
    printf '%s\t%s\t%s\n' "$sample" "$reads" "$mean" >> "$OUT/sample_metrics.tsv"
    awk -F '\t' -v sample="$sample" 'BEGIN {OFS="\t"} $1 == "total" {print sample, $2, $3}' \
        "$prefix.mosdepth.global.dist.txt" >> "$OUT/coverage_distribution.tsv"
done
