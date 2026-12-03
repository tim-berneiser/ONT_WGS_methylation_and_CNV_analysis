#!/bin/bash
source ~/.bashrc
set -euo pipefail

SAMPLE_FOLDER=$1
NCORES=$2

for BAM_FILE in "$SAMPLE_FOLDER"/*_Aligned.sortedByCoord.out.bam; do
    if [[ -f "$BAM_FILE" ]]; then
        echo "Skipping aligned folder: $SAMPLE_FOLDER"
        exit 0
    fi
done

BAM_FILES=("$SAMPLE_FOLDER"/*.bam)
BAM_FILE=${BAM_FILES[0]}
if [[ ! -f "$BAM_FILE" ]]; then
    echo "No BAM file in folder: $SAMPLE_FOLDER"
    exit 0
fi

STAR_GENOME="/path/to/reference/STAR_genome/"

SAMPLE_NAME=${BAM_FILE%.bam}

## Script
# Conda initialization
set +u
eval "$(conda shell.bash hook)" # Conda initialization in the current shell
conda activate bulkrnaseq
set -u

# Extract fastqs
samtools collate -@ "$NCORES" -u -O \
    -T "${SAMPLE_FOLDER}" \
    "$BAM_FILE" | \
samtools fastq -@ "${NCORES}" -n \
    -1 ${SAMPLE_NAME}_R1_temp.fastq.gz \
    -2 ${SAMPLE_NAME}_R2_temp.fastq.gz \
    -0 /dev/null \
    -s /dev/null \
    -

# Trim
fastp \
    --in1 ${SAMPLE_NAME}_R1_temp.fastq.gz \
    --in2 ${SAMPLE_NAME}_R2_temp.fastq.gz \
    --out1 ${SAMPLE_NAME}_R1.fastq.gz \
    --out2 ${SAMPLE_NAME}_R2.fastq.gz \
    --detect_adapter_for_pe \
    --thread $NCORES \
    --html "${SAMPLE_NAME}_fastp.html" \
    --json "${SAMPLE_NAME}_fastp.json"

rm ${SAMPLE_NAME}_R1_temp.fastq.gz ${SAMPLE_NAME}_R2_temp.fastq.gz $BAM_FILE

# Align
STAR --runThreadN $NCORES \
    --genomeDir $STAR_GENOME \
    --readFilesIn ${SAMPLE_NAME}_R1.fastq.gz ${SAMPLE_NAME}_R2.fastq.gz \
    --readFilesCommand gunzip -c \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix ${SAMPLE_NAME}_

rm "${SAMPLE_NAME}_R1.fastq.gz" "${SAMPLE_NAME}_R2.fastq.gz"