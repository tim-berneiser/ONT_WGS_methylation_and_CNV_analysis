#!/bin/bash
#SBATCH --job-name=featurecounts_rnaseq
#SBATCH --cpus-per-task=24                  # cpus per task
#SBATCH --mem=200G                          # memory allocated
#SBATCH --time=48:00:00

source ~/.bashrc
set -euo pipefail

# Conda initialization
set +u
eval "$(conda shell.bash hook)"
conda activate bulkrnaseq
set -u

# Get BAM files and run featureCounts
python - <<'PYTHON'
import pandas as pd
import subprocess
from pathlib import Path

run_dir = Path("/path/to/project/data/processed/validation_run")
bam_dir = run_dir / "inputs/rna_bams"
output_dir = run_dir / "rna"
output_dir.mkdir(parents=True, exist_ok=True)

# Read sample metadata
meta = pd.read_excel(bam_dir / "supplement_tables.xlsx", sheet_name="supplemental_table_2")
fn_manifest = pd.read_csv(bam_dir / "metadata_EGAC0000100113/sample_file.tsv", sep="\t")

# Normalize whitespace in kit names
meta["libary.protocol"] = meta["libary.protocol"].str.replace(r"\s+", " ", regex=True).str.strip()

# featureCounts strandedness by library kit
strand_map = {
    "TruSeq Stranded mRNA Library Prep Kit": 2,
    "TruSeq RNA Library Prep Kit v2": 0,
    "ScriptSeq RNA-Seq Library Preparation Kit": 1,
}

meta["strand"] = meta["libary.protocol"].map(strand_map)

meta["unique.sample.id"] = meta["unique.sample.id"].str.replace("#", "_")

# Discover the aligned BAMs. Look up the library strand for each file accession.
bams = sorted(bam_dir.glob("*/*_Aligned.sortedByCoord.out.bam"))
if not bams:
    raise FileNotFoundError(f"No aligned RNA BAMs in {bam_dir}")
strand_by_alias = meta.dropna(subset=["unique.sample.id"]).set_index("unique.sample.id")["strand"]
accessions = fn_manifest.set_index("file_accession_id", verify_integrity=True)
strand_values = []
for bam in bams:
    alias = accessions.at[bam.parent.name, "sample_alias"]
    strand_values.append(str(int(strand_by_alias.loc[alias])))
strands = ",".join(strand_values)

subprocess.run([
    "featureCounts",
    "-T", "22",
    "-p", "--countReadPairs",
    "-s", strands,
    "-a", "/path/to/reference/STAR_genome/hg38_annotations.gtf",
    "-o", output_dir / "feature_counts.txt",
    *bams
], cwd=output_dir, check=True)
PYTHON
