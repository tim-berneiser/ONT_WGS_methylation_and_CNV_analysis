#!/usr/bin/env python3
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd

BED_DIR = Path("/path/to/project/data/processed/validation_run/inputs/bed_files")
OUTPUT_DIR = Path("/path/to/project/data/processed/validation_run/clustering/rskc_input")
MAX_FEATURES = 1_000_000
MAX_MISSING = 5
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
started = monotonic()


def log(message):
    print(f"[{(monotonic() - started) / 60:.1f} min] {message}", flush=True)


# Build the MPN CpG union using the original zero-based, half-open BED intervals.
log("Reading sample BED files")
manifest_path = BED_DIR.parents[1] / "analysis_manifest.tsv"
groups = pd.read_csv(manifest_path, sep="\t", usecols=["pat_id", "group"], dtype={"pat_id": str}).set_index("pat_id")["group"]
samples = []
for path in BED_DIR.glob("*_cpg_probability.bed"):
    sample = path.name.removesuffix("_cpg_probability.bed")
    if groups.at[sample] != "MPN":
        continue
    bed = pd.read_csv(path, sep="\t", usecols=["chrom", "start", "end", "n_reads", "n_methylated_bases_count"])
    bed = bed.loc[bed["chrom"].str.fullmatch(r"chr[0-9]+")].set_index(["chrom", "start", "end"])
    samples.append((bed["n_methylated_bases_count"] / bed["n_reads"].replace(0, np.nan))
                   .rename(sample))
log(f"Read {len(samples)} BED files. Aligning and sorting CpGs")

samples.sort(key=lambda sample: groups.index.get_loc(sample.name))
full = pd.concat(samples, axis=1).sort_index()
full_path = OUTPUT_DIR / "cpg_methylation_table.tsv"
log(f"Aligned {len(full):,} CpGs. Writing {full_path.name}")

full.to_csv(full_path, sep="\t", na_rep=".")

# Rank CpGs for clustering
log(f"Saved {full_path.name}. Ranking CpGs for clustering")
metadata = full.index.to_frame(index=False)
metadata["variance"] = full.var(axis=1, ddof=1).to_numpy()
metadata = metadata.loc[(full.isna().sum(axis=1).to_numpy() <= MAX_MISSING) & np.isfinite(metadata["variance"])]
metadata = metadata.nlargest(MAX_FEATURES, "variance", keep="first")
metadata["cpg_id"] = "CpG:" + metadata["chrom"] + ":" + metadata["start"].astype(str) + "-" + metadata["end"].astype(str)
selected = full.reindex(pd.MultiIndex.from_frame(metadata[["chrom", "start", "end"]])).T
selected.index.name = "pat_id"
selected.columns = metadata["cpg_id"].tolist()

log(f"Selected {len(metadata):,} CpGs. Writing clustering outputs")

selected.to_csv(OUTPUT_DIR / "cpg_beta_matrix.tsv", sep="\t", na_rep="")
metadata[["cpg_id", "chrom", "start", "end", "variance"]].to_csv(
    OUTPUT_DIR / "cpg_metadata.tsv", sep="\t", index=False)
log("Saved cpg_beta_matrix.tsv and cpg_metadata.tsv")
