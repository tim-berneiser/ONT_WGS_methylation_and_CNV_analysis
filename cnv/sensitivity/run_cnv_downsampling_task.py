#!/usr/bin/env python3
"""Run all 100 resamplings for one BAM and one target depth"""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys
import pandas as pd

RUN_DIR = Path("/path/to/project/data/processed/validation_run")
COHORT_CALLS = RUN_DIR / "cnv_calling/cohort.ace.calls.tsv"
COVERAGE_FILE = RUN_DIR / "coverage_qc/sample_metrics.tsv"
OUTPUT_DIR = RUN_DIR / "cnv_calling/sensitivity_analysis"
ACE_SCRIPT = Path(__file__).resolve().parents[1] / "calculate_cnvs_ace_1000kbp.R"
SEEDS = range(100)


bam = Path(sys.argv[1])
target = float(sys.argv[2])
sample = bam.parent.name
reference = pd.read_csv(
    COHORT_CALLS, sep="\t", dtype={"sample": str},
    usecols=["sample", "bin", "calls", "event_id"],
)
reference = reference.loc[reference["sample"].eq(sample) & reference["event_id"].notna()]
if reference.empty:
    sys.exit(0)
coverage = pd.read_csv(COVERAGE_FILE, sep="\t", dtype={"sample": str})
original_depth = coverage.loc[coverage["sample"].eq(sample), "mean_coverage"].item()
if target > original_depth:
    sys.exit(0)

sampling_fraction = str(target / original_depth)
supporting_bin_counts = reference.groupby("event_id").size()
recovered_seeds = pd.Series(0, index=supporting_bin_counts.index)
coverage_rows = []
threads = str(max(0, int(os.environ.get("SLURM_CPUS_PER_TASK", "8")) - 1))
for seed in SEEDS:
    print(f"{sample}: {target}x, seed {seed}", flush=True)
    with TemporaryDirectory(prefix=f"{sample}_", dir="/tmp") as directory:
        work = Path(directory)
        sampled = work / f"{sample}.bam"
        subprocess.run(["samtools", "view", "-@", threads, "-b",
                        "--subsample", sampling_fraction, "--subsample-seed", str(seed),
                        "-o", sampled, bam], check=True)
        subprocess.run(["samtools", "index", "-@", threads, sampled], check=True)
        subprocess.run(["mosdepth", "--threads", threads, "--no-per-base", "--mapq", "20",
                        work / "coverage", sampled], check=True)
        subprocess.run(["Rscript", ACE_SCRIPT, work, sampled, sample], check=True, cwd=work)

        depths = pd.read_csv(work / "coverage.mosdepth.summary.txt", sep="\t", index_col="chrom")
        coverage_rows.append(dict(sample=sample, target_coverage=target, seed=seed,
                                    achieved_coverage=depths.at["total", "mean"]))

        calls = pd.read_csv(work / "CNV_calls.tsv", sep="\t", usecols=["bin", "calls"], index_col="bin")
        sampled_calls = reference["bin"].map(calls["calls"])
        # A positive product means both calls are gains or both are losses.
        same_direction = (reference["calls"] * sampled_calls).gt(0)
        retained_bins = same_direction.groupby(reference["event_id"]).sum()
        recovered = retained_bins / supporting_bin_counts >= 0.80
        recovered_seeds += recovered.astype(int)

recovery = recovered_seeds.reset_index(name="n_recovered_80pct")
recovery["target_coverage"] = target
recovery["n_seeds"] = len(SEEDS)
for folder in ("recovery_by_pair", "coverage_by_pair"):
    (OUTPUT_DIR / folder).mkdir(parents=True, exist_ok=True)
filename = f"{sample}_{target:g}x.tsv"
recovery.to_csv(OUTPUT_DIR / "recovery_by_pair" / filename, sep="\t", index=False)
pd.DataFrame(coverage_rows).to_csv(OUTPUT_DIR / "coverage_by_pair" / filename, sep="\t", index=False)
