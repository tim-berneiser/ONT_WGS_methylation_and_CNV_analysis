#!/usr/bin/env python3
"""Combine per-pair recovery and achieved-coverage tables"""
from pathlib import Path

import pandas as pd

ANALYSIS_DIR = Path("/path/to/analysis_results")
OUTPUT_DIR = ANALYSIS_DIR / "cnv_calling/sensitivity_analysis"

recovery_files = sorted((OUTPUT_DIR / "recovery_by_pair").glob("*.tsv"))
counts = pd.concat([pd.read_csv(path, sep="\t") for path in recovery_files], ignore_index=True)
events = pd.read_csv(OUTPUT_DIR.parent / "sample_cnv_summary.tsv", sep="\t", dtype={"sample": str, "chromosome": str})
events = events.dropna(subset=["event_id"])
recovery = counts.merge(events, on="event_id", how="left")
recovery.sort_values(["sample", "chromosome", "start", "target_coverage"]).to_csv(
    OUTPUT_DIR / "cnv_recovery_summary.tsv", sep="\t", index=False,
)

coverage_files = sorted((OUTPUT_DIR / "coverage_by_pair").glob("*.tsv"))
coverage = pd.concat(
    [pd.read_csv(path, sep="\t", dtype={"sample": str}) for path in coverage_files],
    ignore_index=True,
)
coverage.sort_values(["sample", "target_coverage", "seed"]).to_csv(
    OUTPUT_DIR / "downsampling_coverage.tsv", sep="\t", index=False,
)
