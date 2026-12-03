#!/usr/bin/env python3
"""Summarize ACE calls as contiguous CNVs with depth-inferred cytoband names."""
from pathlib import Path

import pandas as pd

RUN_DIR = Path("/path/to/project/data/processed/validation_run")
INPUT_DIR = RUN_DIR / "cnv_calling/single_calls"
RESULT_DIR = RUN_DIR / "cnv_calling"
CYTOBANDS = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz"

call_files = sorted(INPUT_DIR.glob("*/CNV_calls.tsv"))

cohort_calls = pd.concat(
    [
        pd.read_csv(path, sep="\t", dtype={"chr": str}).assign(sample=path.parent.name)
        for path in call_files
    ],
    ignore_index=True,
)
cohort_calls["chr"] = cohort_calls["chr"].str.removeprefix("chr")

bands = pd.read_csv(
    CYTOBANDS, sep="\t", header=None, names=["chr", "start", "end", "band", "stain"],
).sort_values(["chr", "start"])
bands["chr"] = bands["chr"].str.removeprefix("chr")

samples = cohort_calls[["sample"]].drop_duplicates()
calls = cohort_calls.sort_values(["sample", "chr", "start"])

# Allow an event to bridge contiguous NA bins, but split it at neutral bins or coordinate gaps.
locus = calls[["sample", "chr"]]
boundary = (locus.ne(locus.shift()).any(axis=1)
            | calls["start"].ne(calls["end"].shift() + 1)
            | calls["calls"].eq(0))
calls["block"] = boundary.cumsum()
called_bins = calls.loc[calls["calls"].notna() & calls["calls"].ne(0)].copy()
called_bins["direction"] = called_bins["calls"].lt(0).map({True: "loss", False: "gain"})
keys = called_bins[["block", "direction"]]
new_event = keys.ne(keys.shift()).any(axis=1)
called_bins["event_id"] = new_event.cumsum().map(lambda i: f"cnv_{i:04d}")
cohort_calls["event_id"] = called_bins["event_id"]
called_bins["new_segment"] = new_event | called_bins["segments"].ne(called_bins["segments"].shift())
events = called_bins.groupby("event_id", sort=False).agg(
    sample=("sample", "first"), chromosome=("chr", "first"),
    start=("start", "first"), end=("end", "last"), direction=("direction", "first"),
    ace_call=("calls", "first"), call_levels=("calls", "nunique"),
    n_segments=("new_segment", "sum"), n_called_bins=("bin", "size"),
).reset_index()
events.loc[events["call_levels"].gt(1), "ace_call"] = pd.NA

cnv_names = []
for event in events.itertuples(index=False):
    overlap = bands.loc[bands["chr"].eq(event.chromosome) & bands["start"].lt(event.end)
                        & bands["end"].gt(event.start - 1), "band"]
    first, last = overlap.iloc[0], overlap.iloc[-1]
    if event.direction == "loss":
        cnv_names.append(f"del({event.chromosome})({first}{last})")
    else:
        span = first if first == last else f"{first}-{last}"
        cnv_names.append(f"{event.chromosome}{span} gain")
events["cnv_name"] = cnv_names

summary = samples.merge(events, on="sample", how="left")
summary["status"] = summary["cnv_name"].notna().map({True: "cnv_detected", False: "no_cnv_detected"})
summary["cnv_name"] = summary["cnv_name"].fillna("No CNV detected")
columns = ["sample", "cnv_name", "status", "chromosome", "start", "end", "direction",
           "ace_call", "n_called_bins", "event_id", "n_segments"]
cohort_calls.to_csv(RESULT_DIR / "cohort.ace.calls.tsv", sep="\t", index=False)
summary[columns].to_csv(RESULT_DIR / "sample_cnv_summary.tsv", sep="\t", index=False)
