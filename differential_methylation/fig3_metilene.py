#!/usr/bin/env python3
"""HC vs MF DMR with metilene3"""
import csv
import heapq
import re
from contextlib import ExitStack
from itertools import groupby
from pathlib import Path

RUN_DIR = Path("/path/to/project/data/processed/validation_run")
BED_DIR = RUN_DIR / "inputs/bed_files"
RESULT_DIR = RUN_DIR / "metilene/hc_vs_mf"
INPUT_DIR = RESULT_DIR / "input_from_beds"
MANIFEST = RUN_DIR / "analysis_manifest.tsv"


def records(handle, sample_index):
    for row in csv.DictReader(handle, delimiter="\t"):
        chrom = row["chrom"]
        if not re.fullmatch(r"chr[0-9]+", chrom):
            continue
        reads = int(row["n_reads"])
        if reads:
            pos = int(row["start"]) + 1
            beta = int(row["n_methylated_bases_count"]) / reads
            yield chrom, pos, sample_index, beta


def merge_beds(beds, output):
    """Merge sorted CpG BEDs into a matrix indexed by one-based C position."""
    with ExitStack() as stack, output.open("w", newline="") as handle:
        streams = [records(stack.enter_context(path.open()), i) for i, (_, path) in enumerate(beds)]
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["chr", "pos", *[sample for sample, _ in beds]])
        for (chrom, pos), rows in groupby(heapq.merge(*streams), key=lambda row: row[:2]):
            values = ["."] * len(beds)
            for _, _, sample_index, beta in rows:
                values[sample_index] = beta
            writer.writerow([chrom, pos, *values])


beds = [(path.name.removesuffix("_cpg_probability.bed"), path)
        for path in BED_DIR.glob("*_cpg_probability.bed")]
with MANIFEST.open() as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
labels = {row["pat_id"]: row["group"] for row in rows}
order = {row["pat_id"]: i for i, row in enumerate(rows)}
beds.sort(key=lambda item: order[item[0]])
groups = [(sample, labels[sample]) for sample, _ in beds]

RESULT_DIR.mkdir(parents=True, exist_ok=False)
INPUT_DIR.mkdir()
merge_beds(beds, INPUT_DIR / "methylation_table.tsv")
with (INPUT_DIR / "sample_type.tsv").open("w", newline="") as handle:
    csv.writer(handle, delimiter="\t", lineterminator="\n").writerows([["ID", "Group"], *groups])
