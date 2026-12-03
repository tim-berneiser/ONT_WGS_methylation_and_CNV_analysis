#!/usr/bin/env python3
import argparse
import os
os.environ["POLARS_MAX_THREADS"] = "1"

from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import polars as pl
from sklearn.cluster import AgglomerativeClustering
import rpy2.robjects as ro
from rpy2.robjects import default_converter, numpy2ri
from rpy2.robjects.conversion import localconverter
from rpy2.robjects.packages import importr

parser = argparse.ArgumentParser(description="Run RSKC consensus clustering")
parser.add_argument("--input-matrix", type=Path, required=True)
parser.add_argument("--feature-metadata", type=Path, required=True)
parser.add_argument("--output-dir", type=Path, required=True)
parser.add_argument("--num-features", type=int, default=10000)
parser.add_argument("--ncl", type=int, default=3)
parser.add_argument("--iterations", type=int, default=1000)
parser.add_argument("--alpha", type=float, default=0.0)
parser.add_argument("--l1", type=float, default=12.0)
parser.add_argument("--seed", type=int, default=1)
args = parser.parse_args()


def run_one_rskc(data_mat, pat_ids, feature_names, indices, ncl, alpha, l1):
    subsample_data = np.ascontiguousarray(data_mat[indices])
    subsample_pat_ids = pat_ids[indices]
    with localconverter(default_converter + numpy2ri.converter):
        data_mat_r = ro.conversion.py2rpy(subsample_data)
    fit = rskc.RSKC(data_mat_r, ncl=int(ncl), alpha=float(alpha), L1=float(l1))
    labels = np.asarray(fit.rx2("labels"), dtype=int).reshape(-1)
    weights = np.asarray(fit.rx2("weights"), dtype=float).reshape(-1)
    if int(np.floor(len(subsample_pat_ids) * alpha)) == 0:
        o_e_indices = o_w_indices = np.empty(0, dtype=int)
    else:
        o_e_indices = np.asarray(fit.rx2("oE"), dtype=int).reshape(-1) - 1
        o_w_indices = np.asarray(fit.rx2("oW"), dtype=int).reshape(-1) - 1
    positive = (pd.DataFrame({"feature": feature_names, "weight": weights})
                .query("weight > 0").sort_values("weight", ascending=False).reset_index(drop=True))
    return labels, positive, subsample_pat_ids[o_e_indices], subsample_pat_ids[o_w_indices]


def calculate_consensus_matrix(labels, pat_ids):
    observed = labels != -1
    jointly_observed = observed[:, None, :] & observed[None, :, :]
    same_cluster = labels[:, None, :] == labels[None, :, :]
    consensus = np.sum(same_cluster & jointly_observed, axis=2) / np.sum(jointly_observed, axis=2)
    return pd.DataFrame(consensus, index=pat_ids, columns=pat_ids)


def get_consensus_clusters(consensus, n_clusters):
    model = AgglomerativeClustering(n_clusters=n_clusters, metric="precomputed", linkage="average")
    labels = model.fit_predict(1 - consensus.to_numpy()) + 1
    return pd.DataFrame({"pat_id": consensus.index, "cluster": labels})


rskc = importr("RSKC")
subsample_rng = np.random.default_rng(args.seed)
ro.r["set.seed"](args.seed)
args.output_dir.mkdir(parents=True, exist_ok=True)

feature_names = pd.read_csv(args.feature_metadata, sep="\t", usecols=["cpg_id"],
                            nrows=args.num_features)["cpg_id"].to_numpy(dtype=str)
input_frame = pl.read_csv(
    args.input_matrix, separator="\t", columns=["pat_id", *feature_names],
    null_values=["", "NA", "."],
    schema_overrides={"pat_id": pl.String, **{feature: pl.Float64 for feature in feature_names}},
)
pat_ids = np.asarray(input_frame["pat_id"].to_list(), dtype=str)
data_mat = np.ascontiguousarray(input_frame.drop("pat_id").to_numpy(), dtype=np.float64)
subsample_size = round(0.8 * len(pat_ids))
labels_matrix = np.full((len(pat_ids), args.iterations), -1, dtype=np.int32)
positive_feature_frames = []
o_e_counts, o_w_counts = Counter(), Counter()

for iteration in range(args.iterations):
    indices = subsample_rng.choice(len(pat_ids), size=subsample_size, replace=False)
    labels, features, trimmed_o_e, trimmed_o_w = run_one_rskc(
        data_mat, pat_ids, feature_names, indices, args.ncl, args.alpha, args.l1,
    )
    labels_matrix[indices, iteration] = labels
    positive_feature_frames.append(features.assign(run=f"run_{iteration}"))
    o_e_counts.update(trimmed_o_e)
    o_w_counts.update(trimmed_o_w)
    completed = iteration + 1
    if completed % 100 == 0:
        print(f"RSKC iterations: {completed}/{args.iterations}", flush=True)

final_consensus_matrix = calculate_consensus_matrix(labels_matrix, pat_ids)
final_consensus_clusters = get_consensus_clusters(final_consensus_matrix, args.ncl)
sample_trimming_fractions = pd.DataFrame({
    "pat_id": pat_ids,
    "oE_fraction": [o_e_counts.get(sample, 0) / args.iterations for sample in pat_ids],
    "oW_fraction": [o_w_counts.get(sample, 0) / args.iterations for sample in pat_ids],
})
positive_feature_weights = pd.concat(positive_feature_frames, ignore_index=True)[["run", "feature", "weight"]]
positive_feature_summary = positive_feature_weights.groupby("feature", as_index=False).agg(
    n_positive_runs=("run", "nunique"), mean_positive_weight=("weight", "mean"),
    median_positive_weight=("weight", "median"), min_positive_weight=("weight", "min"),
    max_positive_weight=("weight", "max"),
)
positive_feature_summary["fraction_positive_runs"] = positive_feature_summary["n_positive_runs"] / args.iterations
positive_feature_summary = positive_feature_summary.sort_values(
    ["n_positive_runs", "mean_positive_weight"], ascending=False,
).reset_index(drop=True)
run_parameters = pd.DataFrame([{
    "input_matrix": str(args.input_matrix), "feature_metadata": str(args.feature_metadata),
    "num_features": args.num_features, "ncl": args.ncl, "iterations": args.iterations,
    "alpha": args.alpha, "l1": args.l1, "seed": args.seed, "n_samples": len(pat_ids),
}])

for filename in ("consensus_clusters_raw.tsv", "consensus_clusters.tsv"):
    final_consensus_clusters.to_csv(args.output_dir / filename, sep="\t", index=False)
final_consensus_matrix.to_csv(args.output_dir / "consensus_matrix.tsv", sep="\t", index_label="pat_id")
sample_trimming_fractions.to_csv(args.output_dir / "sample_trimming_fractions.tsv", sep="\t", index=False)
positive_feature_weights.to_csv(args.output_dir / "positive_feature_weights.tsv", sep="\t", index=False)
positive_feature_summary.to_csv(args.output_dir / "positive_feature_summary.tsv", sep="\t", index=False)
run_parameters.to_csv(args.output_dir / "run_parameters.tsv", sep="\t", index=False)
