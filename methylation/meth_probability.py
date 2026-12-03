#!/usr/bin/env python3
"""
Extract CpG methylation probability from modkit
"""
import sys
import polars as pl
import argparse
from pathlib import Path

parser = argparse.ArgumentParser(
    description="Aggregate modkit extract full CpG methylation probabilities"
)
parser.add_argument(
    "--bed-out",
    type=Path,
    required=True,
    help="Output CpG aggregation table."
)
parser.add_argument(
    "--hist-out",
    type=Path,
    required=True,
    help="Mod_qual histogram TSV.",
)

args = parser.parse_args()

args.bed_out.parent.mkdir(parents=True, exist_ok=True)
args.hist_out.parent.mkdir(parents=True, exist_ok=True)

# Read modkit output
df = pl.read_csv(
    sys.stdin.buffer,
    separator="\t",
    columns=["chrom", "ref_position", "ref_mod_strand", "canonical_base",
             "mod_code", "mod_qual"],
    schema_overrides={
        "chrom": pl.Utf8,
        "ref_position": pl.Int64,
        "ref_mod_strand": pl.Utf8,
        "canonical_base": pl.Utf8,
        "mod_code": pl.Utf8,
        "mod_qual": pl.Float64,
    },
)

df = df.rename({"mod_qual": "methylation_probability"})

df = df.with_columns(
    pl.col("methylation_probability")
    .clip(0.0, 1.0)
    .alias("methylation_probability")
)

# Histogram table
hist_m = (
    df.filter(pl.col("mod_code") == "m").group_by("methylation_probability")
    .agg(pl.len().alias("n"))
    .sort("methylation_probability")
    .with_columns(
        (pl.col("n") / pl.col("n").sum()).alias("fraction")
    )
)

# Filter for methylation sites and m modification (no hm)
df = df.filter(
    (pl.col("chrom") != ".")
    & (pl.col("canonical_base") == "C")
    & (pl.col("mod_code") == "m")
    & (pl.col("ref_position") >= 0)
    & (pl.col("ref_mod_strand").is_in(["+", "-"]))
)

# Compute dyad start
df = df.with_columns(
    pl.when(pl.col("ref_mod_strand") == "+")
    .then(pl.col("ref_position"))
    .otherwise(pl.col("ref_position") - 1)
    .alias("start")
)
df = df.filter(pl.col("start") >= 0)

df = df.filter(
    (pl.col("methylation_probability") < 0.3) | (pl.col("methylation_probability") > 0.7)
)

# Aggregate number of reads, and expected methylation probability
agg = df.group_by("chrom", "start").agg(
    pl.len().alias("n"),                                                                                            # number of reads
    pl.col("methylation_probability").sum().alias("sum_p"),                                                         # expected number of methylated reads
    (pl.col("methylation_probability") * pl.col("methylation_probability")).sum().alias("sum_p2"),                  # sum of squared probabilities
    (pl.col("methylation_probability") * (1.0 - pl.col("methylation_probability"))).sum().alias("sum_p1mp"),        # sum of per-read Bernoulli uncertainty
    (pl.col("methylation_probability") > 0.7).sum().alias("n_methylated_bases_count")                               # modkit style methylated bases count (binary)
)

# Sort by chrom, start
agg = agg.sort("chrom", "start")

# Compute derived statistics
agg = agg.with_columns(
    (pl.col("sum_p") / pl.col("n")).alias("mu"),                                                # Average methylation probability at CpG site
    (pl.col("sum_p1mp") / pl.col("n")).alias("avg_bernoulli_uncertainty"),                      # Average per-read Bernoulli uncertainty
)
agg = agg.with_columns(
    (1 - (pl.col("avg_bernoulli_uncertainty") * 4)).alias("agg_quality_score")                  # Avg per-read Bernoulli uncertainty transformed to scale 0-1 (uncertain-certain)
)
agg = agg.with_columns(
    (pl.col("sum_p2") / pl.col("n") - pl.col("mu") * pl.col("mu")).alias("between_read_var"),   # Between read variance
)
agg = agg.with_columns(                                                                         # Clip floating point errors
    pl.when((pl.col("between_read_var") < 0) & (pl.col("between_read_var").abs() < 1e-15))
    .then(pl.lit(0.0))
    .otherwise(pl.col("between_read_var"))
    .alias("between_read_var"),
)
agg = agg.with_columns(
    pl.col("between_read_var").sqrt().alias("sd"),
    (pl.col("sum_p1mp").sqrt() / pl.col("n")).alias("se"),
    (pl.col("mu") * (1.0 - pl.col("mu"))).alias("total"),
)
agg = agg.with_columns(
    pl.when(pl.col("total") > 0)
    .then(pl.col("between_read_var") / pl.col("total"))
    .otherwise(pl.lit(float("nan")))
    .alias("hf"),
    pl.when(pl.col("total") > 0)
    .then(pl.col("avg_bernoulli_uncertainty") / pl.col("total"))
    .otherwise(pl.lit(float("nan")))
    .alias("uf"),
)

# Build final output columns
out = agg.select(
    pl.col("chrom"),
    pl.col("start"),
    (pl.col("start") + 2).alias("end"),
    pl.lit(".").alias("name"),
    (pl.col("mu") * 1000).round(0).cast(pl.Int64).alias("score"),
    pl.lit(".").alias("strand"),
    pl.col("n").alias("n_reads"),
    pl.col("sum_p").alias("expected_methylated_reads"),
    pl.col("mu").alias("mean_prob"),
    pl.col("avg_bernoulli_uncertainty").alias("avg_bernoulli_uncertainty"),
    pl.col("between_read_var").alias("between_read_var"),
    pl.col("sd").alias("sd_read_prob"),
    pl.col("se").alias("se_mean_bernoulli_uncertainty"),
    pl.col("hf").alias("heterogeneity_fraction"),
    pl.col("uf").alias("uncertainty_fraction"),
    pl.col("agg_quality_score").alias("agg_quality_score"),
    pl.col("n_methylated_bases_count").alias("n_methylated_bases_count")
)

# Convert NaN to null
FLOAT_COLS = [
    "expected_methylated_reads", "mean_prob", "avg_bernoulli_uncertainty",
    "between_read_var", "sd_read_prob", "se_mean_bernoulli_uncertainty",
    "heterogeneity_fraction", "uncertainty_fraction", "agg_quality_score"
]
out = out.with_columns(
    pl.when(pl.col(c).is_nan()).then(None).otherwise(pl.col(c)).alias(c)
    for c in FLOAT_COLS
)

# Write header + data
out.write_csv(args.bed_out, separator="\t", float_precision=6, null_value="nan")

# Write histogram table(s)
hist_m.write_csv(args.hist_out, separator="\t", float_precision=6, null_value="nan")