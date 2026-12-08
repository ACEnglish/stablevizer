"""
tr_anomaly_pvalues.py

Assign a p-value to each tandem-repeat (TR) region for whether its
long-read spanning-read count is anomalously high or low, so the
p-values can be fed into comb-p (https://github.com/brentp/combined-pvalues)
for spatial (Stouffer-Liptak) combination.

INPUT
    A tab-separated file, no header, 4 columns:
        chrom   start   end   count
    where `count` is the number of long reads that fully span the region.

WHY NOT JUST TEST AGAINST ONE GLOBAL AVERAGE
    For spanning reads, the *expected* count is a strong, roughly
    monotonic function of region length: a longer TR requires a longer
    read to span it, so fewer reads qualify, independent of copy number.
    So "expected coverage" here isn't a single constant (like 50x) --
    it's a curve of expected-count-vs-length. We estimate that curve
    directly from the data (robustly, so real anomalies don't drag it
    around), then test each region's observed count against the
    expected count *for its own length*.

METHOD
    1. Bin regions into quantile-sized bins by length.
    2. Within each bin, take the median count as the "expected" count,
       and a MAD-based robust variance as the local spread. This is
       robust to the (hopefully rare) true anomalies sitting inside a
       bin -- outliers barely move a median/MAD, whereas they would
       distort a mean/SD.
    3. Turn (median, robust variance) into a Negative Binomial mean/
       dispersion pair via method of moments. Falls back to Poisson
       when a bin shows no excess variance (robust var <= mean).
    4. Linearly interpolate expected mean & dispersion across bins so
       each region gets a smooth length -> (mu, alpha) lookup instead
       of a step function.
    5. Compute a two-sided NB (or Poisson) p-value per region, plus a
       'direction' flag (low/high) for post-hoc labeling of expansions
       vs. contractions/dropout after comb-p merges regions.

This is intentionally a "good enough to flag suspect regions" model,
not a calibrated CNV caller -- it deliberately skips GC/mappability
correction, dispersion shrinkage across bins, etc. Those are easy
follow-ons if you find you need them.
"""

import numpy as np
import pandas as pd
from scipy.stats import nbinom, poisson, norm


def read_regions(path):
    df = pd.read_csv(path, sep="\t", header=None,
                      names=["chrom", "start", "end", "count"])
    df["length"] = df["end"] - df["start"]
    return df


def fit_expected_by_length(df, min_per_bin=50, n_bins=None):
    """
    Estimate expected spanning-read count and NB dispersion as a
    function of region length, using quantile bins of length.

    min_per_bin: rough target regions-per-bin. Bigger bins -> more
    stable median/MAD estimates but coarser resolution of how the
    length -> count curve changes. ~50-200 is a reasonable range;
    tune down if you have a small TR catalog, up if you have a very
    large one (e.g. genome-wide, 10^5-10^6 loci).
    """
    d = df.sort_values("length").reset_index(drop=True)
    n = len(d)
    if n_bins is None:
        n_bins = max(5, n // min_per_bin)

    bin_id = pd.qcut(d["length"], q=n_bins, duplicates="drop")
    grouped = d.groupby(bin_id, observed=True)["count"]

    stats = grouped.agg(
        med_count="median",
        n="size",
    ).reset_index(drop=True)
    stats["med_length"] = d.groupby(bin_id, observed=True)["length"].median().to_numpy()
    stats["mad_count"] = grouped.apply(
        lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))
    ).to_numpy()

    mu = stats["med_count"].to_numpy(dtype=float)
    var = stats["mad_count"].to_numpy(dtype=float) ** 2

    # NB parameterization: var = mu + alpha * mu^2  =>  alpha = (var - mu) / mu^2
    with np.errstate(divide="ignore", invalid="ignore"):
        alpha = np.where(mu > 0, (var - mu) / np.maximum(mu, 1e-9) ** 2, np.nan)
    alpha = np.clip(alpha, 0, None)  # dispersion can't be negative
    stats["alpha"] = alpha

    return stats.sort_values("med_length").reset_index(drop=True)


def assign_expected(df, bin_stats):
    """Interpolate expected mean & dispersion at each region's own length."""
    x = bin_stats["med_length"].to_numpy()
    mu_y = bin_stats["med_count"].to_numpy()
    alpha_y = bin_stats["alpha"].to_numpy()

    out = df.copy()
    out["expected"] = np.interp(out["length"], x, mu_y)
    out["alpha"] = np.interp(out["length"], x, alpha_y)
    return out


def nb_pvalue(k, mu, alpha, eps=1e-8):
    """
    Two-sided p-value for observed count k under NB(mean=mu, dispersion=alpha).
    Falls back to Poisson when alpha ~ 0 (no excess variance detected in
    that length bin). Returns (p_two_sided, direction).
    """
    if not np.isfinite(mu) or mu <= 0:
        return np.nan, "untestable"  # e.g. bin where even normal regions get 0 reads

    if alpha < eps:
        dist = poisson(mu)
    else:
        r = 1.0 / alpha
        p = 1.0 / (1.0 + alpha * mu)
        dist = nbinom(r, p)

    p_low = dist.cdf(k)        # P(X <= k)
    p_high = dist.sf(k - 1)    # P(X >= k)
    p_two = min(1.0, 2 * min(p_low, p_high))
    direction = "low" if k < mu else ("high" if k > mu else "mid")
    return p_two, direction


def zscore_pvalue_log1p(k, mu, sd, eps=1e-8):
    """
    Quick-and-dirty alternative to nb_pvalue: z-test on log1p(count)
    using the bin's robust center/spread on the log1p scale. Cheaper,
    and fine once counts are moderately large (roughly >20-30), but
    behaves worse than the NB test at very low counts (0,1,2 reads),
    which for TRs are often exactly the anomalies you care about
    (e.g. an expansion with zero spanning reads). Kept here mainly as
    a fast sanity check against the NB p-values, not as the primary
    test.
    """
    if not np.isfinite(mu) or mu <= 0 or sd < eps:
        return np.nan
    z = (np.log1p(k) - np.log1p(mu)) / sd
    return 2 * norm.sf(abs(z))


def call_pvalues(df, min_per_bin=50):
    bin_stats = fit_expected_by_length(df, min_per_bin=min_per_bin)
    df = assign_expected(df, bin_stats)

    results = df.apply(
        lambda row: nb_pvalue(row["count"], row["expected"], row["alpha"]),
        axis=1, result_type="expand",
    )
    df[["pvalue", "direction"]] = results
    return df, bin_stats


def write_combp_input(df, path):
    """
    Write the sorted, comb-p-ready BED: #chrom, start, end, pvalue.
    (Diagnostic columns like count/expected/direction are dropped here
    so the file matches comb-p's simple 4-column expectation; keep the
    full table separately for your own QC / labeling after the fact.)
    """
    core = (
        df.dropna(subset=["pvalue"])
          .sort_values(["chrom", "start"])
          [["chrom", "start", "end", "pvalue"]]
          .rename(columns={"chrom": "#chrom"})
    )
    core.to_csv(path, sep="\t", index=False)
    return core


if __name__ == "__main__":
    import sys
    import os
    import argparse

    in_path, out_prefix = sys.argv[1:]
    df = read_regions(in_path)
    df, bin_stats = call_pvalues(df, min_per_bin=50)

    write_combp_input(df, out_prefix + ".pvals.combp.bed")
    df.to_csv(out_prefix + ".pvals.full.tsv", sep="\t", index=False)

    n_untestable = df["pvalue"].isna().sum()
    print(f"{len(df)} regions, {n_untestable} untestable "
          f"(length bin with 0 expected spanning reads)")
    print("Wrote tr_pvals.combp.bed (for comb-p) and tr_pvals.full.tsv (for QC)")
