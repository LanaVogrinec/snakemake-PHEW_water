#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Calculates pairwise Bray-Curtis dissimilarities between the samples of each
location, together with the time difference in days between the two samples
of each pair. Tests whether the dissimilarity follows a yearly cycle by
fitting a harmonic (sin/cos) regression and assessing its significance with a 
permutation test. Runs once with all timepoints and once without July 2024.

"""

import os
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.spatial.distance import pdist, squareform

# -----------------------------
# INPUT
# -----------------------------

TPM_FILE = "tpm_long.tsv"
METADATA_FILE = "sample_metadata.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

LOCATIONS = ["US", "DS1", "DS2", "EFF"]
N_PERM = 999

MODELS = {
    "all_timepoints": [],
    "without_July2024": [(2024, 7)],
}

MONTH_MAP = {
    "january": 1, "february": 2, "march": 3, "april": 4, "may": 5, "june": 6,
    "july": 7, "august": 8, "september": 9, "october": 10, "november": 11, "december": 12,
}

# -----------------------------
# OUTPUT
# -----------------------------

OUTDIR = "braycurtis_time_decay"
OUTPUT_STATS = "harmonic_stats.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)


# reads sample metadata and turns month names into numbers
def load_metadata(meta_file):
    meta = pd.read_csv(meta_file, sep="\t", dtype=str)
    meta["year"] = meta["year"].astype(int)
    meta["month_num"] = meta["month"].str.lower().map(MONTH_MAP)
    return meta[["sample_id", "location_id", "year", "month_num"]]


# calculates Bray-Curtis dissimilarity between every pair of samples
def bray_matrix(wide):
    dist = squareform(pdist(wide.values, metric="braycurtis"))
    return pd.DataFrame(dist, index=wide.index, columns=wide.index)


# adds the time difference (in days) for each pair of samples
def add_time(df, meta):
    df = df.merge(meta, left_on="sample_1", right_on="sample_id").rename(
        columns={"year": "year_1", "month_num": "month_1"}).drop(columns=["sample_id"])
    df = df.merge(meta, left_on="sample_2", right_on="sample_id").rename(
        columns={"year": "year_2", "month_num": "month_2"}).drop(columns=["sample_id"])

    time_index_1 = df["year_1"] * 12 + df["month_1"]
    time_index_2 = df["year_2"] * 12 + df["month_2"]
    df["time_diff_days"] = abs(time_index_2 - time_index_1) * 30.44
    return df


# builds a table of all samples pairs per location with Bray-Curtis dissimilarity and time difference
def build_pairwise(df, meta, loc):
    df = df.merge(meta, on="sample_id")
    df = df[df["location_id"] == loc]

    wide = df.pivot_table(index="sample_id", columns="rep_contig", values="tpm", fill_value=0)
    wide = np.sqrt(wide)

    log(f"{loc}: {wide.shape[0]} samples, {wide.shape[1]} vOTUs")

    bc = bray_matrix(wide)
    bc.index.name = "sample_1"
    long = bc.reset_index().melt(id_vars="sample_1", var_name="sample_2", value_name="bray_curtis")
    long = long[long["sample_1"] < long["sample_2"]]
    long = add_time(long, meta)

    return long[["sample_1", "sample_2", "bray_curtis", "time_diff_days",
                 "year_1", "month_1", "year_2", "month_2"]]


# removes all pairs that include a sample from July 2024 (for without_July2024 model)
def exclude_months(pairs, months_to_exclude):
    to_drop = pd.Series(False, index=pairs.index)
    for year, month in months_to_exclude:
        to_drop |= (pairs["year_1"] == year) & (pairs["month_1"] == month)
        to_drop |= (pairs["year_2"] == year) & (pairs["month_2"] == month)
    return pairs[~to_drop]


# fits the yearly cycle to pairwise dissimilarity and calculates statistical parameters
def harmonic_test(pairs, n_perm, rng):
    df = pairs.dropna().copy()
    if len(df) < 3:
        return None

    df["sin_t"] = np.sin(2 * np.pi * df["time_diff_days"] / 365.25)
    df["cos_t"] = np.cos(2 * np.pi * df["time_diff_days"] / 365.25)

    X = sm.add_constant(df[["sin_t", "cos_t"]])
    y = df["bray_curtis"].values
    model = sm.OLS(y, X).fit()
    f_obs = model.fvalue

    pair_samples = np.concatenate([df["sample_1"].values, df["sample_2"].values])
    pair_times = np.concatenate([(df["year_1"] * 12 + df["month_1"]).values,
                                 (df["year_2"] * 12 + df["month_2"]).values])
    sample_time = pd.Series(pair_times, index=pair_samples).groupby(level=0).first()
    samples = sample_time.index
    t_vals = sample_time.values.astype(float)
    idx_1 = samples.get_indexer(df["sample_1"].values)
    idx_2 = samples.get_indexer(df["sample_2"].values)

    perm_f = np.zeros(n_perm)
    for i in range(n_perm):
        perm_t = rng.permutation(t_vals)
        perm_time = np.abs(perm_t[idx_1] - perm_t[idx_2]) * 30.44
        Xp = sm.add_constant(pd.DataFrame({
            "sin_t": np.sin(2 * np.pi * perm_time / 365.25),
            "cos_t": np.cos(2 * np.pi * perm_time / 365.25),
        }))
        perm_f[i] = sm.OLS(y, Xp).fit().fvalue

    p_value = (np.sum(perm_f >= f_obs) + 1) / (n_perm + 1)
    amplitude = np.sqrt(model.params["sin_t"] ** 2 + model.params["cos_t"] ** 2)

    return {
        "mean_bray_curtis": df["bray_curtis"].mean(),
        "median_bray_curtis": df["bray_curtis"].median(),
        "sd_bray_curtis": df["bray_curtis"].std(),
        "amplitude": amplitude,
        "R2": model.rsquared,
        "F": f_obs,
        "p_value": p_value,
        "n_pairs": len(df),
    }


# -----------------------------
# MAIN
# -----------------------------

def main():
    os.makedirs(OUTDIR, exist_ok=True)
    rng = np.random.default_rng()

    log(f"Reading sample metadata: {METADATA_FILE}")
    meta = load_metadata(METADATA_FILE)

    log(f"Reading abundance table: {TPM_FILE}")
    df = pd.read_csv(TPM_FILE, sep="\t")

    pairwise = {}
    for loc in LOCATIONS:
        log(f"Calculating Bray-Curtis dissimilarities: {loc}")
        pairwise[loc] = build_pairwise(df, meta, loc)

    results = []
    for model_name, months_to_exclude in MODELS.items():
        for loc in LOCATIONS:
            log(f"Running {model_name}: {loc}")
            pairs = exclude_months(pairwise[loc], months_to_exclude)

            output_path = os.path.join(OUTDIR, f"{loc}_pairwise_bc_{model_name}.tsv")
            pairs.to_csv(output_path, sep="\t", index=False)
            log(f"Output written to: {output_path} ({len(pairs):,} pairs)")

            res = harmonic_test(pairs, N_PERM, rng)
            if res is None:
                log(f"Skipped {loc}: not enough sample pairs.")
                continue

            results.append({"location_id": loc, "model": model_name, **res})

    output_path = os.path.join(OUTDIR, OUTPUT_STATS)
    pd.DataFrame(results).to_csv(output_path, sep="\t", index=False)
    log(f"Output written to: {output_path}")
    log("Processing complete!")


if __name__ == "__main__":
    main()