#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Rarefaction analysis of vOTU richness per sample. Subsamples the viral reads of
each sample at increasing depths, calculates the mean richness over repeated
subsamplings, and converts the depths from viral reads to total reads using the
viral fraction of each sample. For each subsampling iteration, also calculates
the slope of the last 10% of the curve.

"""

import numpy as np
import pandas as pd

# -----------------------------
# INPUT
# -----------------------------

READ_COUNTS_FILE = "reps_read_counts_samples_filtered.tsv"
METADATA_FILE = "sample_metadata.tsv"
SAMPLE_TABLE_FILE = "Supplementary_Table_1.xlsx"
SAMPLE_TABLE_SHEET = "Suppl.Table_1b"

# -----------------------------
# PARAMETERS
# -----------------------------

MIN_DEPTH = 0
MAX_DEPTH = 13833380
STEP_SIZE = 1000
ITERATIONS = 100
TAIL_FRACTION = 0.10
BASE_SEED = 12345

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_CURVES = "rarefaction_total_read_depths_summary.tsv"
OUTPUT_SLOPES = "tail_slopes_last10pct_per_iteration.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a log message
def log(msg):
    print(f"[INFO] {msg}", flush=True)


# loads sample ids from the metadata file
def load_sample_ids(meta_file):
    meta = pd.read_csv(meta_file, sep="\t")
    return meta["sample_id"].tolist()


# loads and matches ids in the read count table
def load_read_counts(file, sample_ids):
    df = pd.read_csv(file, sep="\t")

    missing = [s for s in sample_ids if s not in df.columns]
    if missing:
        raise ValueError(f"Samples not found in {file}: {missing}")

    return df[sample_ids].apply(pd.to_numeric, errors="coerce").fillna(0)


# loads the table with the number of viral reads and total reads per sample, calculates the fraction of viral reads per sample
def load_viral_fractions(file, sheet):
    reads = pd.read_excel(file, sheet_name=sheet)
    reads["viral_fraction"] = reads["viral_reads_final"] / reads["trimmed_reads"]
    return dict(zip(reads["sample_id"], reads["viral_fraction"]))


# repeatedly subsamples reads N-times (N = ITERATIONS) at each depth and counts number of vOTUs detected per iteration
def rarefy_sample(counts, depths, iterations, rng):
    counts_nz = counts[counts > 0].astype(np.int64)
    p = counts_nz / counts_nz.sum()

    richness = np.zeros((len(depths), iterations))
    for i, depth in enumerate(depths):
        for j in range(iterations):
            richness[i, j] = np.count_nonzero(rng.multinomial(int(depth), p))
    return richness


# calculates the slope of the increasing richness curve in the last 10% of the curve for each iteration
def calculate_tail_slopes(richness, total_depths):
    tail_idx = np.where(total_depths >= total_depths[-1] * (1 - TAIL_FRACTION))[0]
    if len(tail_idx) < 2:
        return np.zeros(richness.shape[1])

    first, last = tail_idx[0], tail_idx[-1]
    return (richness[last] - richness[first]) / (total_depths[last] - total_depths[first])


# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading sample metadata: {METADATA_FILE}")
    sample_ids = load_sample_ids(METADATA_FILE)

    log(f"Loading read-count matrix: {READ_COUNTS_FILE}")
    read_counts = load_read_counts(READ_COUNTS_FILE, sample_ids)

    log(f"Loading viral fractions: {SAMPLE_TABLE_FILE}")
    viral_fractions = load_viral_fractions(SAMPLE_TABLE_FILE, SAMPLE_TABLE_SHEET)

    missing = [s for s in sample_ids if s not in viral_fractions]
    if missing:
        raise ValueError(f"Samples not found in {SAMPLE_TABLE_FILE}: {missing}")

    all_curves = []
    all_slopes = []

    for i, sample in enumerate(sample_ids, 1):
        log(f"Analyzing {sample} ({i}/{len(sample_ids)})...")

        counts = read_counts[sample].to_numpy(dtype=np.int64)
        total_reads = int(counts.sum())
        upper = min(MAX_DEPTH, total_reads)

        if total_reads == 0 or upper < MIN_DEPTH:
            log(f"WARNING: skipped {sample}: no reads to subsample")
            continue

        depths = np.arange(MIN_DEPTH, upper + 1, STEP_SIZE, dtype=int)
        total_depths = depths / viral_fractions[sample]

        rng = np.random.default_rng(BASE_SEED + i)
        richness = rarefy_sample(counts, depths, ITERATIONS, rng)

        all_curves.append(pd.DataFrame({
            "depth": depths,
            "richness": richness.mean(axis=1),
            "sample_id": sample,
            "total_depth": total_depths,
        }))

        all_slopes.append(pd.DataFrame({
            "sample_id": sample,
            "iteration": np.arange(1, ITERATIONS + 1),
            "slope": calculate_tail_slopes(richness, total_depths),
        }))

    pd.concat(all_curves, ignore_index=True).to_csv(OUTPUT_CURVES, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_CURVES}")

    pd.concat(all_slopes, ignore_index=True).to_csv(OUTPUT_SLOPES, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_SLOPES}")

    log("Processing complete!")


if __name__ == "__main__":
    main()