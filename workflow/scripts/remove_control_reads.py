#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Removes carry-over reads from the samples which were processed on the same column.
For each sample, the read count of every vOTU in the matched carry-over control is subtracted from
the read count in the sample. Only samples with positive carry-over controls are included.
"""

import argparse
import pandas as pd

# -----------------------------
# PARAMETERS
# -----------------------------

NON_SAMPLE_COLS = ["rep_contig", "cluster_id", "rep_contig_length", "singleton"]

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads input and output files defined in the Snakemake rule 
def parse_args():
    p = argparse.ArgumentParser(description="Remove carry-over reads using rep_contig matching")
    p.add_argument("--samples", required=True, help="Read count table of the samples")
    p.add_argument("--carryovers", required=True, help="Read count table of the carry-over controls")
    p.add_argument("--mapping", required=True, help="TSV with columns sample and carry_over")
    p.add_argument("--out-filtered", required=True, help="Output read count table without carry-over reads")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# reads the read count table
def load_counts(path):
    df = pd.read_csv(path, sep="\t").set_index("rep_contig")
    sample_cols = [c for c in df.columns if c not in NON_SAMPLE_COLS]
    df[sample_cols] = df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0).astype(int)
    return df

# substracts read counts of matched carry-over controls frome ach sample and sets negative counts to 0
def subtract_carryover(samples, carryovers, mapping):
    out = samples.copy()
    for sample, carry_over in zip(mapping["sample"], mapping["carry_over"]):
        if sample not in out.columns or carry_over not in carryovers.columns:
            log(f"WARNING: {sample} / {carry_over} not found in the count tables, skipped")
            continue
        carry_counts = carryovers[carry_over].reindex(out.index).fillna(0)
        out[sample] = (out[sample] - carry_counts).clip(lower=0)
    return out


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading samples: {args.samples}")
    samples = load_counts(args.samples)

    log(f"Reading carry-over controls: {args.carryovers}")
    carryovers = load_counts(args.carryovers)

    mapping = pd.read_csv(args.mapping, sep="\t")

    log("Subtracting carry-over reads")
    filtered = subtract_carryover(samples, carryovers, mapping)
    filtered.reset_index().to_csv(args.out_filtered, sep="\t", index=False)
    log("Done")


if __name__ == "__main__":
    main()