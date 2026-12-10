#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Applies the detection criteria to the read count table. A vOTU is only counted as detected
in a sample if it has at least N reads and N breadth, defined in the parameters. 
Otherwise the read count is set to 0.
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

# reads the input and output files and parameters defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Filter vOTUs by min reads and breadth")
    p.add_argument("--samples", required=True, help="Read count table (vOTUs x samples)")
    p.add_argument("--breadth", required=True, help="Breadth of coverage table (vOTUs x samples)")
    p.add_argument("--out-filtered", required=True, help="Output filtered read count table")
    p.add_argument("--out-stats", required=True, help="Output TSV with the number of detections")
    p.add_argument("--min-reads", type=int, default=2, help="Minimum number of reads")
    p.add_argument("--min-breadth", type=float, default=0.0, help="Minimum breadth of coverage")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# sets the read count of vOTUs that do not satisfy the criteria to 0
def filter_counts(counts, breadth, min_reads, min_breadth):
    filtered = counts.copy()
    for sample in counts.columns:
        sample_breadth = breadth[sample].reindex(counts.index).fillna(0)
        not_detected = (counts[sample] < min_reads) | (sample_breadth < min_breadth)
        filtered.loc[not_detected, sample] = 0
    return filtered


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading read counts: {args.samples}")
    samples = pd.read_csv(args.samples, sep="\t").set_index("rep_contig")
    sample_cols = [c for c in samples.columns if c not in NON_SAMPLE_COLS]
    samples[sample_cols] = samples[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0).astype(int)
    log(f"Detected {len(sample_cols)} sample columns")

    log(f"Reading breadth: {args.breadth}")
    breadth = pd.read_csv(args.breadth, sep="\t").set_index("rep_contig")
    breadth = breadth.apply(pd.to_numeric, errors="coerce").fillna(0)

    missing = [s for s in sample_cols if s not in breadth.columns]
    if missing:
        raise ValueError(f"These samples are missing in the breadth table: {missing}")

    log(f"Applying min_reads={args.min_reads} and min_breadth={args.min_breadth}")
    samples[sample_cols] = filter_counts(samples[sample_cols], breadth, args.min_reads, args.min_breadth)
    samples.to_csv(args.out_filtered, sep="\t")

    n_detections = int((samples[sample_cols] > 0).sum().sum())
    pd.DataFrame({"step": ["after_read_breadth"], "vOTU_detections": [n_detections]}).to_csv(
        args.out_stats, sep="\t", index=False
    )
    log("Done")


if __name__ == "__main__":
    main()