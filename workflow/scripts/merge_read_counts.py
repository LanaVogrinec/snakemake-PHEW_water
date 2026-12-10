#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Merges the per-sample CoverM read counts into one table with one row per vOTU and one column 
per sample. In "samples" mode the river and effluent samples are merged, in "controls" mode 
the negative controls and the carry-over controls are merged into two separate tables. 
"""

import argparse
import pandas as pd

# -----------------------------
# PARAMETERS
# -----------------------------

KEEP_COLS = ["rep_contig", "cluster_id", "rep_contig_length", "singleton"]

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads input and output files and parameters defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Merge per-sample CoverM read counts into count tables")
    p.add_argument("--viral-reps", required=True, help="Representatives table (cluster_representatives_list.tsv)")
    p.add_argument("--mode", required=True, choices=["samples", "controls"], help="Which tables to build")
    p.add_argument("--files", nargs="*", help="CoverM files of the samples (samples mode)")
    p.add_argument("--sample-names", nargs="*", help="Sample IDs, in the same order as --files")
    p.add_argument("--nki-files", nargs="*", help="CoverM files of the negative controls (controls mode)")
    p.add_argument("--nki-names", nargs="*", help="Negative control IDs, in the same order as --nki-files")
    p.add_argument("--carry-files", nargs="*", help="CoverM files of the carry-over controls (controls mode)")
    p.add_argument("--carry-names", nargs="*", help="Carry-over control IDs, in the same order as --carry-files")
    p.add_argument("--out", help="Output count table of the samples (samples mode)")
    p.add_argument("--out-nki", help="Output count table of the negative controls (controls mode)")
    p.add_argument("--out-carry", help="Output count table of the carry-over controls (controls mode)")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# loads the table of vOTU representatives and keeps only relevant columns
def load_representatives(path):
    reps = pd.read_csv(path, sep="\t")
    missing = {"rep_contig", "rep_contig_length"} - set(reps.columns)
    if missing:
        raise ValueError(f"Representatives table is missing column(s): {sorted(missing)}")

    reps["rep_contig"] = reps["rep_contig"].astype(str).str.strip()
    return reps[[c for c in KEEP_COLS if c in reps.columns]].set_index("rep_contig")

# reads the coverm read counts per sample and names the column with the sample ID
def load_coverm(path, sample_name):
    df = pd.read_csv(path, sep="\t")
    df.columns = df.columns.str.strip()

    read_cols = [c for c in df.columns if "Read" in c and "Count" in c]
    if not read_cols:
        raise ValueError(f"No Read Count column in file: {path}")

    out = df[["Contig", read_cols[0]]].copy()
    out.columns = ["rep_contig", sample_name]
    out["rep_contig"] = out["rep_contig"].astype(str).str.strip()
    return out.set_index("rep_contig")

# merges the read counts of all samples into one table 
def merge_counts(reps, files, names):
    if len(files) != len(names):
        raise ValueError("Files and sample names must have same length")

    merged = pd.concat([load_coverm(f, n) for f, n in zip(files, names)], axis=1)
    return reps.join(merged, how="left").fillna(0).reset_index()


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading representatives: {args.viral_reps}")
    reps = load_representatives(args.viral_reps)

    if args.mode == "samples":
        log(f"Merging read counts of {len(args.files)} samples")
        merge_counts(reps, args.files, args.sample_names).to_csv(args.out, sep="\t", index=False)
        log(f"Wrote {args.out}")
    else:
        log(f"Merging read counts of {len(args.nki_files)} negative controls and {len(args.carry_files)} carry-over controls")
        merge_counts(reps, args.nki_files, args.nki_names).to_csv(args.out_nki, sep="\t", index=False)
        merge_counts(reps, args.carry_files, args.carry_names).to_csv(args.out_carry, sep="\t", index=False)
        log(f"Wrote {args.out_nki} and {args.out_carry}")


if __name__ == "__main__":
    main()