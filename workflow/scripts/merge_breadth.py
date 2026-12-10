#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Merges the per-sample breadth files into one table with one row per 
vOTU representative and one column per sample.
"""

import argparse
import os
import pandas as pd

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads input and output files defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Merge per-sample breadth files into one table")
    p.add_argument("--breadth-files", nargs="+", required=True, help="Per-sample breadth files")
    p.add_argument("--out", required=True, help="Output merged breadth table")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# extracts sample ids from per-sample breadth files
def get_sample_id(path):
    name = os.path.basename(path)
    if not name.startswith("09_") or "_breadth" not in name:
        raise ValueError(f"Unexpected breadth file name (expected 09_<sample_ID>_breadth*.tsv): {name}")
    return name[len("09_"):].split("_breadth")[0]

# loads the breadth file of one sample and names its column with the extracted sample id
def load_breadth(path):
    sample_id = get_sample_id(path)
    df = pd.read_csv(path, sep="\t", header=0, names=["rep_contig", sample_id])
    return df.set_index("rep_contig")


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading {len(args.breadth_files)} breadth files")
    merged = pd.concat([load_breadth(f) for f in args.breadth_files], axis=1).fillna(0)

    merged.to_csv(args.out, sep="\t")
    log(f"Wrote the merged breadth table to {args.out}")


if __name__ == "__main__":
    main()