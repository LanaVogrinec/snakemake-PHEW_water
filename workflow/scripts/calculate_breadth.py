#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Calculates the breadth of coverage of every vOTU representative in one sample, which is defined as
the fraction of the contig covered by at least one mapped read. Reads the per-position coverage table
written by bedtools genomecov -d and writes one breadth value per contig.
"""

import argparse
import pandas as pd

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads the input and output files defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Calculate breadth of coverage per contig")
    p.add_argument("cov_file", help="Per-position coverage table from bedtools genomecov -d (contig, position, depth)")
    p.add_argument("out_file", help="Output TSV with the breadth of each contig")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# calculates the fraction of each contig covered by at least one read (breadth)
def calculate_breadth(cov_file):
    df = pd.read_csv(cov_file, sep="\t", header=None, names=["contig", "pos", "depth"])
    covered_positions = df[df["depth"] > 0].groupby("contig").size()
    contig_lengths = df.groupby("contig")["pos"].max()
    return (covered_positions / contig_lengths).fillna(0)


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading coverage file: {args.cov_file}")
    breadth = calculate_breadth(args.cov_file)

    breadth.to_csv(args.out_file, sep="\t", header=True)
    log(f"Wrote the breadth of {len(breadth)} contigs to {args.out_file}")


if __name__ == "__main__":
    main()