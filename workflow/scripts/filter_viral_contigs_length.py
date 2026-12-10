#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Removes viral contigs that are shorter than the minimum defined length and 
writes the remaining contigs to a new FASTA file.
"""

import argparse
import pandas as pd
from Bio import SeqIO

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads the input and ouput files and parameters defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Keep only viral contigs of at least a minimum length")
    p.add_argument("--fasta", required=True, help="Input FASTA with viral contigs")
    p.add_argument("--out-fasta", required=True, help="Output FASTA with contigs >= min length")
    p.add_argument("--stats", required=True, help="Output TSV with counts")
    p.add_argument("--min-len", type=int, required=True, help="Minimum contig length in nucleotides")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# removes contigs that are shorter than the required length and counts the number of contigs before and after filtering
def filter_by_length(fasta, out_fasta, min_len):
    n_in = n_kept = 0
    with open(out_fasta, "w") as out:
        for rec in SeqIO.parse(fasta, "fasta"):
            n_in += 1
            if len(rec.seq) >= min_len:
                SeqIO.write(rec, out, "fasta")
                n_kept += 1

    return {
        "min_length": min_len,
        "contigs_input": n_in,
        "contigs_kept": n_kept,
        "contigs_removed": n_in - n_kept,
    }


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Keeping contigs of at least {args.min_len} nt from {args.fasta}")
    stats = filter_by_length(args.fasta, args.out_fasta, args.min_len)

    for metric, value in stats.items():
        log(f"{metric}: {value}")

    pd.DataFrame({"metric": list(stats), "value": list(stats.values())}).to_csv(args.stats, sep="\t", index=False)


if __name__ == "__main__":
    main()