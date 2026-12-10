#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Renames the contigs of each sample by adding the sample ID in front of each contig name,
so that contig names stay unique after the contigs of all samples are merged.
"""

import argparse
from Bio import SeqIO

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads input and output files and parameters defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Rename contigs in a FASTA by prepending a prefix")
    p.add_argument("--input", required=True, help="Input FASTA file")
    p.add_argument("--output", required=True, help="Output FASTA file with renamed headers")
    p.add_argument("--prefix", required=True, help="Prefix to prepend to each contig name")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# adds the prefix (sample id) in front of each contig name
def rename_contigs(records, prefix):
    for record in records:
        record.id = f"{prefix}_{record.id}"
        record.description = ""
        yield record


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading {args.input}")
    records = SeqIO.parse(args.input, "fasta")
    n = SeqIO.write(rename_contigs(records, args.prefix), args.output, "fasta")

    log(f"Wrote {n} renamed contigs to {args.output}")


if __name__ == "__main__":
    main()