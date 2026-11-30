#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
from datetime import datetime
from Bio import SeqIO


def parse_args():
    p = argparse.ArgumentParser(description="Keep only viral contigs of at least a minimum length")
    p.add_argument("--fasta", required=True, help="Input FASTA with viral contigs")
    p.add_argument("--out-fasta", required=True, help="Output FASTA with contigs >= min length")
    p.add_argument("--stats", required=True, help="Output TSV with counts")
    p.add_argument("--min-len", type=int, required=True)
    return p.parse_args()


def log(msg):
    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {msg}", flush=True)


def main():
    args = parse_args()
    log(f"Minimum length cutoff: {args.min_len} nt")

    n_in = 0
    n_kept = 0
    bp_in = 0
    bp_kept = 0

    with open(args.out_fasta, "w") as out_fa:
        for rec in SeqIO.parse(args.fasta, "fasta"):
            n_in += 1
            length = len(rec.seq)
            bp_in += length
            if length >= args.min_len:
                SeqIO.write(rec, out_fa, "fasta")
                n_kept += 1
                bp_kept += length

    n_removed = n_in - n_kept
    log(f"Contigs in: {n_in}")
    log(f"Contigs kept (>= {args.min_len} nt): {n_kept}")
    log(f"Contigs removed: {n_removed}")

    with open(args.stats, "w") as fh:
        fh.write("metric\tvalue\n")
        fh.write(f"min_length\t{args.min_len}\n")
        fh.write(f"contigs_input\t{n_in}\n")
        fh.write(f"contigs_kept\t{n_kept}\n")
        fh.write(f"contigs_removed\t{n_removed}\n")
        fh.write(f"bases_input\t{bp_in}\n")
        fh.write(f"bases_kept\t{bp_kept}\n")

    log("Done.")


if __name__ == "__main__":
    main()