#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Prepares the all-vs-all BLAST table for the ANI and aligned fraction calculation. Removes
hits of a contig against itself, puts every contig pair in one fixed order and sorts the table by pair.
"""

import argparse
import gzip

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads input and output files defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Remove self-hits, canonicalize BLAST pairs, and sort for ANI/AF calculation")
    p.add_argument("--input", required=True, help="Input BLAST TSV")
    p.add_argument("--output", required=True, help="Output sorted TSV.gz")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# puts BLAST hits in fixed order, with the two contigs of a pair sorted by name
def canonicalize_hit(fields):
    query, subject = fields[0], fields[1]
    contig_a, contig_b = sorted([query, subject])

    if query != contig_a and len(fields) >= 8:
        fields[0], fields[1] = subject, query
        fields[4], fields[5], fields[6], fields[7] = fields[6], fields[7], fields[4], fields[5]

    return contig_a, contig_b, fields

# reads the BLAST talbe, removes self hits and puts every other hit in a fixed order
def read_hits(path):
    records = []
    with open(path) as f:
        for line_number, line in enumerate(f, 1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                log(f"WARNING: skipping malformed line {line_number}")
                continue
            if fields[0] == fields[1]:
                continue
            records.append(canonicalize_hit(fields))
    return records


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading BLAST table: {args.input}")
    records = read_hits(args.input)
    log(f"Hits kept after removing self-hits: {len(records)}")

    records.sort(key=lambda r: (r[0], r[1]))

    log(f"Writing sorted table: {args.output}")
    with gzip.open(args.output, "wt") as out:
        for contig_a, contig_b, fields in records:
            out.write("\t".join([contig_a, contig_b] + fields) + "\n")


if __name__ == "__main__":
    main()