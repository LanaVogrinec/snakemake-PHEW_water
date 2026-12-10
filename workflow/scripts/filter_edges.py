#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Calculates the average nucleotide identity (ANI) and the aligned fraction (AF) of every
contig pair from the sorted BLAST table, and keeps the pairs that pass the criteria
(minimum ANI, and either a minimum aligned fraction of the shorter contig or a minimum
length of the longest alignment). Writes the pairs that passed the filter and their ANI/AF 
values and list of edges for clustering.
"""

import argparse
import gzip
from Bio import SeqIO

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads the input and output files and parameters defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Compute ANI/AF/maxHSP per canonical contig pair and filter to edges")
    p.add_argument("--blast_sorted_gz", required=True, help="Sorted BLAST TSV.gz with canonical columns A,B prepended")
    p.add_argument("--fasta", required=True, help="FASTA with contigs (for lengths)")
    p.add_argument("--out_pairs", required=True, help="Output filtered pairs TSV")
    p.add_argument("--out_edges", required=True, help="Output edges TSV (A\\tB)")
    p.add_argument("--min_ani", type=float, default=90.0, help="Minimum ANI in percent")
    p.add_argument("--filter_mode", choices=["HSP", "AF"], required=True, help="Use 'HSP' or 'AF' filter")
    p.add_argument("--min_hsp_len", type=int, default=150, help="Minimum HSP length if filter_mode=HSP")
    p.add_argument("--min_af", type=float, default=0.0, help="Minimum aligned fraction if filter_mode=AF")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# reads the sorted BLAST table and returns each contig pair with its alignments
def read_hsps(path):
    current, hsps = None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            fields = line.rstrip().split("\t")
            if len(fields) < 10:
                continue

            pair = (fields[0], fields[1])
            if pair != current:
                if hsps:
                    yield current, hsps
                current, hsps = pair, []

            hsps.append({
                "identity": float(fields[4]) / 100.0,
                "length": int(float(fields[5])),
                "query": sorted([int(fields[6]), int(fields[7])]),
                "subject": sorted([int(fields[8]), int(fields[9])]),
            })
    if hsps:
        yield current, hsps

# merges overlapping alignment ranges into non-overlaping ranges per contig pair
def merge_intervals(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged

# counts the positions of a contig covered by the merged ranges
def covered_length(intervals):
    return sum(end - start + 1 for start, end in merge_intervals(intervals))

# calculates ANI, longest alignment and aligned fractions for each contig pair
def evaluate_pair(contig_a, contig_b, hsps, lengths):
    total_length = sum(h["length"] for h in hsps)
    weighted_identity = sum(h["length"] * h["identity"] for h in hsps)
    ani = (weighted_identity / total_length) * 100.0 if total_length else 0.0

    len_a = lengths.get(contig_a, 0)
    len_b = lengths.get(contig_b, 0)
    af_a = covered_length([h["query"] for h in hsps]) / len_a if len_a > 0 else 0.0
    af_b = covered_length([h["subject"] for h in hsps]) / len_b if len_b > 0 else 0.0

    return {
        "ani": ani,
        "max_hsp": max(h["length"] for h in hsps),
        "af_a": af_a,
        "af_b": af_b,
        "af_min": af_a if len_a <= len_b else af_b,
        "n_hsps": len(hsps),
    }

# checks if a contig pair passes the defined parameters
def passes_filter(pair, args):
    if pair["ani"] < args.min_ani:
        return False
    if args.filter_mode == "HSP":
        return pair["max_hsp"] >= args.min_hsp_len
    return pair["af_min"] >= args.min_af

# writes a pair that passed the parameters in a table
def write_pair(contig_a, contig_b, pair, out_pairs, out_edges):
    values = [
        contig_a, contig_b, f"{pair['ani']:.4f}", str(pair["max_hsp"]),
        f"{pair['af_a']:.6f}", f"{pair['af_b']:.6f}", f"{pair['af_min']:.6f}", str(pair["n_hsps"]),
    ]
    out_pairs.write("\t".join(values) + "\n")
    out_edges.write(f"{contig_a}\t{contig_b}\n")


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    if not 0.0 <= args.min_af <= 1.0:
        raise ValueError("--min_af must be between 0 and 1")

    log("Reading contig lengths")
    lengths = {rec.id: len(rec.seq) for rec in SeqIO.parse(args.fasta, "fasta")}

    log(f"Processing BLAST results: {args.blast_sorted_gz}")
    header = ["contig_A", "contig_B", "ANI_percent", "max_hsp_len", "AF_A", "AF_B", "AF_min", "num_hsps"]
    with open(args.out_pairs, "w") as out_pairs, open(args.out_edges, "w") as out_edges:
        out_pairs.write("\t".join(header) + "\n")
        for (contig_a, contig_b), hsps in read_hsps(args.blast_sorted_gz):
            pair = evaluate_pair(contig_a, contig_b, hsps, lengths)
            if passes_filter(pair, args):
                write_pair(contig_a, contig_b, pair, out_pairs, out_edges)

    log(f"Finished writing pairs to {args.out_pairs} and edges to {args.out_edges}")


if __name__ == "__main__":
    main()