#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Selects the longest contig of every vOTU as its representative and attaches the
taxonomy of the representative.
vOTU = cluster.
"""

import argparse
import pandas as pd
from Bio import SeqIO

# -----------------------------
# PARAMETERS
# -----------------------------

TAXONOMY_COLS = [
    "contig_id",
    "taxonomic_identifier",
    "taxonomic_rank",
    "taxonomic_name",
    "no_of_retained_fragments",
    "no_of_assigned_fragments",
    "in_agreement_with_contig_label",
    "support",
    "lineage",
]

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads input and output files defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Select longest representative contig per cluster")
    p.add_argument("--fasta", required=True, help="FASTA with the filtered viral contigs")
    p.add_argument("--clusters", required=True, help="Final (non-hybrid) clusters: contig_id, cluster_id")
    p.add_argument("--taxonomy", required=True, help="clusters_with_taxonomy.tsv, matched on contig_id")
    p.add_argument("--reps-fasta", required=True, help="Output FASTA with the representatives")
    p.add_argument("--reps-tsv", required=True, help="Output table of the representatives")
    p.add_argument("--stats", required=True, help="Output TSV with summary counts")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# selects the longest contig of each vOTU as the representative, adds vOTU size and singleton flag
def select_longest_contigs(clusters, seqs):
    if not {"contig_id", "cluster_id"}.issubset(clusters.columns):
        raise ValueError("Missing contig_id or cluster_id")

    clusters["cluster_size"] = clusters.groupby("cluster_id")["contig_id"].transform("size")
    clusters["singleton"] = (clusters["cluster_size"] == 1).astype(int)
    clusters["length"] = clusters["contig_id"].map(lambda c: len(seqs[c].seq) if c in seqs else 0)

    clusters = clusters[clusters["length"] > 0].sort_values("length", ascending=False)
    reps = clusters.loc[clusters.groupby("cluster_id")["length"].idxmax()].copy()
    reps["rep_contig"] = reps["contig_id"]

    columns = ["rep_contig", "contig_id", "cluster_id", "length", "cluster_size", "singleton"]
    return reps[columns].rename(columns={"length": "rep_contig_length"})

# reads the taxonomy table
def load_taxonomy(path):
    taxonomy = pd.read_csv(path, sep="\t")
    missing = set(TAXONOMY_COLS) - set(taxonomy.columns)
    if missing:
        raise ValueError(f"Taxonomy file is missing expected columns: {missing}")
    return taxonomy[TAXONOMY_COLS].drop_duplicates(subset="contig_id")


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log("Reading clusters and contigs")
    clusters = pd.read_csv(args.clusters, sep="\t")
    seqs = {r.id: r for r in SeqIO.parse(args.fasta, "fasta")}

    log("Selecting the longest contig of each cluster")
    reps = select_longest_contigs(clusters, seqs)

    log("Attaching taxonomy to the representatives")
    reps = reps.merge(load_taxonomy(args.taxonomy), on="contig_id", how="left")
    n_missing = int(reps["lineage"].isna().sum())
    if n_missing:
        log(f"WARNING: {n_missing} of {len(reps)} representatives have no taxonomy match (kept, with empty taxonomy fields)")

    reps.to_csv(args.reps_tsv, sep="\t", index=False)

    records = [seqs[contig_id] for contig_id in reps["contig_id"]]
    for rec in records:
        rec.name = rec.id
        rec.description = ""
    SeqIO.write(records, args.reps_fasta, "fasta")

    stats = pd.DataFrame({
        "metric": ["total_clusters", "representatives_missing_taxonomy", "singleton_clusters", "non_singleton_clusters"],
        "value": [reps["cluster_id"].nunique(), n_missing, int(reps["singleton"].sum()), int((reps["singleton"] == 0).sum())],
    })
    stats.to_csv(args.stats, sep="\t", index=False)
    log("Done")


if __name__ == "__main__":
    main()