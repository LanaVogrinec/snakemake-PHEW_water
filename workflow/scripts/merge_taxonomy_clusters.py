#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Merges each contig with its vOTU id and its MMseqs2 taxonomy. 
Marks vOTUs that contain only one contig as singletons.
"""

import argparse
import pandas as pd

# -----------------------------
# PARAMETERS
# -----------------------------

TAXONOMY_COLUMNS = [
    "contig_id", "taxonomic_identifier", "taxonomic_rank", "taxonomic_name",
    "no_of_retained_fragments", "no_of_assigned_fragments",
    "in_agreement_with_contig_label", "support", "lineage",
]

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads input and output files defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Merge cluster assignments with merged MMseqs2 taxonomy data.")
    p.add_argument("--clusters", required=True, help="TSV file with contig_id and cluster_id.")
    p.add_argument("--taxonomy", required=True, help="Merged MMseqs2 taxonomy file.")
    p.add_argument("--output", required=True, help="Output merged TSV file.")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# reads the table of contigs and their vOTU ids, checks if all columns are present
def load_clusters(path):
    clusters = pd.read_csv(path, sep="\t")
    if not {"contig_id", "cluster_id"}.issubset(clusters.columns):
        raise ValueError("clusters file must contain columns: contig_id, cluster_id")
    cluster_size = clusters.groupby("cluster_id")["contig_id"].transform("size")
    clusters["singleton"] = (cluster_size == 1).astype(int)
    return clusters

# reads the mmseq2 taxonomy table and names its columns
def load_taxonomy(path):
    return pd.read_csv(path, sep="\t", header=None, names=TAXONOMY_COLUMNS)


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading clusters: {args.clusters}")
    clusters = load_clusters(args.clusters)

    log(f"Reading taxonomy: {args.taxonomy}")
    taxonomy = load_taxonomy(args.taxonomy)

    merged = clusters.merge(taxonomy, on="contig_id", how="left")
    merged.to_csv(args.output, sep="\t", index=False)
    log(f"Wrote {len(merged)} rows to {args.output}")


if __name__ == "__main__":
    main()