#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Splits hybrid vOTUs whose contigs belong to more than one high-level
taxonomic group. vOTUs are split one rank at a time (realm, kingdom, phylum, class, order),
and contigs with unknown taxonomy at a rank form their own group. Writes the final vOTU of
every contig and a table with the number of vOTUs and hybrid vOTUs after each step.
cluster = vOTU
"""

import argparse
import pandas as pd
from collections import defaultdict

# -----------------------------
# PARAMETERS
# -----------------------------

RANKS = ["realm", "kingdom", "phylum", "class", "order"]
RANK_PREFIXES = {"k_": "kingdom", "p_": "phylum", "c_": "class", "o_": "order"}
RANK_SUFFIXES = {"realm": "r", "kingdom": "k", "phylum": "p", "class": "c", "order": "o"}

REAL_REALMS = {
    "Duplodnaviria",
    "Monodnaviria",
    "Varidnaviria",
    "Riboviria",
    "Ribozyviria",
    "Adnaviria",
}

UNKNOWN_KEYWORDS = ["unclassified", "environmental", "uncultured", "sample"]

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads the input and output files and parameters defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Split hybrid clusters based on taxonomy ranks and track progress")
    p.add_argument("--input", required=True, help="clusters_with_taxonomy.tsv (contig_id, cluster_id, lineage, singleton)")
    p.add_argument("--final_assign", required=True, help="Output: contig_id, cluster_id after splitting")
    p.add_argument("--progress", required=True, help="Output progress summary TSV")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# checks if a taxonomy value is unknown (empty, unclassified etc.)
def is_unknown(value):
    if value is None or pd.isna(value):
        return True
    text = str(value).strip().lower()
    return text == "" or any(keyword in text for keyword in UNKNOWN_KEYWORDS)

# extracts the realm, kingdom, phylum, clas and order from the per-contig lineage
def parse_lineage(lineage):
    ranks = dict.fromkeys(RANKS)
    if lineage is None or pd.isna(lineage):
        return ranks

    parts = [p.strip() for p in str(lineage).split(";") if p.strip()]
    for part in parts:
        if part.startswith("-_"):
            name = part.replace("-_", "").strip()
            if name != "Viruses":
                ranks["realm"] = name
                break
    for part in parts:
        prefix = part[:2]
        if prefix in RANK_PREFIXES:
            ranks[RANK_PREFIXES[prefix]] = part.replace(prefix, "").strip()
    return ranks

# extracts the five ranks of each contig and replaces unknown values with <rank>_unknown
def normalize_ranks(lineage):
    ranks = parse_lineage(lineage)
    normalized = {}
    for rank in RANKS:
        value = ranks[rank]
        if is_unknown(value) or (rank == "realm" and value not in REAL_REALMS):
            normalized[rank] = f"{rank}_unknown"
        else:
            normalized[rank] = str(value).strip()
    return normalized

# checks if a cluster is hybrid (its contigs differe in at least one of the five ranks)
def is_hybrid(contigs, contig_ranks):
    return any(len({contig_ranks[c][rank] for c in contigs}) > 1 for rank in RANKS)

# counts hybrid clusters
def count_hybrids(clusters, singleton_flags, contig_ranks):
    return sum(
        1 for cluster, contigs in clusters.items()
        if singleton_flags.get(cluster, 0) == 0 and len(contigs) > 1 and is_hybrid(contigs, contig_ranks)
    )

# slits hybrid clusters at each rank into new clusters, starting from the highest rank
def split_by_rank(clusters, assignment, to_split, contig_ranks, rank):
    new_clusters = {cluster: contigs for cluster, contigs in clusters.items() if cluster not in to_split}
    for cluster, contigs in to_split.items():
        groups = defaultdict(list)
        for contig in contigs:
            groups[contig_ranks[contig][rank]].append(contig)
        for number, group in enumerate(groups.values(), start=1):
            new_cluster = f"{cluster}_{RANK_SUFFIXES[rank]}{number}"
            new_clusters[new_cluster] = group
            for contig in group:
                assignment[contig] = new_cluster
    return new_clusters


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading input table: {args.input}")
    df = pd.read_csv(args.input, sep="\t")
    if not {"contig_id", "cluster_id", "lineage", "singleton"}.issubset(df.columns):
        raise ValueError("Input must contain columns: contig_id, cluster_id, lineage, singleton")

    contig_ranks = {
        contig: normalize_ranks(lineage)
        for contig, lineage in df[["contig_id", "lineage"]].drop_duplicates().itertuples(index=False)
    }

    assignment = dict(zip(df["contig_id"], df["cluster_id"]))
    clusters = defaultdict(list)
    for contig, cluster in assignment.items():
        clusters[cluster].append(contig)
    singleton_flags = df.groupby("cluster_id")["singleton"].max().to_dict()

    progress = [("total_clusters", len(clusters), count_hybrids(clusters, singleton_flags, contig_ranks))]

    for rank in RANKS:
        to_split = {
            cluster: contigs for cluster, contigs in clusters.items()
            if singleton_flags.get(cluster, 0) == 0 and len(contigs) > 1 and is_hybrid(contigs, contig_ranks)
        }
        if not to_split:
            progress.append((rank, len(clusters), 0))
            continue

        log(f"Splitting {len(to_split)} hybrid clusters by {rank}")
        clusters = split_by_rank(clusters, assignment, to_split, contig_ranks, rank)
        singleton_flags = {cluster: int(len(contigs) == 1) for cluster, contigs in clusters.items()}
        progress.append((rank, len(clusters), count_hybrids(clusters, singleton_flags, contig_ranks)))

    log(f"Writing final cluster assignments: {args.final_assign}")
    final = pd.DataFrame({"contig_id": list(assignment), "cluster_id": list(assignment.values())})
    final.sort_values(["cluster_id", "contig_id"]).to_csv(args.final_assign, sep="\t", index=False)

    log(f"Writing progress summary: {args.progress}")
    pd.DataFrame(progress, columns=["step", "total_clusters", "hybrid_clusters"]).to_csv(
        args.progress, sep="\t", index=False
    )
    log("Done")


if __name__ == "__main__":
    main()