#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def parse_args():
    p = argparse.ArgumentParser(description="Select longest representative contig per cluster")
    p.add_argument("--fasta", required=True)
    p.add_argument("--clusters", required=True)
    p.add_argument("--taxonomy", required=True,
                   help="clusters_with_taxonomy.tsv -- per-contig taxonomy, matched on contig_id")
    p.add_argument("--reps-fasta", required=True)
    p.add_argument("--reps-tsv", required=True)
    p.add_argument("--stats", required=True)
    return p.parse_args()


def log(msg):
    print(f"[INFO] {msg}", flush=True)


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


def main():
    args = parse_args()

    log("Reading cluster table")
    df = pd.read_csv(args.clusters, sep="\t")

    if not {"contig_id", "cluster_id"}.issubset(df.columns):
        raise ValueError("Missing contig_id or cluster_id")

    # singleton status from the FINAL (non-hybrid) clusters
    df["cluster_size"] = df.groupby("cluster_id")["contig_id"].transform("size")
    df["singleton"] = (df["cluster_size"] == 1).astype(int)

    log("Loading FASTA")
    seqs = {r.id: r for r in SeqIO.parse(args.fasta, "fasta")}

    df["length"] = df["contig_id"].map(lambda x: len(seqs[x].seq) if x in seqs else 0)
    df = df[df["length"] > 0].copy()

    log("Selecting longest contig per cluster")

    # keep all columns explicitly so nothing is dropped
    df = df.sort_values("length", ascending=False)
    reps = df.loc[df.groupby("cluster_id")["length"].idxmax()].copy()

    # build final representative ID
    reps["rep_contig"] = reps["contig_id"] + "_" + reps["cluster_id"]

    # reorder columns
    reps_df = reps[["rep_contig", "contig_id", "cluster_id", "length", "cluster_size", "singleton"]].rename(
        columns={"length": "rep_contig_length"}
    )

    log("Reading taxonomy table")
    tax = pd.read_csv(args.taxonomy, sep="\t")
    missing_cols = set(TAXONOMY_COLS) - set(tax.columns)
    if missing_cols:
        raise ValueError(f"Taxonomy file is missing expected columns: {missing_cols}")
    tax = tax[TAXONOMY_COLS].drop_duplicates(subset="contig_id")

    log("Attaching taxonomy to representatives (matched on contig_id)")
    reps_df = reps_df.merge(tax, on="contig_id", how="left")

    n_missing = reps_df["lineage"].isna().sum()
    if n_missing:
        log(f"WARNING: {n_missing} of {len(reps_df)} representatives have no taxonomy match "
            f"in {args.taxonomy} (kept, with empty taxonomy fields)")
    else:
        log(f"All {len(reps_df)} representatives matched to a taxonomy row")

    log("Writing TSV")
    reps_df.to_csv(args.reps_tsv, sep="\t", index=False)

    log("Writing FASTA")
    with open(args.reps_fasta, "w") as out:
        for _, row in reps_df.iterrows():
            rec = seqs[row["contig_id"]]
            new_id = row["rep_contig"]
            SeqIO.write(
                SeqRecord(rec.seq, id=new_id, name=new_id, description=""),
                out,
                "fasta"
            )

    log("Writing stats")
    with open(args.stats, "w") as f:
        f.write("metric\tvalue\n")
        f.write(f"total_clusters\t{reps_df['cluster_id'].nunique()}\n")
        f.write(f"representatives_missing_taxonomy\t{n_missing}\n")
        f.write(f"singleton_clusters\t{int(reps_df['singleton'].sum())}\n")
        f.write(f"non_singleton_clusters\t{int((reps_df['singleton'] == 0).sum())}\n")


if __name__ == "__main__":
    main()