#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Clusters the viral contigs into vOTUs with the Leiden algorithm. The contigs are the nodes
of a network and the filtered contig pairs (ANI and aligned fraction criteria) are its edges.
Writes the cluster of every contig and a table with the number of nodes, edges,
connected components and Leiden clusters.
"""

import argparse
import pandas as pd
import igraph as ig
import leidenalg as la
from Bio import SeqIO

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads the input and output files and parameters defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Run Leiden clustering from an edge list and report stats.")
    p.add_argument("--fasta", required=True, help="FASTA with contigs (node list).")
    p.add_argument("--edges", required=True, help="Edges TSV with two columns: contig_A, contig_B.")
    p.add_argument("--clusters", required=True, help="Output clusters TSV (contig_id, cluster_id).")
    p.add_argument("--stats", required=True, help="Output stats TSV.")
    p.add_argument("--resolution", type=float, default=1.0, help="Leiden resolution parameter.")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# builds a network, there every contig is a node and every pair in the edges file is a connection
def build_graph(fasta, edges_file):
    contigs = [rec.id for rec in SeqIO.parse(fasta, "fasta")]
    node_index = {name: i for i, name in enumerate(contigs)}

    edges_df = pd.read_csv(edges_file, sep="\t", header=None, names=["a", "b"])
    in_graph = edges_df["a"].isin(node_index) & edges_df["b"].isin(node_index)
    edges_df = edges_df[in_graph]
    edges = list(zip(edges_df["a"].map(node_index).tolist(), edges_df["b"].map(node_index).tolist()))

    graph = ig.Graph(n=len(contigs), edges=edges, directed=False)
    graph.vs["name"] = contigs
    return graph, int((~in_graph).sum())

# counts the nodes, connections, connected components and Leiden clusters, as well as the number of singletons
def summarize(graph, partition, n_skipped_edges, resolution):
    component_sizes = graph.components().sizes()
    cluster_sizes = [len(c) for c in partition]
    return {
        "num_nodes": graph.vcount(),
        "num_edges": graph.ecount(),
        "edges_skipped_missing_nodes": n_skipped_edges,
        "num_connected_components": len(component_sizes),
        "connected_component_singletons": sum(s == 1 for s in component_sizes),
        "connected_component_multi": sum(s > 1 for s in component_sizes),
        "num_leiden_clusters": len(partition),
        "leiden_singletons": sum(s == 1 for s in cluster_sizes),
        "leiden_multi": sum(s > 1 for s in cluster_sizes),
        "leiden_resolution": resolution,
    }


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log("Building the graph")
    graph, n_skipped_edges = build_graph(args.fasta, args.edges)

    log("Running Leiden clustering")
    partition = la.find_partition(
        graph,
        la.RBConfigurationVertexPartition,
        resolution_parameter=args.resolution,
    )

    log(f"Writing clusters to {args.clusters}")
    with open(args.clusters, "w") as out:
        out.write("contig_id\tcluster_id\n")
        for cluster_number, members in enumerate(partition, start=1):
            for vertex in members:
                out.write(f"{graph.vs[vertex]['name']}\tcluster_{cluster_number}\n")

    log(f"Writing stats to {args.stats}")
    stats = summarize(graph, partition, n_skipped_edges, args.resolution)
    pd.DataFrame([stats]).to_csv(args.stats, sep="\t", index=False)
    log("Done")


if __name__ == "__main__":
    main()