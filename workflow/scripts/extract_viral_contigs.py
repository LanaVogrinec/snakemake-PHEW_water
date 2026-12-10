#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Extracts the contigs classified as viruses from the merged contig FASTA. A contig is 
defined as viral if the first rank of its MMseqs2 lineage is "Viruses".
"""

import argparse
import pandas as pd
from Bio import SeqIO

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads the input and output files defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Extract contigs classified as Viruses from merged FASTA based on taxonomy")
    p.add_argument("--fasta", required=True, help="Input merged FASTA file with renamed contigs")
    p.add_argument("--taxonomy", required=True, help="Merged taxonomy TSV file from mmseqs2")
    p.add_argument("--output", required=True, help="Output FASTA file with only viral contigs")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# reads the taxonomy table and returns ids of contigs classified as viral
def get_viral_contig_ids(taxonomy_file):
    taxonomy = pd.read_csv(taxonomy_file, sep="\t", header=None, dtype=str)
    taxonomy.columns = ["contig", "tax_id", "rank", "name", "retained", "assigned", "label_match", "support", "lineage"]
    domain = taxonomy["lineage"].str.split(";").str[0].str.replace(r"^[-_]+", "", regex=True)
    log(f"Contigs with lineage: {len(taxonomy)}")
    return set(taxonomy.loc[domain == "Viruses", "contig"])


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading taxonomy: {args.taxonomy}")
    viral_ids = get_viral_contig_ids(args.taxonomy)
    log(f"Contigs classified as 'Viruses': {len(viral_ids)}")

    records = (rec for rec in SeqIO.parse(args.fasta, "fasta") if rec.id in viral_ids)
    n_written = SeqIO.write(records, args.output, "fasta")
    log(f"Viral contigs written to {args.output}: {n_written}")


if __name__ == "__main__":
    main()