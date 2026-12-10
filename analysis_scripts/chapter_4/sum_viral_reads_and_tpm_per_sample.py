#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Sums per-sample TPM into four broad taxonomic groups (DNA viral families,
RNA viral families, unclassified Caudoviricetes, unclassified other), pivots
wide, adds each group's percentage of the sample total, and merges with sample
metadata. Produces the per-sample family-group TPM table.

"""

import pandas as pd

# -----------------------------
# INPUT
# -----------------------------

TPM_LONG_FILE = "tpm_long.tsv"
LINEAGE_FILE = "parsed_lineages.tsv"
FAMILY_FILE = "Supplementary_Table_10.xlsx"
FAMILY_SHEET = "Suppl.Table_10a"
METADATA_FILE = "sample_metadata.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_FILE = "tpm_per_sample_family_groups.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)


# assigns a vOTU to one of the four groups based on genome type and family: DNA viral families, RNA viral families, unclassified Caudoviricetes, unclassified other
def assign_group(row: pd.Series) -> str:
    family = row["family"]
    genome_type = row["genome_type"]
    vclass = row["class"]

    if pd.notna(family) and family != "":
        if genome_type == "DNA":
            return "DNA_viral_families"
        if genome_type == "RNA":
            return "RNA_viral_families"
        return "unclassified_other"

    if vclass == "Caudoviricetes":
        return "unclassified_Caudoviricetes"
    return "unclassified_other"


# calls assign_group for each vOTU in the taxonomy table and merges the results with tpm_long
def classify_votus(tpm: pd.DataFrame, lineages: pd.DataFrame, families: pd.DataFrame) -> pd.DataFrame:
    lineages = lineages.merge(families[["family", "genome_type"]].drop_duplicates("family"), on="family", how="left")
    lineages["group"] = lineages.apply(assign_group, axis=1)

    tpm = tpm.merge(lineages[["rep_contig", "group"]].drop_duplicates("rep_contig"), on="rep_contig", how="left")
    n_unmatched = int(tpm["group"].isna().sum())
    log(f"{n_unmatched:,} of {len(tpm):,} TPM rows have no match in the taxonomy table (put in unclassified_other)")
    tpm["group"] = tpm["group"].fillna("unclassified_other")
    return tpm

# sums the TPM per sample and group
def build_family_group_table(tpm: pd.DataFrame) -> pd.DataFrame:
    summed = tpm.groupby(["sample_id", "group"])["tpm"].sum().reset_index()
    wide = summed.pivot(index="sample_id", columns="group", values="tpm").fillna(0)
    return add_percentages(wide).reset_index()

# calculates the percentage of each group in every sample
def add_percentages(df: pd.DataFrame) -> pd.DataFrame:
    pct = df.div(df.sum(axis=1), axis=0) * 100
    pct = pct.add_suffix("_%")
    return pd.concat([df, pct], axis=1)


# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading TPM-long table: {TPM_LONG_FILE}")
    tpm = pd.read_csv(
        TPM_LONG_FILE, sep="\t",
        dtype={"rep_contig": str, "sample_id": str, "tpm": float},
    )

    log(f"Reading taxonomy table: {LINEAGE_FILE}")
    lineages = pd.read_csv(LINEAGE_FILE, sep="\t", dtype=str)

    log(f"Reading family/host-type table: {FAMILY_FILE} (sheet: {FAMILY_SHEET})")
    families = pd.read_excel(FAMILY_FILE, sheet_name=FAMILY_SHEET, dtype=str)

    log(f"Reading sample metadata: {METADATA_FILE}")
    metadata = pd.read_csv(METADATA_FILE, sep="\t", dtype=str)

    log("Classifying vOTUs into broad taxonomic groups...")
    tpm = classify_votus(tpm, lineages, families)

    log("Summing TPM per sample and group, and calculating percentages...")
    table = build_family_group_table(tpm)

    log("Merging in sample metadata...")
    table = metadata.merge(table, on="sample_id", how="right")

    table.to_csv(OUTPUT_FILE, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_FILE} ({len(table):,} rows)")
    log("Processing complete!")


if __name__ == "__main__":
    main()