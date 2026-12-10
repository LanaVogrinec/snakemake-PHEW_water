#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Sums TPM per sample for each RNA viral family, for all DNA viral families
together (including unclassified Caudoviricetes), and for all vOTUs without a
family-level classification (Unclassified).

"""

import pandas as pd

# -----------------------------
# INPUT
# -----------------------------

TPM_LONG_FILE = "tpm_long.tsv"
LINEAGES_FILE = "parsed_lineages.tsv"
METADATA_FILE = "sample_metadata.tsv"
FAMILY_FILE = "Supplementary_Table_10.xlsx"
FAMILY_SHEET = "Suppl.Table_10a"

# -----------------------------
# PARAMETERS
# -----------------------------

EXCLUDE_LOCATIONS = ["INF"]

MONTH_ABBR = {"april": "Apr", "may": "May", "june": "Jun", "july": "Jul",
              "august": "Aug", "september": "Sep", "october": "Oct"}

DNA_GROUP_LABEL = "DNA viral families"
UNCLASSIFIED_LABEL = "Unclassified"
CAUDO_CLASS_NAME = "Caudoviricetes"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_FILE = "family_group_tpm.tsv"
UNMATCHED_FAMILIES_FILE = "unmatched_families.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)


# loads the file with sample metadata, removes influent samples
def load_metadata(meta_file: str) -> pd.DataFrame:
    meta = pd.read_csv(meta_file, sep="\t")
    return meta[~meta["location_id"].isin(EXCLUDE_LOCATIONS)]


# assigns a vOTU to a group (DNA viral families and unclassified Caudoviricetes, specific RNA viral family, unclassified)
def assign_group(family, vclass, family_to_genome_type: dict, unmatched: set) -> str:
    if isinstance(family, str) and family.strip() != "":
        genome_type = family_to_genome_type.get(family)
        if genome_type == "DNA":
            return DNA_GROUP_LABEL
        if genome_type == "RNA":
            return family
        unmatched.add(family)
        return UNCLASSIFIED_LABEL

    if isinstance(vclass, str) and vclass.strip() == CAUDO_CLASS_NAME:
        return DNA_GROUP_LABEL
    return UNCLASSIFIED_LABEL


# adds the full taxonomy and calls assign_group for each vOTU
def classify_votus(tpm_long: pd.DataFrame, lineages: pd.DataFrame, families: pd.DataFrame):
    family_to_genome_type = dict(zip(families["family"], families["genome_type"]))

    merged = tpm_long.merge(lineages[["rep_contig", "family", "class"]], on="rep_contig",
                             how="left", indicator=True)
    n_no_taxonomy = (merged["_merge"] == "left_only").sum()
    if n_no_taxonomy:
        log(f"WARNING: {n_no_taxonomy} TPM rows had no taxonomy match -- dropped")
    merged = merged[merged["_merge"] == "both"].drop(columns=["_merge"])

    unmatched = set()
    merged["group_label"] = [
        assign_group(fam, cls, family_to_genome_type, unmatched)
        for fam, cls in zip(merged["family"], merged["class"])
    ]
    return merged, sorted(unmatched)


# sums the TPMs per sample and group
def build_group_tpm_table(merged: pd.DataFrame) -> pd.DataFrame:
    return merged.groupby(["sample_id", "group_label"])["tpm"].sum().reset_index()


# adds each sample's location and timepoint
def add_sample_attrs(table: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    meta = meta.copy()
    meta["timepoint"] = meta["month"].map(MONTH_ABBR) + meta["year"].astype(str).str[-2:]

    table = table.merge(meta[["sample_id", "location_id", "timepoint"]], on="sample_id", how="left")
    table = table.rename(columns={"group_label": "taxon", "tpm": "summed_TPM"})
    table = table[["sample_id", "location_id", "timepoint", "taxon", "summed_TPM"]]
    return table.sort_values(["sample_id", "taxon"]).reset_index(drop=True)


# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading sample metadata: {METADATA_FILE}")
    meta = load_metadata(METADATA_FILE)

    log(f"Reading TPM table: {TPM_LONG_FILE}")
    tpm_long = pd.read_csv(TPM_LONG_FILE, sep="\t")
    tpm_long = tpm_long[tpm_long["sample_id"].isin(meta["sample_id"])]

    log(f"Reading taxonomy: {LINEAGES_FILE}")
    lineages = pd.read_csv(LINEAGES_FILE, sep="\t")

    log(f"Reading family genome types: {FAMILY_FILE}")
    families = pd.read_excel(FAMILY_FILE, sheet_name=FAMILY_SHEET)

    log("Classifying vOTUs into family groups...")
    merged, unmatched_families = classify_votus(tpm_long, lineages, families)

    log("Summing TPM per sample and group...")
    table = build_group_tpm_table(merged)

    log("Merging in sample location and timepoint...")
    table = add_sample_attrs(table, meta)

    table.to_csv(OUTPUT_FILE, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_FILE} ({len(table):,} rows)")

    if unmatched_families:
        pd.DataFrame({"family": unmatched_families}).to_csv(UNMATCHED_FAMILIES_FILE, sep="\t", index=False)
        log(f"Output written to: {UNMATCHED_FAMILIES_FILE} ({len(unmatched_families)} families)")

    log("Processing complete!")


if __name__ == "__main__":
    main()