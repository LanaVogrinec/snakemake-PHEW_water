#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Classifies each vOTU as DNA, RNA, or unclassified, based on family. 
Caudoviricetes contigs with no family are kept as DNA.
Then builds the month_year x family x location abundance matrix used as input for the RNA and DNA bubble plots.
"""

import sys

import numpy as np
import pandas as pd

# -----------------------------
# INPUT
# -----------------------------

TPM_LONG_FILE = "tpm_long.tsv"
TAXONOMY_FILE = "parsed_lineages.tsv"
FAMILY_FILE = "Supplementary_Table_10.xlsx"
FAMILY_SHEET = "Suppl.Table_10a"
METADATA_FILE = "sample_metadata.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

TPM_RNA_OUTPUT = "tpm_RNA_viruses.tsv"
TPM_DNA_OUTPUT = "tpm_DNA_viruses.tsv"

MATRIX_RNA_OUTPUT = "matrix_month_year_family_RNA_for_bubble_plot_tpm.tsv"
MATRIX_DNA_OUTPUT = "matrix_month_year_family_DNA_for_bubble_plot_tpm.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

LOCATIONS_TO_INCLUDE = ["US", "DS1", "DS2", "EFF"]

MONTH_MAP = {
    "january": "Jan", "february": "Feb", "march": "Mar",
    "april": "Apr", "may": "May", "june": "Jun",
    "july": "Jul", "august": "Aug", "september": "Sep",
    "october": "Oct", "november": "Nov", "december": "Dec",
}

BLANK_VALUES = {"", "nan", "none", "na"}
MAX_UNMATCHED_FRACTION = 0.05

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)


# removes extra spaces and turns empty values ("nan", "none", "NA") into real missing values.
def clean_text(series: pd.Series) -> pd.Series:
    def _clean(x):
        if x is None or (isinstance(x, float) and np.isnan(x)):
            return np.nan
        x = str(x).strip()
        return np.nan if x.lower() in BLANK_VALUES else x

    return series.astype("object").map(_clean)


# assigns a group to each vOTU in the taxonomy table (DNA viral family - includes uncl. Caudoviricetes, RNA viral family, unclassified)
def classify_taxonomy(tax_df: pd.DataFrame, family_df: pd.DataFrame) -> pd.DataFrame:
    family_df = family_df.copy()
    family_df.columns = family_df.columns.str.strip()
    family_df["family"] = family_df["family"].str.strip()
    family_df["genome_type"] = family_df["genome_type"].str.upper().str.strip()
    dna_families = set(family_df.loc[family_df["genome_type"] == "DNA", "family"])
    rna_families = set(family_df.loc[family_df["genome_type"] == "RNA", "family"])

    tax = tax_df.copy()
    fam = clean_text(tax["family"])
    cls = clean_text(tax["class"])

    has_family = fam.notna()
    in_dna = fam.isin(dna_families)
    in_rna = fam.isin(rna_families)
    caudo_no_family = ~has_family & (cls == "Caudoviricetes")

    tax["group"] = np.select(
        [in_dna, in_rna, caudo_no_family],
        ["DNA", "RNA", "DNA"],
        default="unclassified",
    )
    tax["family"] = np.where(caudo_no_family, "Caudoviricetes_unclassified", fam.fillna(""))

    n_fam_not_in_list = int((has_family & ~in_dna & ~in_rna).sum())
    if n_fam_not_in_list:
        log(f"{n_fam_not_in_list:,} vOTUs have a family that is not in the family list "
            f"(counted as unclassified)")

    tax = tax.drop_duplicates("rep_contig")
    return tax[["rep_contig", "group", "family"]]


# merges the TPM table with information about family and group and splits it into two datasets: DNA and RNA viral families.
def split_by_group(tpm_long: pd.DataFrame, tax_df: pd.DataFrame, family_df: pd.DataFrame):
    tax_class = classify_taxonomy(tax_df, family_df)

    merged = tpm_long.merge(tax_class, on="rep_contig", how="left")
    unmatched = merged["group"].isna()
    n_un = int(unmatched.sum())
    share_rows = n_un / len(merged)
    share_tpm = merged.loc[unmatched, "tpm"].sum() / merged["tpm"].sum()
    log(f"TPM rows not found in the taxonomy table: {n_un:,} of {len(merged):,} "
        f"({share_rows:.2%} of rows, {share_tpm:.2%} of total TPM)")
    if share_rows > MAX_UNMATCHED_FRACTION:
        sys.exit("[ERROR] Too many TPM rows are not in the taxonomy table - check that tpm_long.tsv "
                 "and parsed_lineages.tsv come from the same analysis.")
    if n_un:
        examples = merged.loc[unmatched, "rep_contig"].drop_duplicates().head(5).tolist()
        log(f"Examples of unmatched rep_contig IDs: {examples}")
    merged["group"] = merged["group"].fillna("unmatched")

    totals = merged.groupby("sample_id")["tpm"].sum()
    log(f"TPM total per sample (should be about 1,000,000): min {totals.min():,.0f}, max {totals.max():,.0f}")

    by_group = merged.groupby("group")["tpm"].sum() / merged["tpm"].sum()
    log("Share of total TPM per group: " + ", ".join(f"{g}={v:.1%}" for g, v in by_group.items()))

    keep_cols = ["rep_contig", "sample_id", "tpm", "family"]
    rna_df = merged.loc[merged["group"] == "RNA", keep_cols].copy()
    dna_df = merged.loc[merged["group"] == "DNA", keep_cols].copy()
    n_unclassified = int((merged["group"] == "unclassified").sum())

    log(f"Classified rows -- RNA: {len(rna_df):,}, DNA: {len(dna_df):,}, "
        f"unclassified (dropped): {n_unclassified:,}")

    return rna_df, dna_df


# creates a month_year (timepoint) label for each sample
def build_month_year(meta: pd.DataFrame) -> pd.DataFrame:
    meta = meta.copy()
    meta["month"] = meta["month"].str.strip().str.lower().map(MONTH_MAP)
    meta["month_year"] = meta["month"] + meta["year"].astype(str).str[-2:]
    return meta


# sums the TPM per month, family and location and creates a matrix used for bubble plots, per group (RNA/DNA viral families)
def build_bubble_matrix(group_df: pd.DataFrame, meta: pd.DataFrame, locations_to_include: list) -> pd.DataFrame:
    merged = group_df.merge(
        meta[["sample_id", "location_id", "month_year"]],
        on="sample_id",
        how="left",
    )

    merged = merged[merged["location_id"].isin(locations_to_include)]

    agg_df = (
        merged.groupby(["month_year", "family", "location_id"])
        .agg(
            presence=("tpm", lambda x: int((x > 0).any())),
            sum_TPM=("tpm", "sum"),
        )
        .reset_index()
        .rename(columns={"location_id": "location"})
    )

    return agg_df


# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading TPM-long table: {TPM_LONG_FILE}")
    tpm_long = pd.read_csv(
        TPM_LONG_FILE, sep="\t",
        dtype={"rep_contig": str, "sample_id": str, "tpm": float},
    )

    log(f"Reading taxonomy table: {TAXONOMY_FILE}")
    tax_df = pd.read_csv(TAXONOMY_FILE, sep="\t", dtype=str)

    log(f"Reading family/host-type table: {FAMILY_FILE} (sheet: {FAMILY_SHEET})")
    family_df = pd.read_excel(FAMILY_FILE, sheet_name=FAMILY_SHEET, dtype=str)

    log(f"Reading sample metadata: {METADATA_FILE}")
    metadata = pd.read_csv(METADATA_FILE, sep="\t", dtype=str)

    log("Splitting vOTUs into DNA and RNA groups...")
    rna_df, dna_df = split_by_group(tpm_long, tax_df, family_df)

    rna_df.to_csv(TPM_RNA_OUTPUT, sep="\t", index=False)
    log(f"Output written to: {TPM_RNA_OUTPUT} ({len(rna_df):,} rows)")

    dna_df.to_csv(TPM_DNA_OUTPUT, sep="\t", index=False)
    log(f"Output written to: {TPM_DNA_OUTPUT} ({len(dna_df):,} rows)")

    log("Building month_year labels from sample metadata...")
    meta = build_month_year(metadata)

    log("Building bubble-plot matrix for RNA families...")
    rna_matrix = build_bubble_matrix(rna_df, meta, LOCATIONS_TO_INCLUDE)
    rna_matrix.to_csv(MATRIX_RNA_OUTPUT, sep="\t", index=False)
    log(f"Output written to: {MATRIX_RNA_OUTPUT} ({len(rna_matrix):,} rows)")

    log("Building bubble-plot matrix for DNA families...")
    dna_matrix = build_bubble_matrix(dna_df, meta, LOCATIONS_TO_INCLUDE)
    dna_matrix.to_csv(MATRIX_DNA_OUTPUT, sep="\t", index=False)
    log(f"Output written to: {MATRIX_DNA_OUTPUT} ({len(dna_matrix):,} rows)")

    log("Processing complete!")


if __name__ == "__main__":
    main()