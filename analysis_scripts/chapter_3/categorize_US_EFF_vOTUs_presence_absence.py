#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Builds, per origin (US and EFF), a table of exclusive vOTUs (present
at the origin, absent from the other) with their presence/absence vector,
assigns a category (persisting / recurring / disappearing) and taxonomy.
Also writes the full raw count table needed by the DESeq2 R script for
size-factor normalization on the whole community, and per-timepoint
category counts (used for the composition figure). The full raw count table
and table with categorized vOTUs for the effluent are written twice -
once without Sep24 (used for the model) and once with Sep24 (used for abundance
change tables).
"""

import pandas as pd

# -----------------------------
# INPUT
# -----------------------------

RAW_COUNTS_FILE = "reps_read_counts_samples_filtered.tsv"
META_FILE = "sample_metadata.tsv"
TAXONOMY_FILE = "parsed_lineages.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_FULL_PIVOT = "full_pivot_raw_counts.tsv"
OUTPUT_CATEGORIZED_US = "vOTU_US_categorized.tsv"
OUTPUT_CATEGORIZED_EFF = "vOTU_EFF_categorized.tsv"
OUTPUT_CATEGORY_COUNTS = "category_counts_per_timepoint.tsv"
OUTPUT_FULL_PIVOT_WITH_SEP24 = "full_pivot_raw_counts_with_Sep24.tsv"
OUTPUT_CATEGORIZED_EFF_WITH_SEP24 = "vOTU_EFF_categorized_with_Sep24.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

EXCLUDED_TIMEPOINTS = {"2023_july", "2024_september"}
EXCLUDED_TIMEPOINTS_WITH_SEP24 = {"2023_july"}

TAXON_FALLBACK_RANKS = ["family", "order", "class", "phylum", "kingdom", "realm", "organism"]

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)

# reads the input tables, merges them and creates the 'timepoint' column
def load_rawcounts_and_metadata(raw_counts_file, meta_file):
    wide = pd.read_csv(raw_counts_file, sep="\t")
    meta = pd.read_csv(meta_file, sep="\t")

    id_cols = [c for c in ["rep_contig", "cluster_id", "rep_contig_length"] if c in wide.columns]
    sample_cols = [c for c in wide.columns if c not in id_cols]
    long = wide.melt(id_vars=id_cols, value_vars=sample_cols, var_name="sample_id", value_name="raw_count")

    df = long.merge(meta, on="sample_id", how="left")
    unmatched = df["location_id"].isna().sum()
    if unmatched:
        log(f"WARNING: {unmatched} rows had no matching sample_id in {meta_file} and were dropped.")
    df = df.dropna(subset=["location_id"])

    df["timepoint"] = df["year"].astype(int).astype(str) + "_" + df["month"].str.lower()
    df = df[df["location_id"].isin(["EFF", "DS1", "DS2", "US"])]
    return df


# creates a table with one row per vOTU x timepoint and one column per location read counts (raw reads)
def build_pivot(df):
    pivot = df.pivot_table(
        index=["rep_contig", "timepoint"], columns="location_id", values="raw_count",
        aggfunc="sum", fill_value=0,
    ).reset_index()

    for col in ["EFF", "DS1", "DS2", "US"]:
        if col not in pivot.columns:
            pivot[col] = 0
    for col in ["EFF", "DS1", "DS2", "US"]:
        pivot[col] = pivot[col].astype(int)
    return pivot

# drops the excluded timepoints defined in the parameters
def drop_excluded_timepoints(pivot, excluded_timepoints):
    before = len(pivot)
    pivot = pivot[~pivot["timepoint"].isin(excluded_timepoints)].copy()
    log(f"Dropped {before - len(pivot)} rows for excluded timepoints {sorted(excluded_timepoints)} "
        f"(kept {len(pivot)} of {before})")
    log(f"Timepoints kept: {sorted(pivot['timepoint'].unique())}")
    return pivot

# loads the taxonomy table and joins all the ranks into one lineage in a single column
def load_taxonomy(taxonomy_file):
    taxonomy = pd.read_csv(taxonomy_file, sep="\t")
    taxonomy_cols = ["organism", "realm", "kingdom", "phylum", "class", "order", "family", "genus", "species"]
    taxonomy[taxonomy_cols] = taxonomy[taxonomy_cols].fillna("")
    taxonomy["full_taxonomy"] = taxonomy[taxonomy_cols].apply(
        lambda row: "; ".join([str(x).strip() for x in row if str(x).strip() != ""]), axis=1
    )
    return taxonomy[["rep_contig"] + taxonomy_cols + ["full_taxonomy"]]

# merges the taxonomy table with the one row per vOTU x timepoint table
def merge_taxonomy(pivot, taxonomy):
    taxonomy = taxonomy.drop_duplicates("rep_contig")
    out = pivot.merge(taxonomy, on="rep_contig", how="left")
    n_unmatched = int(out["full_taxonomy"].isna().sum())
    log(f"vOTU-timepoint rows without a taxonomy match: {n_unmatched} of {len(out)}")
    if n_unmatched > 0.05 * len(out):
        log("WARNING: more than 5% of rows have no taxonomy match - check the rep_contig names "
            "in the count table vs parsed_lineages.tsv")
    return out

# adds a column named 'taxon_all' which contains the lowest possible classified rank per vOTU
def add_taxon_all_column(pivot):
    pivot = pivot.copy()
    normalized = {rank: pivot[rank].fillna("").astype(str).str.strip() for rank in TAXON_FALLBACK_RANKS}

    taxon_all = normalized["family"].copy()
    still_missing = taxon_all == ""
    for rank in TAXON_FALLBACK_RANKS[1:]:
        candidate = normalized[rank]
        use_this = still_missing & (candidate != "")
        taxon_all = taxon_all.where(~use_this, "unclassified " + candidate)
        still_missing = still_missing & (candidate == "")
    taxon_all = taxon_all.where(~still_missing, "unclassified")

    pivot["taxon_all"] = taxon_all
    return pivot

# classifies each row (vOTU x timepoint) into one of the categories: persisting, recurring, disappearing
def zero_category(d1_present, d2_present):
    if d1_present and d2_present:
        return "persisting"
    elif not d1_present and d2_present:
        return "recurring"
    else:
        return "disappearing"

# keeps the vOTUs found at the origin but not at the other source, and adds the category, presence vector and number of timepoints
def build_origin_vector_table(pivot, origin_col, exclude_col, origin_label, count_col_name):
    sub = pivot[(pivot[origin_col] > 0) & (pivot[exclude_col] == 0)].copy()

    sub["origin_present"] = 1
    sub["DS1_present"] = (sub["DS1"] > 0).astype(int)
    sub["DS2_present"] = (sub["DS2"] > 0).astype(int)
    sub["zero_category"] = [
        zero_category(bool(d1), bool(d2)) for d1, d2 in zip(sub["DS1_present"], sub["DS2_present"])
    ]
    sub["presence_vector"] = sub.apply(
        lambda x: f"[{x['origin_present']}, {x['DS1_present']}, {x['DS2_present']}]", axis=1
    )
    sub["origin"] = origin_label
    sub["origin_abundance"] = sub[origin_col]

    counts = (
        sub.groupby("rep_contig")["timepoint"].nunique()
        .reset_index().rename(columns={"timepoint": count_col_name})
    )
    return sub.merge(counts, on="rep_contig", how="left")

# counts how many vOTUs are in each category, per source and timepoint and calculates percentages
def category_counts_per_timepoint(us_table, eff_table):
    rows = []
    for origin_label, table in [("US", us_table), ("EFF", eff_table)]:
        grouped = table.groupby(["timepoint", "zero_category"]).size().reset_index(name="n_vOTUs")
        totals = table.groupby("timepoint").size().to_dict()
        grouped["origin"] = origin_label
        grouped["n_total_this_timepoint"] = grouped["timepoint"].map(totals)
        grouped["pct_of_timepoint"] = 100 * grouped["n_vOTUs"] / grouped["n_total_this_timepoint"]
        rows.append(grouped)
    counts = pd.concat(rows, ignore_index=True)
    return counts[["origin", "timepoint", "zero_category", "n_vOTUs", "n_total_this_timepoint", "pct_of_timepoint"]]


# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading raw counts: {RAW_COUNTS_FILE}")
    log(f"Reading sample metadata: {META_FILE}")
    df = load_rawcounts_and_metadata(RAW_COUNTS_FILE, META_FILE)
    pivot_all = build_pivot(df)
    pivot = drop_excluded_timepoints(pivot_all, EXCLUDED_TIMEPOINTS)
    pivot_with_sep24 = drop_excluded_timepoints(pivot_all, EXCLUDED_TIMEPOINTS_WITH_SEP24)

    pivot[["rep_contig", "timepoint", "EFF", "DS1", "DS2", "US"]].to_csv(OUTPUT_FULL_PIVOT, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_FULL_PIVOT}")
    pivot_with_sep24[["rep_contig", "timepoint", "EFF", "DS1", "DS2", "US"]].to_csv(
        OUTPUT_FULL_PIVOT_WITH_SEP24, sep="\t", index=False
    )
    log(f"Output written to: {OUTPUT_FULL_PIVOT_WITH_SEP24}")

    log(f"Reading taxonomy: {TAXONOMY_FILE}")
    taxonomy = load_taxonomy(TAXONOMY_FILE)
    pivot = merge_taxonomy(pivot, taxonomy)
    pivot = add_taxon_all_column(pivot)

    log("Building US-origin and EFF-origin categorized tables...")
    us_table = build_origin_vector_table(pivot, "US", "EFF", "US", "us_timepoint_count")
    eff_table = build_origin_vector_table(pivot, "EFF", "US", "EFF", "eff_timepoint_count")

    us_table.to_csv(OUTPUT_CATEGORIZED_US, sep="\t", index=False)
    eff_table.to_csv(OUTPUT_CATEGORIZED_EFF, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_CATEGORIZED_US}, {OUTPUT_CATEGORIZED_EFF}")

    pivot_with_sep24 = merge_taxonomy(pivot_with_sep24, taxonomy)
    pivot_with_sep24 = add_taxon_all_column(pivot_with_sep24)
    eff_table_with_sep24 = build_origin_vector_table(pivot_with_sep24, "EFF", "US", "EFF", "eff_timepoint_count")
    eff_table_with_sep24.to_csv(OUTPUT_CATEGORIZED_EFF_WITH_SEP24, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_CATEGORIZED_EFF_WITH_SEP24}")

    log("Counting vOTUs per category, per timepoint, per origin...")
    counts = category_counts_per_timepoint(us_table, eff_table)
    counts.to_csv(OUTPUT_CATEGORY_COUNTS, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_CATEGORY_COUNTS}")

    for label, table in [("US", us_table), ("EFF", eff_table)]:
        vc = table["zero_category"].value_counts()
        log(f"{label} category breakdown: " + ", ".join(
            f"{cat}={vc.get(cat, 0)}" for cat in ["persisting", "recurring", "disappearing"]
        ))

    log("Processing complete!")


if __name__ == "__main__":
    main()