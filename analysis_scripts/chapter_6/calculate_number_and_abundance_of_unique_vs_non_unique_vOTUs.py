#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Counts unique and non-unique vOTUs in each sample and sums their TPM. A vOTU is
unique if it is detected at only one timepoint across the whole dataset, and
non-unique otherwise.

"""

import pandas as pd
import numpy as np

# -----------------------------
# INPUT
# -----------------------------

TPM_FILE = "tpm_long.tsv"
METADATA_FILE = "sample_metadata.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

EXCLUDE_LOCATIONS = ["INF"]

MONTH_ABBR = {"april": "Apr", "may": "May", "june": "Jun", "july": "Jul",
              "august": "Aug", "september": "Sep", "october": "Oct"}

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_FILE = "votu_uniqueness_summary.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)


# loads the metadata table without influent, adds a timepoint column
def load_metadata(meta_file: str) -> pd.DataFrame:
    meta = pd.read_csv(meta_file, sep="\t")
    meta = meta[~meta["location_id"].isin(EXCLUDE_LOCATIONS)].copy()
    meta["timepoint"] = meta["year"].astype(str) + "_" + meta["month"].astype(str)
    return meta


# loads the tpm table, adds timepoints
def load_tpm(tpm_file: str, meta: pd.DataFrame) -> pd.DataFrame:
    tpm = pd.read_csv(tpm_file, sep="\t")
    tpm = tpm[tpm["sample_id"].isin(meta["sample_id"])].copy()
    return tpm.merge(meta[["sample_id", "timepoint"]], on="sample_id", how="left")


# labels each vOTU as unique if detected at only one timepoint across locations
def label_uniqueness(tpm: pd.DataFrame) -> pd.DataFrame:
    presence = tpm[tpm["tpm"] > 0][["rep_contig", "timepoint"]].drop_duplicates()
    n_timepoints = presence.groupby("rep_contig").size().reset_index(name="n_timepoints")
    unique_votus = set(n_timepoints.loc[n_timepoints["n_timepoints"] == 1, "rep_contig"])

    tpm = tpm.copy()
    tpm["status"] = np.where(tpm["rep_contig"].isin(unique_votus), "unique", "non_unique")
    return tpm


# counts unique and non-unique vOTUs per sample and sums their TPMs
def build_sample_votu_summary(present: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for sample_id, sub in present.groupby("sample_id"):
        unique_sub = sub[sub["status"] == "unique"]
        non_unique_sub = sub[sub["status"] == "non_unique"]

        rows.append({
            "sample_id": sample_id,
            "n_unique_vOTUs": unique_sub["rep_contig"].nunique(),
            "n_non_unique_vOTUs": non_unique_sub["rep_contig"].nunique(),
            "TPM_unique_vOTUs": unique_sub["tpm"].sum(),
            "TPM_non_unique_vOTUs": non_unique_sub["tpm"].sum(),
        })
    return pd.DataFrame(rows)


# adds each sample's location and timepoint
def add_sample_attrs(table: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    meta = meta.copy()
    meta["timepoint"] = meta["month"].map(MONTH_ABBR) + meta["year"].astype(str).str[-2:]

    table = table.merge(meta[["sample_id", "location_id", "timepoint"]], on="sample_id", how="left")
    table = table[["sample_id", "location_id", "timepoint",
                   "n_unique_vOTUs", "n_non_unique_vOTUs",
                   "TPM_unique_vOTUs", "TPM_non_unique_vOTUs"]]
    return table.sort_values("sample_id").reset_index(drop=True)


# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading sample metadata: {METADATA_FILE}")
    meta = load_metadata(METADATA_FILE)

    log(f"Reading TPM table: {TPM_FILE}")
    tpm = load_tpm(TPM_FILE, meta)

    log("Labeling unique vs. non-unique vOTUs...")
    tpm = label_uniqueness(tpm)
    present = tpm[tpm["tpm"] > 0].copy()

    log("Building per-sample vOTU uniqueness summary...")
    table = build_sample_votu_summary(present)

    log("Merging in sample location and timepoint...")
    table = add_sample_attrs(table, meta)

    table.to_csv(OUTPUT_FILE, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_FILE} ({len(table):,} rows)")

    log("Processing complete!")


if __name__ == "__main__":
    main()