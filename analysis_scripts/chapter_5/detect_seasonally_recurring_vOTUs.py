#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Finds seasonally recurring vOTUs: vOTUs detected in only a few months of each
sampling year, with the detection window at about the same time in both years.
Adds a taxon_all column and calculates the fraction of seasonally recurring
vOTUs per location.

"""

import pandas as pd

# -----------------------------
# INPUT
# -----------------------------

TPM_FILE = "tpm_long.tsv"
METADATA_FILE = "sample_metadata.tsv"
LINEAGES_FILE = "parsed_lineages.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

LOCATIONS_TO_KEEP = ["US", "DS1", "DS2", "EFF"]

MONTH_TO_NUM = {
    "april": 4, "may": 5, "june": 6, "july": 7,
    "august": 8, "september": 9, "october": 10,
}
NUM_TO_MONTH = {v: k.capitalize() for k, v in MONTH_TO_NUM.items()}

MAX_MONTHS_PER_YEAR = 3
MAX_SPAN_CLUSTERED = 3
MAX_YEAR_OFFSET = 1

TAXON_RANKS = ["family", "order", "class", "phylum", "kingdom", "realm"]
TAXON_FALLBACK = "unclassified Viruses"

# -----------------------------
# OUTPUT
# -----------------------------

OUT_FILE = "seasonal_vOTUs_based_on_presence_absence.tsv"
OUT_FILE_BOTH_YEARS = "seasonal_vOTUs_based_on_presence_absence_detected_both_years.tsv"
OUT_STATS_FILE = "seasonal_vOTUs_stats_per_location.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)


# loads the metadata, removes influent samples, turns month names into numbers
def load_metadata(meta_file):
    meta = pd.read_csv(meta_file, sep="\t", dtype={"sample_id": "string"})
    meta = meta[meta["location_id"].isin(LOCATIONS_TO_KEEP)].copy()
    meta["month_num"] = meta["month"].str.lower().map(MONTH_TO_NUM)
    unmapped = meta[meta["month_num"].isna()]["month"].unique()
    if len(unmapped):
        raise SystemExit(f"Unrecognized month name(s) in metadata: {list(unmapped)}")
    meta["month_num"] = meta["month_num"].astype("int8")
    return meta[["sample_id", "location_id", "year", "month_num"]]


# checks for each vOTU per location whether it is seasonally recurring (detected in at most 3 months per year, all within 3 consecutive months, at about the same time in both years)
def call_seasonal_recurrence(tpm, meta):
    df = tpm.merge(meta, on="sample_id", how="inner")
    years = sorted(df["year"].unique())
    if len(years) != 2:
        log(f"WARNING: expected 2 sampling years, found {years}")

    universe = df[["rep_contig", "location_id"]].drop_duplicates()

    det = (df.loc[df["tpm"] > 0, ["rep_contig", "location_id", "year", "month_num"]]
             .drop_duplicates())

    grp = det.groupby(["rep_contig", "location_id", "year"])["month_num"]
    stats = grp.agg(["nunique", "min", "max", "mean"]).reset_index()
    stats.columns = ["rep_contig", "location_id", "year",
                      "n_months", "min_month", "max_month", "midpoint"]
    stats["span"] = stats["max_month"] - stats["min_month"] + 1
    stats["is_up_to_3_months"] = stats["n_months"] <= MAX_MONTHS_PER_YEAR
    stats["is_clustered"] = stats["span"] <= MAX_SPAN_CLUSTERED

    det_sorted = det.sort_values("month_num").copy()
    det_sorted["month_name"] = det_sorted["month_num"].map(NUM_TO_MONTH)
    month_str = (det_sorted.groupby(["rep_contig", "location_id", "year"])["month_name"]
                 .agg(",".join)
                 .reset_index(name="detected_months_str"))
    stats = stats.merge(month_str, on=["rep_contig", "location_id", "year"])

    result = universe
    for yr in years:
        sub = stats.loc[stats["year"] == yr,
                         ["rep_contig", "location_id", "detected_months_str",
                          "n_months", "is_up_to_3_months", "is_clustered", "midpoint"]]
        sub = sub.rename(columns={
            "detected_months_str": f"detected_months_{yr}",
            "n_months": f"n_months_{yr}",
            "is_up_to_3_months": f"up_to_3_months_{yr}",
            "is_clustered": f"clustered_{yr}",
            "midpoint": f"midpoint_{yr}",
        })
        result = result.merge(sub, on=["rep_contig", "location_id"], how="left")

    for yr in years:
        result[f"detected_months_{yr}"] = result[f"detected_months_{yr}"].fillna("")
        result[f"n_months_{yr}"] = result[f"n_months_{yr}"].fillna(0).astype(int)
        result[f"up_to_3_months_{yr}"] = result[f"up_to_3_months_{yr}"].fillna(False)
        result[f"clustered_{yr}"] = result[f"clustered_{yr}"].fillna(False)

    both_have_months = result[f"n_months_{years[0]}"].gt(0) & result[f"n_months_{years[1]}"].gt(0)
    offset = (result[f"midpoint_{years[0]}"] - result[f"midpoint_{years[1]}"]).abs()
    aligned = both_have_months & offset.le(MAX_YEAR_OFFSET)
    all_up_to_3_months = result[f"up_to_3_months_{years[0]}"] & result[f"up_to_3_months_{years[1]}"]
    all_clustered = result[f"clustered_{years[0]}"] & result[f"clustered_{years[1]}"]

    result["window_offset_months"] = offset.round(2).where(both_have_months, "")
    result["aligned_across_years"] = aligned
    result["is_seasonally_recurring"] = both_have_months & all_up_to_3_months & all_clustered & aligned

    result = result.drop(columns=[f"midpoint_{yr}" for yr in years])
    return result, years


# adds taxonomy to each vOTU and creates the 'taxon_all' column with the lowest classified rank, starting with family
def add_taxon_all(result, lineages_file):
    lineages = pd.read_csv(lineages_file, sep="\t")
    result = result.merge(lineages, on="rep_contig", how="left")

    missing = [c for c in TAXON_RANKS if c not in result.columns]
    if missing:
        raise SystemExit(f"Missing expected taxonomy column(s): {missing}")

    clean = {}
    for r in TAXON_RANKS:
        s = result[r].astype("string").str.strip()
        clean[r] = s.mask(s == "", pd.NA)

    family, order, cls, phylum, kingdom, realm = (clean[r] for r in TAXON_RANKS)
    taxon = family
    taxon = taxon.fillna("unclassified " + order)
    taxon = taxon.fillna("unclassified " + cls)
    taxon = taxon.fillna("unclassified " + phylum)
    taxon = taxon.fillna("unclassified " + kingdom)
    taxon = taxon.fillna("unclassified " + realm)
    taxon = taxon.fillna(TAXON_FALLBACK)
    result["taxon_all"] = taxon
    return result


# summarizes per location how many vOTUs are seasonally recurring
def summarize_by_location(result, years):
    both_detected = result[f"n_months_{years[0]}"].gt(0) & result[f"n_months_{years[1]}"].gt(0)
    summary = (result[both_detected]
               .groupby("location_id")["is_seasonally_recurring"]
               .agg(["sum", "count"])
               .rename(columns={"sum": "n_seasonally_recurring", "count": "n_detected_both_years"})
               .reset_index())
    summary["pct"] = (summary["n_seasonally_recurring"] / summary["n_detected_both_years"] * 100).round(1)
    return summary


# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading abundance table: {TPM_FILE}")
    tpm = pd.read_csv(
        TPM_FILE, sep="\t",
        dtype={"rep_contig": "string", "sample_id": "string", "tpm": "float32"},
    )

    log(f"Reading sample metadata: {METADATA_FILE}")
    meta = load_metadata(METADATA_FILE)

    log("Calling seasonal recurrence per vOTU x location")
    result, years = call_seasonal_recurrence(tpm, meta)

    log(f"Reading lineages and adding taxon_all: {LINEAGES_FILE}")
    result = add_taxon_all(result, LINEAGES_FILE)

    result.to_csv(OUT_FILE, sep="\t", index=False)
    n_qualify = int(result["is_seasonally_recurring"].sum())
    n_total = len(result)
    log(f"Output written to: {OUT_FILE} ({n_total:,} vOTU x location rows, "
        f"{n_qualify:,} flagged as seasonally recurring)")

    both_detected = result[f"n_months_{years[0]}"].gt(0) & result[f"n_months_{years[1]}"].gt(0)
    result_both_years = result[both_detected]
    result_both_years.to_csv(OUT_FILE_BOTH_YEARS, sep="\t", index=False)
    log(f"Output written to: {OUT_FILE_BOTH_YEARS} ({len(result_both_years):,} vOTU x location rows "
        f"detected in both years)")

    log("Summarizing seasonally recurring fractions per location")
    summary = summarize_by_location(result, years)
    summary.to_csv(OUT_STATS_FILE, sep="\t", index=False)
    log(f"Output written to: {OUT_STATS_FILE}")
    print(summary.to_string(index=False))

    log("Processing complete!")


if __name__ == "__main__":
    main()