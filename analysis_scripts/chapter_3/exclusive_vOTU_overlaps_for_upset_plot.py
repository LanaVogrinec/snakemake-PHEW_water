#!/usr/bin/env python3
"""
Computes exclusive vOTU overlap per timepoint across all possible
combinations of sampling locations. A vOTU counts toward a combination only if
it is present in every location in that combination AND absent from every other location that month.
Produces one output table with the number of exclusive vOTUs for each combination and timepoint, and their
fraction: the exclusive count divided by the number of distinct vOTUs found in any of the locations of that combination.
"""

import itertools
import pandas as pd

# -----------------------------
# INPUT
# -----------------------------

TPM_LONG_FILE = "tpm_long.tsv"
METADATA_FILE = "sample_metadata.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_TABLE_FRACTION = "shared_vOTUs_per_month_year_exclusive_fraction.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

EXCLUDED_LOCATIONS = ["INF"]
MONTH_MAP = {
    "january": "Jan", "february": "Feb", "march": "Mar", "april": "Apr",
    "may": "May", "june": "Jun", "july": "Jul", "august": "Aug",
    "september": "Sep", "october": "Oct", "november": "Nov", "december": "Dec",
}

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}")

# loads the TPM long table and sample metadata, and merges them
def load_data(tpm_file, metadata_file):
    tpm_df = pd.read_csv(
        tpm_file, sep="\t",
        dtype={"sample_id": str, "rep_contig": str, "tpm": float},
    )
    metadata = pd.read_csv(metadata_file, sep="\t", dtype={"sample_id": str})

    df = tpm_df.merge(metadata, on="sample_id", how="left")
    df["presence"] = (df["tpm"] > 0).astype(int)
    df = df[df["presence"] == 1].copy()
    df = df[~df["location_id"].isin(EXCLUDED_LOCATIONS)]
    return df

# adds a month_year (timepoint) column
def format_month_year(df):
    df["month"] = df["month"].str.strip().str.lower().map(MONTH_MAP)
    df["month_year"] = df["month"] + df["year"].astype(str).str[-2:]
    return df

# creates every possible combination of locations
def get_all_combinations(locations):
    combos = []
    for r in range(1, len(locations) + 1):
        combos.extend(itertools.combinations(locations, r))
    return combos

# lists vOTUs present in each location, per timepoint
def build_presence_sets(df_my, locations):
    return {
        loc: set(df_my.loc[df_my["location_id"] == loc, "rep_contig"])
        for loc in locations
    }

# finds the vOTUs present in all locations of a combination and absent from all other locations
def exclusive_overlap(sets_per_loc, combo, all_locations):
    shared = set.intersection(*(sets_per_loc[loc] for loc in combo))
    outside = set(all_locations) - set(combo)
    if outside:
        shared = shared - set.union(*(sets_per_loc[loc] for loc in outside))
    return shared

# finds the vOTUs present in at least one location of the combination (for calculation of fractions)
def combo_own_union(sets_per_loc, combo):
    return set.union(*(sets_per_loc[loc] for loc in combo))

# per timepoint and combination / unique location, counts the vOTUs present exclusively there and calculates their fractions (divides by combo_own_union output)
def build_results_table(df, locations, all_combos):
    results = []
    for my in sorted(df["month_year"].unique()):
        df_my = df[df["month_year"] == my]
        votus_per_loc = build_presence_sets(df_my, locations)

        for combo in all_combos:
            exclusive_votus = exclusive_overlap(votus_per_loc, combo, locations)
            union_votus = combo_own_union(votus_per_loc, combo)
            fraction = len(exclusive_votus) / len(union_votus) if union_votus else 0.0

            results.append({
                "year": int("20" + my[-2:]),
                "month": my[:3],
                "month_year": my,
                "combination": "+".join(combo),
                "n_locations_in_combo": len(combo),
                "num_shared_vOTUs": len(exclusive_votus),
                "union_vOTUs": len(union_votus),
                "fraction_vOTUs": fraction,
            })
    return pd.DataFrame(results)


# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading TPM long table: {TPM_LONG_FILE}")
    log(f"Reading sample metadata: {METADATA_FILE}")
    df = load_data(TPM_LONG_FILE, METADATA_FILE)
    df = format_month_year(df)

    locations = sorted(df["location_id"].unique())
    log(f"Locations found: {locations}")

    all_combos = get_all_combinations(locations)
    log(f"Generated {len(all_combos)} combinations (all subset sizes 1..{len(locations)})")

    log("Computing exclusive vOTU overlap and fractions per month_year x combination...")
    results = build_results_table(df, locations, all_combos)

    fraction_cols = [
        "year", "month", "month_year", "combination", "n_locations_in_combo",
        "num_shared_vOTUs", "union_vOTUs", "fraction_vOTUs",
    ]
    results[fraction_cols].to_csv(OUTPUT_TABLE_FRACTION, sep="\t", index=False)
    log(f"fractions written to: {OUTPUT_TABLE_FRACTION}")

    log("Processing complete!")


if __name__ == "__main__":
    main()