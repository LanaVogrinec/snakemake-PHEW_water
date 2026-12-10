#!/usr/bin/env python3

"""
For each vOTU, finds the longest run of consecutive months it was detected
in, per year and per location. Two months (Jul 2023, Sep 2024) are excluded
from all locations before computing streaks, since each is missing a sample
for one location. Also counts, per location, how many vOTUs were detected
in exactly 1, 2, 3, ... of that location's samples, and, across all
locations combined, how many vOTUs were detected in exactly 1, 2, 3, ...
of the sampling months.
"""

import pandas as pd

# -----------------------------
# INPUT
# -----------------------------

TPM_FILE = "tpm_long.tsv"
METADATA_FILE = "sample_metadata.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_TABLE = "votu_consecutive_months_by_dataset_cumulative.tsv"
OUT_LOCATION_COUNTS = "votu_counts_by_location_all_months.tsv"
OUT_MONTHS_DETECTED = "votu_months_detected_distribution.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

MONTH_ORDER = [
    "january", "february", "march", "april", "may", "june",
    "july", "august", "september", "october", "november", "december",
]
MONTHS_TO_EXCLUDE = {("2023", "july"), ("2024", "september")}
YEARS = ["2023", "2024"]

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)

# creates a per-sample vOTU matrix of presence or absence (1 = vOTU present, 0 = vOTU not present)
def build_detection_matrix(tpm: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    df = tpm.merge(meta, on="sample_id", how="left")
    df["detected"] = df["tpm"] > 0
    presence = df[df["detected"]].drop_duplicates(["rep_contig", "sample_id"])

    mat = (
        presence.assign(det=1)
        .pivot_table(index="rep_contig", columns="sample_id", values="det", fill_value=0)
    )
    return mat.reindex(columns=meta.set_index("sample_id").index, fill_value=0)

# calculates the longest run of consecutive months in which a vOTU was detected
def max_streak(present_months: set, ordered_timepoints: list) -> int:
    max_run = run = 0
    for tp in ordered_timepoints:
        if tp in present_months:
            run += 1
            max_run = max(max_run, run)
        else:
            run = 0
    return max_run

# lists for each vOTU in which timepoints it was detected
def compute_month_sets(mat_sub: pd.DataFrame, sample_to_month: dict) -> dict:
    votu_months = {}
    for votu in mat_sub.index:
        months = {sample_to_month[s] for s, present in mat_sub.loc[votu].items() if present == 1}
        votu_months[votu] = months
    return votu_months

# excludes months from 'MONTHS_TO_EXCLUDE' and calculates for each year and location, how many vOTUs were detected in at least 1,2,3... consecutive months
def compute_filtered_yearly_streaks(mat: pd.DataFrame, meta: pd.DataFrame, sample_groups: dict) -> pd.DataFrame:
    rows = []

    for year in YEARS:
        meta_y = meta[meta["year"].astype(str) == year].copy()
        meta_y = meta_y[~meta_y.apply(lambda r: (str(r["year"]), str(r["month"])) in MONTHS_TO_EXCLUDE, axis=1)]
        meta_y["month"] = pd.Categorical(meta_y["month"], categories=MONTH_ORDER, ordered=True)
        meta_y = meta_y.sort_values("month")

        sample_to_month_y = meta_y.set_index("sample_id")["month"].to_dict()
        mat_y = mat.loc[:, mat.columns.intersection(meta_y["sample_id"])]
        timepoints_y = list(meta_y["month"].astype(str).unique())

        datasets_y = {
            name: mat_y[samples.intersection(mat_y.columns)]
            for name, samples in sample_groups.items()
        }

        streaks_y = {
            name: {
                votu: max_streak(months, timepoints_y)
                for votu, months in compute_month_sets(mat_sub, sample_to_month_y).items()
            }
            for name, mat_sub in datasets_y.items()
        }

        max_k = len(timepoints_y)
        for k in range(1, max_k + 1):
            row = {"max_consecutive_months": k, "year": year}
            row.update({name: sum(v >= k for v in streaks.values()) for name, streaks in streaks_y.items()})
            rows.append(row)

    return pd.DataFrame(rows)

# counts for each location how many vOTUs were detected in exactly 1,2,3 ... samples
def build_location_count_table(mat: pd.DataFrame, locations: dict) -> pd.DataFrame:
    max_samples = max(len(samples) for samples in locations.values())
    columns = {}

    for loc, samples in locations.items():
        valid = [s for s in samples if s in mat.columns]
        if not valid:
            columns[loc] = [0] * max_samples
            continue

        n_detected = mat[valid].sum(axis=1)
        counts = n_detected.value_counts()
        columns[loc] = [int(counts.get(k, 0)) for k in range(1, max_samples + 1)]

    table = pd.DataFrame(columns)
    table.insert(0, "n_samples_detected", range(1, max_samples + 1))
    return table

# counts how many vOTUs were detected in exactly 1,2,3 ... months across all locations together
def build_months_detected_distribution(mat: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    meta = meta.copy()
    meta["month_id"] = meta["year"].astype(str) + "-" + meta["month"].astype(str)

    n_months_per_votu = pd.Series(0, index=mat.index)
    for month_id, samples in meta.groupby("month_id")["sample_id"]:
        valid = [s for s in samples if s in mat.columns]
        if not valid:
            continue
        detected_this_month = mat[valid].sum(axis=1) > 0
        n_months_per_votu += detected_this_month.astype(int)

    n_timepoints = meta["month_id"].nunique()
    counts = n_months_per_votu.value_counts()

    return pd.DataFrame({
        "n_months_detected": range(1, n_timepoints + 1),
        "n_vOTUs": [int(counts.get(k, 0)) for k in range(1, n_timepoints + 1)],
    })


# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading TPM table: {TPM_FILE}")
    TPM = pd.read_csv(TPM_FILE, sep="\t")

    log(f"Reading sample metadata: {METADATA_FILE}")
    meta = pd.read_csv(METADATA_FILE, sep="\t")

    log("Building vOTU x sample detection matrix...")
    mat = build_detection_matrix(TPM, meta)

    sample_meta = meta.set_index("sample_id")
    sample_groups = {
        "all": sample_meta.index,
        "river": sample_meta[sample_meta["sample_type"] == "river"].index,
        "effluent": sample_meta[sample_meta["location_id"] == "EFF"].index,
        "US": sample_meta[sample_meta["location_id"] == "US"].index,
        "DS1": sample_meta[sample_meta["location_id"] == "DS1"].index,
        "DS2": sample_meta[sample_meta["location_id"] == "DS2"].index,
        "influent": sample_meta[sample_meta["location_id"] == "INF"].index,
    }

    log(f"Excluding months from all locations: {sorted(MONTHS_TO_EXCLUDE)}")
    streak_table = compute_filtered_yearly_streaks(mat, meta, sample_groups)
    streak_table.to_csv(OUTPUT_TABLE, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_TABLE}")

    log("Counting vOTUs detected in exactly N samples, per location...")
    locations = {loc: sample_groups[loc] for loc in ["US", "DS1", "DS2", "EFF", "INF"]}
    location_table = build_location_count_table(mat, locations)
    location_table.to_csv(OUT_LOCATION_COUNTS, sep="\t", index=False)
    log(f"Output written to: {OUT_LOCATION_COUNTS}")

    log("Counting vOTUs detected in exactly N months, across all locations...")
    months_table = build_months_detected_distribution(mat, meta)
    months_table.to_csv(OUT_MONTHS_DETECTED, sep="\t", index=False)
    log(f"Output written to: {OUT_MONTHS_DETECTED}")

    log("Processing complete!")


if __name__ == "__main__":
    main()
