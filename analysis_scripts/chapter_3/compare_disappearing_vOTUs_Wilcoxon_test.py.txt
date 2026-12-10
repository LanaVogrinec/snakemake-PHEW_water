#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Compares the percentage of disappearing vOTUs per timepoint between
effluent-derived (EFF) and upstream-derived (US) vOTUs with a paired,
two-sided Wilcoxon test. 
"""

import pandas as pd
from scipy.stats import wilcoxon

# -----------------------------
# INPUT
# -----------------------------

CATEGORY_COUNTS_FILE = "category_counts_per_timepoint.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_WILCOXON = "wilcoxon_disappearing_vOTUs_EFF_vs_US.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

TESTED_CATEGORY = "disappearing"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)


# loads the input file
def load_percentages(counts_file, category):
    counts = pd.read_csv(counts_file, sep="\t")
    pct = counts[counts["zero_category"] == category].pivot(
        index="timepoint", columns="origin", values="pct_of_timepoint"
    )
    all_timepoints = counts["timepoint"].unique()
    pct = pct.reindex(all_timepoints).fillna(0)
    return pct


# runs Wilcoxon test 
def run_wilcoxon(pct):
    w_stat, p = wilcoxon(pct["EFF"], pct["US"], alternative="two-sided")
    return pd.DataFrame([{
        "category": TESTED_CATEGORY,
        "n_timepoints": len(pct),
        "median_pct_EFF": float(pct["EFF"].median()),
        "median_pct_US": float(pct["US"].median()),
        "W_statistic": float(w_stat),
        "p_value": float(p),
        "test": "paired Wilcoxon signed-rank, two-sided, EFF vs. US",
    }])


# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading category counts: {CATEGORY_COUNTS_FILE}")
    pct = load_percentages(CATEGORY_COUNTS_FILE, TESTED_CATEGORY)

    result = run_wilcoxon(pct)
    result.to_csv(OUTPUT_WILCOXON, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_WILCOXON}")

    print()
    print(result.to_string(index=False))
    print()

    log("Processing complete!")


if __name__ == "__main__":
    main()