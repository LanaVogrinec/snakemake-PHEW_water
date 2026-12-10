#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Summarizes the per-vOTU DESeq2-style distance x flow interaction model fit by
fit_deseq2_distance_flow_model.R for each origin (US, EFF) separately, and compares
the two origins with a Mann-Whitney U test on each coefficient.
"""

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

# -----------------------------
# INPUT
# -----------------------------

INTERACTION_US = "deseq2_distance_flow_interaction_model_centered_US.tsv"
INTERACTION_EFF = "deseq2_distance_flow_interaction_model_centered_EFF.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

INTERACTION_SUMMARY = "deseq2_distance_flow_interaction_model_centered_summary_per_origin.tsv"
INTERACTION_COMPARISON = "deseq2_distance_flow_interaction_model_centered_comparison_US_vs_EFF.tsv"
INTERACTION_EXCLUDED = "deseq2_distance_flow_interaction_model_centered_excluded_unreliable_fits.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

INTERACTION_COEFS = ["distance_km_coef", "flow_m3s_coef", "interaction_coef"]
INTERACTION_PVALUE_COLS = {
    "distance_km_coef": ("distance_km_pvalue", "distance_km_padj"),
    "flow_m3s_coef": ("flow_m3s_pvalue", "flow_m3s_padj"),
    "interaction_coef": ("interaction_pvalue", "interaction_padj"),
}

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)


# flag vOTUs marked as unreliable due to an unreliable fit
def flag_unreliable(df):
    notes = df["fit_note"].fillna("").astype(str)
    return notes.str.contains("alternation limit reached") | notes.str.contains("did not converge")


# drop the unreliable vOTUs from the comparison
def drop_unreliable(df, origin_label):
    unreliable = flag_unreliable(df)
    log(f"{origin_label}: dropping {int(unreliable.sum())} of {len(df)} vOTUs with an unreliable fit "
        f"(dispersion or regression did not converge)")
    excluded = df[unreliable].copy()
    excluded["origin"] = origin_label
    return df[~unreliable].copy(), excluded


# summarize the distance, flow and interaction coefficients per origin of vOTUs (effluent vs. upstream)
def summarize_interaction_origin(df, origin_label):
    rows = []
    for coef_col in INTERACTION_COEFS:
        pval_col, padj_col = INTERACTION_PVALUE_COLS[coef_col]
        coef = df[coef_col].values
        pval = df[pval_col].values
        padj = df[padj_col].values
        pct_change = 100 * (np.exp(coef) - 1)

        rows.append({
            "origin": origin_label,
            "coefficient": coef_col,
            "n_vOTUs": len(df),
            "median_coef": float(np.median(coef)),
            "mean_coef": float(np.mean(coef)),
            "median_pct_change_per_unit": float(np.median(pct_change)),
            "mean_pct_change_per_unit": float(np.mean(pct_change)),
            "pct_negative_coef": 100 * float((coef < 0).mean()),
            "pct_positive_coef": 100 * float((coef > 0).mean()),
            "pct_significant_raw_p_lt_0.05": 100 * float((pval < 0.05).mean()),
            "pct_significant_padj_lt_0.05": 100 * float((padj < 0.05).mean()),
        })
    return rows

# compare coefficients between vOTUs of different origins with the Mann-Whitney U test
def compare_interaction_origins(us_df, eff_df):
    rows = []
    for coef_col in INTERACTION_COEFS:
        us_vals = us_df[coef_col].values
        eff_vals = eff_df[coef_col].values
        u_stat, p = mannwhitneyu(eff_vals, us_vals, alternative="two-sided")
        rows.append({
            "coefficient": coef_col,
            "n_US": len(us_vals), "n_EFF": len(eff_vals),
            "median_US": float(np.median(us_vals)), "median_EFF": float(np.median(eff_vals)),
            "mean_US": float(np.mean(us_vals)), "mean_EFF": float(np.mean(eff_vals)),
            "U_statistic": u_stat, "pvalue": p,
            "note": "Mann-Whitney U, EFF vs. US, unreliable fits already excluded",
        })
    return pd.DataFrame(rows)

# -----------------------------
# MAIN
# -----------------------------

def main():
    log(f"Reading interaction model outputs: {INTERACTION_US}, {INTERACTION_EFF}")
    us_df = pd.read_csv(INTERACTION_US, sep="\t")
    eff_df = pd.read_csv(INTERACTION_EFF, sep="\t")

    us_clean, us_excluded = drop_unreliable(us_df, "US")
    eff_clean, eff_excluded = drop_unreliable(eff_df, "EFF")
    pd.concat([us_excluded, eff_excluded], ignore_index=True).to_csv(INTERACTION_EXCLUDED, sep="\t", index=False)
    log(f"Output written to: {INTERACTION_EXCLUDED}")

    summary = pd.DataFrame(summarize_interaction_origin(us_clean, "US") + summarize_interaction_origin(eff_clean, "EFF"))
    summary.to_csv(INTERACTION_SUMMARY, sep="\t", index=False)
    log(f"Output written to: {INTERACTION_SUMMARY}")

    comparison = compare_interaction_origins(us_clean, eff_clean)
    comparison.to_csv(INTERACTION_COMPARISON, sep="\t", index=False)
    log(f"Output written to: {INTERACTION_COMPARISON}")

    print()
    print(summary.to_string(index=False))
    print()
    print(comparison.to_string(index=False))
    print()
    print("[INFO] The 'interaction_coef' row above is the direct answer to: does flow")
    print("[INFO] change the distance-decay rate differently for US- vs. EFF-origin vOTUs?")

    log("Processing complete!")


if __name__ == "__main__":
    main()