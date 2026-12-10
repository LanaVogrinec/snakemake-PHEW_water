#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Calculates the relative abundance of every vOTU in every sample as transcripts per million (TPM).
TPM = the read count divided by the length of the vOTU representative, scaled so that the values
of one sample add up to one million. Writes the TPM and the presence/absence (TPM > 0)
for every vOTU in every sample.
"""

import argparse
import os
import pandas as pd

# -----------------------------
# PARAMETERS
# -----------------------------

NON_SAMPLE_COLS = ["rep_contig", "cluster_id", "rep_contig_length", "singleton"]

# -----------------------------
# FUNCTIONS
# -----------------------------

# reads the input and output files defined in the Snakemake rule
def parse_args():
    p = argparse.ArgumentParser(description="Calculate TPM and presence/absence")
    p.add_argument("--input", required=True, help="Filtered read count table (vOTUs x samples)")
    p.add_argument("--output_tpm", required=True, help="Output long TPM table")
    p.add_argument("--output_pa", required=True, help="Output long presence/absence table")
    return p.parse_args()

# prints a progress message
def log(msg):
    print(f"[INFO] {msg}", flush=True)

# finds columns in the count table that contain samples
def get_sample_columns(df):
    if "rep_contig_length" not in df.columns:
        raise ValueError("Missing 'rep_contig_length' column")

    sample_cols = [c for c in df.columns if c not in NON_SAMPLE_COLS]
    if not sample_cols:
        raise ValueError("No sample columns detected")

    non_numeric = [c for c in sample_cols if not pd.api.types.is_numeric_dtype(df[c])]
    if non_numeric:
        raise ValueError(
            f"These columns are not numeric, so they are not samples: {non_numeric}. "
            f"Add them to NON_SAMPLE_COLS."
        )
    return sample_cols

# calculates tpm for each vOTU x sample
def calculate_tpm(df, sample_cols):
    tpm = df.copy()
    length_kb = df["rep_contig_length"] / 1000.0

    for col in sample_cols:
        rpk = df[col] / length_kb
        total = rpk.sum()
        tpm[col] = (rpk / total) * 1e6 if total != 0 else 0.0
    return tpm


# -----------------------------
# MAIN
# -----------------------------

def main():
    args = parse_args()

    log(f"Reading read counts: {args.input}")
    df = pd.read_csv(args.input, sep="\t")
    sample_cols = get_sample_columns(df)
    log(f"Detected {len(sample_cols)} samples")

    log("Calculating TPM")
    tpm = calculate_tpm(df, sample_cols)
    tpm_long = tpm.melt(id_vars=["rep_contig"], value_vars=sample_cols, var_name="sample_id", value_name="tpm")

    presence = tpm_long.assign(presence=(tpm_long["tpm"] > 0).astype(int))[["rep_contig", "sample_id", "presence"]]

    os.makedirs(os.path.dirname(args.output_tpm) or ".", exist_ok=True)
    tpm_long.to_csv(args.output_tpm, sep="\t", index=False)
    presence.to_csv(args.output_pa, sep="\t", index=False)
    log("Done")


if __name__ == "__main__":
    main()