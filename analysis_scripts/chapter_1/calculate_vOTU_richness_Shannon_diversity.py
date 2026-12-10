#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Calculates per-sample vOTU richness and Shannon diversity from 
the TPM table, and merges the result with sample metadata.
"""

import pandas as pd
import numpy as np

# -----------------------------
# INPUT
# -----------------------------
TPM_LONG = "tpm_long.tsv"
SAMPLE_METADATA = "sample_metadata.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_SUMMARY = "vOTU_richness_Shannon_diversity.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)

# calculates Shannon diversity and vOTU richness from the tpm_long table for vOTUs with TPM > 0. 
def calculate_metrics(tpm_long: pd.DataFrame) -> pd.DataFrame:
    tpm_long["presence"] = (tpm_long["tpm"] > 0).astype(int)

    richness = (
        tpm_long[tpm_long["presence"] == 1]
        .groupby("sample_id")
        .size()
        .reset_index(name="vOTU_richness")
    )

    tpm_nonzero = tpm_long[tpm_long["tpm"] > 0].copy()
    tpm_nonzero["total"] = tpm_nonzero.groupby("sample_id")["tpm"].transform("sum")
    tpm_nonzero["p_i"] = tpm_nonzero["tpm"] / tpm_nonzero["total"]
    shannon = (
        tpm_nonzero.groupby("sample_id")["p_i"]
        .apply(lambda x: -(x * np.log(x)).sum())
        .reset_index(name="Shannon_H")
    )

    summary = richness.merge(shannon, on="sample_id", how="outer")
    summary[["vOTU_richness", "Shannon_H"]] = summary[["vOTU_richness", "Shannon_H"]].fillna(0)

    return summary


# -----------------------------
# MAIN
# -----------------------------
def main():
    log(f"Reading sample metadata: {SAMPLE_METADATA}")
    metadata = pd.read_csv(SAMPLE_METADATA, sep="\t")
    log(f"Loaded metadata for {metadata.shape[0]:,} samples")

    log(f"Reading TPM-long table: {TPM_LONG}")
    tpm_long = pd.read_csv(TPM_LONG, sep="\t")
    log(f"Loaded {tpm_long.shape[0]:,} rows")

    log("Calculating vOTU richness and Shannon diversity...")
    summary = calculate_metrics(tpm_long)

    summary = summary.merge(metadata, on="sample_id", how="left")

    summary.to_csv(OUTPUT_SUMMARY, sep="\t", index=False)
    log(f"Output written to: {OUTPUT_SUMMARY}")
    log("Columns: sample_id, vOTU_richness, Shannon_H + metadata")
    log("Processing complete!")


if __name__ == "__main__":
    main()