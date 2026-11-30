#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import pandas as pd
import os
from datetime import datetime


def parse_args():
    p = argparse.ArgumentParser(description="Calculate TPM and presence/absence")
    p.add_argument("--input", required=True)
    p.add_argument("--output_tpm", required=True)
    p.add_argument("--output_pa", required=True)
    return p.parse_args()


def log(msg):
    print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {msg}", flush=True)


CONTIG_COL = "rep_contig"


# Columns of the representatives table that are not samples
NON_SAMPLE_COLS = {
    "rep_contig",
    "cluster_id",
    "rep_contig_length",
    "singleton",
}


def get_sample_cols(df):
    return [c for c in df.columns if c not in NON_SAMPLE_COLS]


def main():
    args = parse_args()

    log(f"Reading input: {args.input}")
    df = pd.read_csv(args.input, sep="\t")

    log("Checking required column")
    if "rep_contig_length" not in df.columns:
        raise ValueError("Missing 'rep_contig_length' column")

    log("Selecting sample columns")
    read_cols = get_sample_cols(df)

    if len(read_cols) == 0:
        raise ValueError("No sample columns detected")

    skipped = [c for c in df.columns if c in NON_SAMPLE_COLS]
    log(f"Skipped non-sample columns: {skipped}")

    non_numeric = [c for c in read_cols if not pd.api.types.is_numeric_dtype(df[c])]
    if non_numeric:
        raise ValueError(
            f"These columns are not numeric, so they are not samples: {non_numeric}. "
            f"Add them to NON_SAMPLE_COLS."
        )

    log(f"Detected {len(read_cols)} samples")

    log("Calculating TPM")
    tpm_df = df.copy()

    lengths_kb = df["rep_contig_length"] / 1000.0

    for col in read_cols:
        rpk = df[col] / lengths_kb
        rpk_sum = rpk.sum()

        if rpk_sum == 0:
            tpm_df[col] = 0.0
        else:
            tpm_df[col] = (rpk / rpk_sum) * 1e6

    log("Reshaping to long format")
    tpm_long = tpm_df.melt(
        id_vars=[CONTIG_COL],
        value_vars=read_cols,
        var_name="sample_id",
        value_name="tpm"
    )

    log("Creating presence/absence table")
    pa_long = tpm_long.copy()
    pa_long["presence"] = (pa_long["tpm"] > 0).astype(int)
    pa_long = pa_long[[CONTIG_COL, "sample_id", "presence"]]

    log("Writing outputs")
    os.makedirs(os.path.dirname(args.output_tpm), exist_ok=True)

    tpm_long.to_csv(args.output_tpm, sep="\t", index=False)
    pa_long.to_csv(args.output_pa, sep="\t", index=False)

    log("Done")


if __name__ == "__main__":
    main()