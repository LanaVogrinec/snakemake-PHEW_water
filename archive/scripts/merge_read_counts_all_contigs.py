#!/usr/bin/env python3

import argparse
import re
import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser()

    parser.add_argument("--viral-reps", required=True)
    parser.add_argument("--files", nargs="+", required=True)
    parser.add_argument("--sample-names", nargs="+", required=True)
    parser.add_argument("--out", required=True)

    return parser.parse_args()


def strip_cluster_suffix(contig):
    """
    Remove trailing '_cluster_xxx' if present.
    """
    return re.sub(r"_cluster_\d+$", "", str(contig))


def load_coverm(filename, sample_name, rep_set):
    """
    Read a CoverM table (plain or gzipped), keep only representative contigs,
    and return a dataframe indexed by contig.
    """

    df = pd.read_csv(filename, sep="\t", compression="infer")

    df.columns = df.columns.str.strip()

    read_cols = [c for c in df.columns if "Read" in c and "Count" in c]
    if len(read_cols) != 1:
        raise ValueError(f"Expected exactly one Read Count column in {filename}")

    read_col = read_cols[0]

    df["Contig"] = df["Contig"].astype(str).str.strip()

    df = df[df["Contig"].isin(rep_set)]

    df = df[["Contig", read_col]].copy()
    df.columns = ["rep_contig", sample_name]

    return df.set_index("rep_contig")


def main():

    args = parse_args()

    if len(args.files) != len(args.sample_names):
        raise ValueError("Number of files and sample names differs.")

    reps = pd.read_csv(args.viral_reps, sep="\t")

    reps["rep_contig_original"] = reps["rep_contig"]
    reps["rep_contig"] = reps["rep_contig"].apply(strip_cluster_suffix)

    rep_set = set(reps["rep_contig"])

    merged = reps.set_index("rep_contig")

    for file, sample in zip(args.files, args.sample_names):
        counts = load_coverm(file, sample, rep_set)
        merged = merged.join(counts, how="left")

    sample_columns = args.sample_names
    merged[sample_columns] = merged[sample_columns].fillna(0).astype(int)

    merged = merged.reset_index()

    # restore original representative IDs containing "_cluster_*"
    merged["rep_contig"] = merged["rep_contig_original"]
    merged = merged.drop(columns=["rep_contig_original"])

    cols = ["rep_contig"] + [c for c in merged.columns if c != "rep_contig"]
    merged = merged[cols]

    merged.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()