#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Computes the Bray-Curtis dissimilarity matrix between samples from a
long-format TPM table, then runs non-metric multidimensional scaling
(NMDS) on that matrix and merges the resulting coordinates with sample
metadata.
"""

import pandas as pd
from sklearn.metrics import pairwise_distances
from sklearn.manifold import MDS

# -----------------------------
# INPUT
# -----------------------------

TPM_LONG = "tpm_long.tsv"
METADATA_FILE = "sample_metadata.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_BC_MATRIX = "BrayCurtis_distance_matrix.tsv"
OUTPUT_NMDS = "NMDS_coordinates.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)

# changes the long format of the tpm_long into a wide format needed for other functions
def load_long_format(input_file: str) -> pd.DataFrame:
    log(f"Reading long-format table: {input_file}")
    df = pd.read_csv(input_file, sep="\t")
    log(f"Loaded {df.shape[0]:,} rows")

    wide = df.pivot_table(index="sample_id", columns="rep_contig", values="tpm", fill_value=0)
    log(f"Pivoted to wide format: {wide.shape[0]} samples x {wide.shape[1]} vOTUs")
    return wide

# computes Bray-Curtis distances between pairs of samples
def compute_braycurtis(wide_df: pd.DataFrame) -> pd.DataFrame:
    log("Computing Bray-Curtis distance matrix...")
    dist_matrix = pairwise_distances(wide_df.to_numpy(), metric="braycurtis")
    bc_df = pd.DataFrame(dist_matrix, index=wide_df.index, columns=wide_df.index)
    bc_df.index.name = "sample_id"
    log("Bray-Curtis distance matrix computed")
    return bc_df

# performs NMDS on the Bray-Curtis distance matrix
def compute_nmds(dist_matrix, sample_ids, n_components: int = 2) -> pd.DataFrame:
    log("Performing NMDS (2D, non-metric)...")
    mds = MDS(
        n_components=n_components,
        dissimilarity="precomputed",
        metric=False,
        random_state=42,
        n_init=10,
        max_iter=500,
    )
    nmds_coords = mds.fit_transform(dist_matrix)
    log(f"NMDS completed. Stress value: {mds.stress_:.4f}")

    nmds_df = pd.DataFrame(nmds_coords, columns=[f"NMDS{i + 1}" for i in range(n_components)], index=sample_ids)
    nmds_df.index.name = "sample_id"
    return nmds_df


# -----------------------------
# MAIN
# -----------------------------

def main():
    wide_df = load_long_format(TPM_LONG)

    log(f"Reading sample metadata: {METADATA_FILE}")
    metadata = pd.read_csv(METADATA_FILE, sep="\t")
    log(f"Loaded metadata for {metadata.shape[0]:,} samples")

    bc_df = compute_braycurtis(wide_df)
    bc_df.to_csv(OUTPUT_BC_MATRIX, sep="\t")
    log(f"Bray-Curtis matrix written to: {OUTPUT_BC_MATRIX}")

    nmds_df = compute_nmds(bc_df.to_numpy(), bc_df.index)
    nmds_df_reset = nmds_df.reset_index().merge(metadata, on="sample_id", how="left")
    nmds_df_reset.to_csv(OUTPUT_NMDS, sep="\t", index=False)
    log(f"NMDS + metadata output written to: {OUTPUT_NMDS}")
    log("Processing complete!")


if __name__ == "__main__":
    main()