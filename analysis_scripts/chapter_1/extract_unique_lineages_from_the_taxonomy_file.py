#!/usr/bin/env python3

"""
Parses the lineage string in a taxonomy table into fixed ranks (organism,
realm, kingdom, phylum, class, order, family, genus, species) and writes
both the full per-vOTU table with taxonomy split into ranks and a table of unique lineages.
"""

import pandas as pd
import numpy as np

# -----------------------------
# INPUT
# -----------------------------

INPUT_TAXONOMY = "cluster_representatives_taxonomy.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_FULL = "parsed_lineages.tsv"  
OUTPUT_UNIQUE = "unique_lineages.tsv" 

# -----------------------------
# PARAMETERS
# -----------------------------

RANK_PREFIXES = {
    "kingdom": "k_",
    "phylum": "p_",
    "class": "c_",
    "order": "o_",
    "family": "f_",
    "genus": "g_",
    "species": "s_",
}

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
def log(msg: str):
    print(f"[INFO] {msg}", flush=True)

# splits each lineage into separate ranks (organism = Viruses, realm, kingdom, phylum, class, order, family, genus, species). Missing or unclassified ranks are left empty
def parse_lineage(lineage_str: str) -> dict:
    result = {"organism": np.nan, "realm": np.nan, **{rank: np.nan for rank in RANK_PREFIXES}}
    if pd.isna(lineage_str):
        return result

    parts = [p.strip() for p in lineage_str.split(";") if p.strip()]

    for i, part in enumerate(parts):
        part_clean = part[2:] if part.startswith("-_") else part

        if "unclassified" in part_clean.lower():
            continue

        if i == 0:
            result["organism"] = part_clean
        elif i == 1:
            result["realm"] = part_clean
        else:
            for rank, prefix in RANK_PREFIXES.items():
                if part_clean.startswith(prefix):
                    result[rank] = part_clean.replace(prefix, "")

    return result

# applies the parse_lineage function to every row (vOTU) in the taxonomy table
def parse_taxonomy_table(df: pd.DataFrame) -> pd.DataFrame:
    lineage_col = df.columns[-1]

    if not df[lineage_col].astype(str).str.contains(";").any():
        raise ValueError("The detected lineage column does not appear to contain taxonomy strings.")

    parsed = df[lineage_col].apply(parse_lineage)
    parsed_df = pd.DataFrame(parsed.tolist())

    return pd.concat([df[["cluster_id", "rep_contig"]], parsed_df], axis=1)


# -----------------------------
# MAIN
# -----------------------------
def main():
    log(f"Reading taxonomy table: {INPUT_TAXONOMY}")
    df = pd.read_csv(INPUT_TAXONOMY, sep="\t")

    log("Parsing lineage strings into ranks...")
    output = parse_taxonomy_table(df)

    rank_cols = ["organism", "realm"] + list(RANK_PREFIXES)
    unique_lineages = output[rank_cols].drop_duplicates()

    output.to_csv(OUTPUT_FULL, sep="\t", index=False)
    unique_lineages.to_csv(OUTPUT_UNIQUE, sep="\t", index=False)

    log(f"Output written to: {OUTPUT_FULL} ({len(output):,} rows)")
    log(f"Output written to: {OUTPUT_UNIQUE} ({len(unique_lineages):,} unique lineages)")
    log("Processing complete!")


if __name__ == "__main__":
    main()
