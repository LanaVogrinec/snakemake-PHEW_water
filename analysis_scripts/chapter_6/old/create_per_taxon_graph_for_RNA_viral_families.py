#!/usr/bin/env python3
"""
Per-family relative-abundance bar plot.

For each sample, bins every vOTU's TPM into one of:
  - "DNA viral families"  -- one collapsed group: every family classified as
    DNA in the reference table, PLUS vOTUs with no family-level
    classification but class == "Caudoviricetes" (per your call: these count
    as DNA even though they're not resolved to family).
  - each individual RNA-classified family, kept separate (not collapsed).
  - "Unclassified" -- no family-level classification and not Caudoviricetes,
    OR a family that IS present in the taxonomy but has no entry in the
    DNA/RNA reference table (this second case is a coverage gap, not a real
    "unclassified" vOTU -- see unmatched_families.tsv).

Then plots a stacked bar chart of % of total TPM per sample (computed
directly from each sample's own total TPM across all vOTUs, not assumed),
x-axis grouped by location first, then timepoint in chronological order
within each location.

This is a first-pass, "show every RNA family" version, per your request --
with 20-30+ RNA families this legend will be long and some colors will be
close together. If it's hard to read once you see it, the natural next step
(per the dataviz guidance) is small multiples -- one mini panel per family --
rather than trying to fix it with more colors.

Inputs:
  TPM_LONG_FILE      -- rep_contig, sample_id, tpm
  LINEAGES_FILE      -- cluster_id, rep_contig, organism, realm, kingdom,
                         phylum, class, order, family, genus, species
  FAMILY_HOSTS_FILE  -- family, host_groups, host_kingdoms, host_domain,
                         DNA_RNA, phage, infects_plants
  METADATA_FILE      -- sample_id, location_id, sample_type, year, month

Outputs (in OUTPUT_DIR):
  family_group_tpm_pct.tsv     -- sample x group_label pct-of-total-TPM table
                                  (the data behind the plot, long format).
  family_group_barplot.png/.pdf
  unmatched_families.tsv       -- families found in the taxonomy with no
                                  entry in FAMILY_HOSTS_FILE. These get
                                  binned into "Unclassified" for now --
                                  check this file and extend the reference
                                  table if any of these should really be
                                  DNA or RNA.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# -----------------------------
# CONFIG
# -----------------------------

TPM_LONG_FILE = Path("/DATB/scratch/lanav/PHEW/snakemake-PHEW_water/results/merged/tpm_long.tsv")
LINEAGES_FILE = Path("/DATB/scratch/lanav/PHEW/snakemake-PHEW_water/results/analysis/leiden_clustering/sixth_analysis_09_2026/taxonomy_analysis/parsed_lineages_full.tsv")
METADATA_FILE = Path("/DATB/scratch/lanav/PHEW/snakemake-PHEW_water/results/analysis/leiden_clustering/sixth_analysis_09_2026/sample_metadata_noApr24.tsv")

# PLACEHOLDER -- point this at wherever you save the uploaded file
FAMILY_HOSTS_FILE = Path("list_of_families_and_hosts.xlsx")

OUTPUT_DIR = Path("family_barplot_outputs")

EXCLUDE_LOCATIONS = ["influent"]

DNA_GROUP_LABEL = "DNA viral families"
UNCLASSIFIED_LABEL = "Unclassified"
CAUDO_CLASS_NAME = "Caudoviricetes"

MONTH_ABBR = {"april": "Apr", "may": "May", "june": "Jun", "july": "Jul",
              "august": "Aug", "september": "Sep", "october": "Oct"}
MONTH_ORDER = {"april": 4, "may": 5, "june": 6, "july": 7,
               "august": 8, "september": 9, "october": 10}

# order in which locations appear along the x-axis (left to right)
LOCATION_ORDER = ["US", "DS1", "DS2", "effluent"]

# neutral colors for the two non-RNA buckets
DNA_COLOR = "#c9c9c9"           # light gray -- kept muted, shouldn't pop
UNCLASSIFIED_COLOR = "#6e6e6e"  # darker, clearly distinguishable from DNA


def log(*args):
    print("[INFO]", *args, file=sys.stderr)


# -----------------------------
# LOADERS
# -----------------------------

def load_metadata():
    meta = pd.read_csv(METADATA_FILE, sep="\t")
    meta = meta[~meta["location_id"].isin(EXCLUDE_LOCATIONS)].copy()
    meta["month_lc"] = meta["month"].str.lower()
    meta["timepoint"] = meta["month_lc"].map(MONTH_ABBR) + meta["year"].astype(str).str[-2:]
    meta["month_order"] = meta["month_lc"].map(MONTH_ORDER)
    log(f"{len(meta)} samples retained after excluding {EXCLUDE_LOCATIONS}")
    return meta


def load_tpm_long():
    log("Reading TPM table:", TPM_LONG_FILE)
    df = pd.read_csv(TPM_LONG_FILE, sep="\t")
    log(f"{len(df)} (rep_contig, sample_id) TPM rows loaded")
    return df


def load_lineages():
    log("Reading taxonomy:", LINEAGES_FILE)
    df = pd.read_csv(LINEAGES_FILE, sep="\t")
    return df[["rep_contig", "family", "class"]]


def load_family_hosts():
    log("Reading family/DNA-RNA reference:", FAMILY_HOSTS_FILE)
    df = pd.read_excel(FAMILY_HOSTS_FILE)
    return df[["family", "DNA_RNA"]]


# -----------------------------
# CLASSIFICATION
# -----------------------------

def assign_group(family, virus_class, family_to_dna_rna, unmatched_families):
    has_family = isinstance(family, str) and family.strip() != ""

    if has_family:
        dna_rna = family_to_dna_rna.get(family)
        if dna_rna == "DNA":
            return DNA_GROUP_LABEL
        elif dna_rna == "RNA":
            return family
        else:
            # family IS resolved in the taxonomy, but has no entry (or an
            # unexpected DNA_RNA value) in the reference table -- a coverage
            # gap, flagged rather than silently guessed.
            unmatched_families.add(family)
            return UNCLASSIFIED_LABEL

    if isinstance(virus_class, str) and virus_class.strip() == CAUDO_CLASS_NAME:
        return DNA_GROUP_LABEL

    return UNCLASSIFIED_LABEL


def build_group_table(tpm_long, lineages, family_hosts):
    family_to_dna_rna = dict(zip(family_hosts["family"], family_hosts["DNA_RNA"]))

    merged = tpm_long.merge(lineages, on="rep_contig", how="left", indicator=True)
    n_no_taxonomy = (merged["_merge"] == "left_only").sum()
    if n_no_taxonomy:
        log(f"WARNING: {n_no_taxonomy} TPM rows had no taxonomy match "
            f"(rep_contig not found in {LINEAGES_FILE}) -- dropped, not "
            f"counted in any group")
    merged = merged[merged["_merge"] == "both"].drop(columns=["_merge"])

    unmatched_families = set()
    merged["group_label"] = [
        assign_group(fam, cls, family_to_dna_rna, unmatched_families)
        for fam, cls in zip(merged["family"], merged["class"])
    ]

    if unmatched_families:
        log(f"WARNING: {len(unmatched_families)} families found in the taxonomy "
            f"but missing from {FAMILY_HOSTS_FILE} -- binned into "
            f"'{UNCLASSIFIED_LABEL}' for now. See unmatched_families.tsv.")

    grouped = merged.groupby(["sample_id", "group_label"])["tpm"].sum().reset_index()
    return grouped, sorted(unmatched_families)


def to_percent(grouped, tpm_long):
    total_per_sample = tpm_long.groupby("sample_id")["tpm"].sum().rename("total_tpm")
    grouped = grouped.merge(total_per_sample, on="sample_id", how="left")
    grouped["pct_tpm"] = 100 * grouped["tpm"] / grouped["total_tpm"]
    return grouped


# -----------------------------
# PLOTTING
# -----------------------------

def build_palette(rna_families):
    """One fixed color per RNA family, drawn from a large qualitative
    palette (tab20 + tab20b + tab20c = 60 distinguishable-ish colors). This
    is explicitly not run through the CVD-safety validator -- with 20-30+
    categories that check can't pass anyway. Assignment is stable (sorted by
    name) as long as the same set of families is present across reruns."""
    colors = []
    for name in ("tab20", "tab20b", "tab20c"):
        cmap = plt.get_cmap(name)
        colors.extend([cmap(i) for i in range(cmap.N)])
    n = len(rna_families)
    if n > len(colors):
        log(f"WARNING: {n} RNA families but only {len(colors)} distinguishable "
            f"palette colors available -- some will repeat.")
    return {fam: colors[i % len(colors)] for i, fam in enumerate(sorted(rna_families))}


def make_plot(grouped_pct, meta):
    order_df = (
        meta.drop_duplicates("sample_id")
        .assign(loc_rank=lambda d: d["location_id"].apply(
            lambda x: LOCATION_ORDER.index(x) if x in LOCATION_ORDER else len(LOCATION_ORDER)))
        .sort_values(["loc_rank", "year", "month_order"])
    )
    sample_order = order_df["sample_id"].tolist()
    x_labels = [f"{row.location_id}\n{row.timepoint}" for row in order_df.itertuples()]

    pivot = grouped_pct.pivot(index="sample_id", columns="group_label", values="pct_tpm").fillna(0)
    pivot = pivot.reindex(sample_order).fillna(0)

    rna_families = [c for c in pivot.columns if c not in (DNA_GROUP_LABEL, UNCLASSIFIED_LABEL)]
    palette = build_palette(rna_families)

    # DNA at the bottom, RNA families sorted by average abundance (largest
    # last, so the biggest bars sit at the top and are easiest to read),
    # Unclassified on top
    rna_sorted = pivot[rna_families].mean().sort_values(ascending=False).index.tolist()
    stack_order = [c for c in [DNA_GROUP_LABEL] + rna_sorted + [UNCLASSIFIED_LABEL]
                   if c in pivot.columns]

    colors = []
    for c in stack_order:
        if c == DNA_GROUP_LABEL:
            colors.append(DNA_COLOR)
        elif c == UNCLASSIFIED_LABEL:
            colors.append(UNCLASSIFIED_COLOR)
        else:
            colors.append(palette[c])

    fig, ax = plt.subplots(figsize=(max(14, 0.35 * len(sample_order)), 8))
    bottom = np.zeros(len(pivot))
    x = np.arange(len(pivot))
    for c, color in zip(stack_order, colors):
        ax.bar(x, pivot[c].values, bottom=bottom, width=0.85, color=color, label=c,
               edgecolor="white", linewidth=0.3)
        bottom += pivot[c].values

    ax.set_xticks(x)
    ax.set_xticklabels(x_labels, rotation=90, fontsize=7)
    ax.set_ylabel("% of total TPM")
    ax.set_ylim(0, 100)
    ax.set_title("Relative abundance (% of total TPM) by viral family group")

    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[::-1], labels[::-1], bbox_to_anchor=(1.01, 1), loc="upper left",
              fontsize=6, ncol=1, frameon=False)

    fig.tight_layout()
    return fig


# -----------------------------
# MAIN
# -----------------------------

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    meta = load_metadata()
    tpm_long = load_tpm_long()
    lineages = load_lineages()
    family_hosts = load_family_hosts()

    grouped, unmatched_families = build_group_table(tpm_long, lineages, family_hosts)
    grouped_pct = to_percent(grouped, tpm_long)

    grouped_pct.to_csv(OUTPUT_DIR / "family_group_tpm_pct.tsv", sep="\t", index=False)
    log(f"Wrote family_group_tpm_pct.tsv ({len(grouped_pct)} rows)")

    if unmatched_families:
        pd.DataFrame({"family": unmatched_families}).to_csv(
            OUTPUT_DIR / "unmatched_families.tsv", sep="\t", index=False
        )
        log(f"Wrote unmatched_families.tsv ({len(unmatched_families)} families)")

    grouped_pct = grouped_pct[grouped_pct["sample_id"].isin(meta["sample_id"])]

    fig = make_plot(grouped_pct, meta)
    fig.savefig(OUTPUT_DIR / "family_group_barplot.png", dpi=200)
    fig.savefig(OUTPUT_DIR / "family_group_barplot.pdf")
    log("Wrote family_group_barplot.png / .pdf")

    log("Done.")


if __name__ == "__main__":
    main()