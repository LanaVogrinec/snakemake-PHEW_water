import pandas as pd
import numpy as np

# ============================================================
# INPUT FILES
# ============================================================

tpm_file = "/DATB/scratch/lanav/PHEW/snakemake-PHEW_water/results/merged/tpm_long.tsv"

metadata_file = "/DATB/scratch/lanav/PHEW/snakemake-PHEW_water/results/analysis/leiden_clustering/sixth_analysis_09_2026/sample_metadata_noApr24.tsv"

taxonomy_file = "/DATB/scratch/lanav/PHEW/snakemake-PHEW_water/results/analysis/leiden_clustering/sixth_analysis_09_2026/taxonomy_analysis/parsed_lineages_full.tsv"

# ============================================================
# OUTPUT FILES
# ============================================================

votu_output = "timepoint_votu_uniqueness_summary.tsv"

taxon_output = "timepoint_taxon_percentages.tsv"

votu_location_output = "timepoint_location_votu_uniqueness_summary.tsv"

taxon_location_output = "timepoint_location_taxon_percentages.tsv"

taxon_unique_nonunique_output = (
    "timepoint_location_taxon_unique_nonunique_tpm.tsv"
)

# ============================================================
# LOAD DATA
# ============================================================

tpm = pd.read_csv(
    tpm_file,
    sep="\t"
)

metadata = pd.read_csv(
    metadata_file,
    sep="\t"
)

taxonomy = pd.read_csv(
    taxonomy_file,
    sep="\t"
)

# ============================================================
# REMOVE INFLUENT
# ============================================================

metadata = metadata[
    metadata["location_id"] != "influent"
].copy()

# ============================================================
# CREATE TIMEPOINT
# ============================================================

metadata["timepoint"] = (
    metadata["year"].astype(str)
    + "_"
    + metadata["month"].astype(str)
)

metadata["timepoint_location"] = (
    metadata["timepoint"]
    + "_"
    + metadata["location_id"]
)

# ============================================================
# KEEP ONLY NON-INFLUENT SAMPLES
# ============================================================

tpm = tpm[
    tpm["sample_id"].isin(metadata["sample_id"])
].copy()

# ============================================================
# CLEAN rep_contig
# Remove "_cluster..." and everything after it
# ============================================================

tpm["rep_contig_clean"] = tpm["rep_contig"].str.replace(
    r"_cluster.*$",
    "",
    regex=True
)

# ============================================================
# MERGE METADATA
# ============================================================

tpm = tpm.merge(
    metadata[
        [
            "sample_id",
            "timepoint",
            "location_id",
            "timepoint_location"
        ]
    ],
    on="sample_id",
    how="left"
)

# ============================================================
# CREATE family_all COLUMN
# family -> order -> class -> phylum -> kingdom -> realm
# ============================================================

def assign_taxon(row):

    family = str(row["family"]).strip()
    order = str(row["order"]).strip()
    cls = str(row["class"]).strip()
    phylum = str(row["phylum"]).strip()
    kingdom = str(row["kingdom"]).strip()
    realm = str(row["realm"]).strip()

    if family not in ["", "NA", "nan"]:
        return family

    if order not in ["", "NA", "nan"]:
        return f"unclassified {order}"

    if cls not in ["", "NA", "nan"]:
        return f"unclassified {cls}"

    if phylum not in ["", "NA", "nan"]:
        return f"unclassified {phylum}"

    if kingdom not in ["", "NA", "nan"]:
        return f"unclassified {kingdom}"

    if realm not in ["", "NA", "nan"]:
        return f"unclassified {realm}"

    return "unclassified Viruses"

taxonomy["family_all"] = taxonomy.apply(
    assign_taxon,
    axis=1
)

# ============================================================
# MERGE TAXONOMY
# ============================================================

tpm = tpm.merge(
    taxonomy[
        ["rep_contig", "family_all"]
    ],
    left_on="rep_contig_clean",
    right_on="rep_contig",
    how="left"
)

# ============================================================
# DETERMINE UNIQUE vs NON-UNIQUE vOTUs
# Unique = detected in exactly one timepoint
# ============================================================

presence = (
    tpm[tpm["tpm"] > 0]
    [["rep_contig_clean", "timepoint"]]
    .drop_duplicates()
)

n_timepoints = (
    presence
    .groupby("rep_contig_clean")
    .size()
    .reset_index(name="n_timepoints")
)

unique_votus = set(
    n_timepoints.loc[
        n_timepoints["n_timepoints"] == 1,
        "rep_contig_clean"
    ]
)

# ============================================================
# LABEL UNIQUE / NON-UNIQUE
# ============================================================

tpm["status"] = np.where(
    tpm["rep_contig_clean"].isin(unique_votus),
    "unique",
    "non_unique"
)

present = tpm[
    tpm["tpm"] > 0
].copy()

# ============================================================
# TABLE 1
# TIMEPOINT-LEVEL vOTU SUMMARY
# ============================================================

votu_rows = []

for tp, sub in present.groupby("timepoint"):

    unique_sub = sub[
        sub["status"] == "unique"
    ]

    non_unique_sub = sub[
        sub["status"] == "non_unique"
    ]

    unique_votus_n = (
        unique_sub["rep_contig_clean"]
        .nunique()
    )

    non_unique_votus_n = (
        non_unique_sub["rep_contig_clean"]
        .nunique()
    )

    tpm_unique = unique_sub["tpm"].sum()

    tpm_non_unique = non_unique_sub["tpm"].sum()

    votu_rows.append({
        "timepoint": tp,
        "unique_vOTUs": unique_votus_n,
        "non_unique_vOTUs": non_unique_votus_n,
        "TPM_unique": tpm_unique,
        "TPM_non_unique": tpm_non_unique,
        "pct_unique_TPM":
            100 * tpm_unique /
            (tpm_unique + tpm_non_unique)
            if (tpm_unique + tpm_non_unique) > 0
            else 0
    })

votu_table = pd.DataFrame(votu_rows)

votu_table.to_csv(
    votu_output,
    sep="\t",
    index=False
)

# ============================================================
# TABLE 2
# TIMEPOINT-LEVEL TAXON COMPOSITION (% TPM)
# ============================================================

taxon_abundance = (
    tpm.groupby(
        ["timepoint", "family_all"],
        as_index=False
    )["tpm"]
    .sum()
)

taxon_abundance["percent"] = (
    taxon_abundance["tpm"]
    /
    taxon_abundance.groupby("timepoint")["tpm"]
    .transform("sum")
    * 100
)

taxon_wide = (
    taxon_abundance
    .pivot(
        index="timepoint",
        columns="family_all",
        values="percent"
    )
    .fillna(0)
)

taxon_wide.reset_index(inplace=True)

taxon_wide.to_csv(
    taxon_output,
    sep="\t",
    index=False
)

# ============================================================
# TABLE 3
# TIMEPOINT + LOCATION vOTU SUMMARY
# ============================================================

votu_location_rows = []

for tpl, sub in present.groupby("timepoint_location"):

    unique_sub = sub[
        sub["status"] == "unique"
    ]

    non_unique_sub = sub[
        sub["status"] == "non_unique"
    ]

    unique_votus_n = (
        unique_sub["rep_contig_clean"]
        .nunique()
    )

    non_unique_votus_n = (
        non_unique_sub["rep_contig_clean"]
        .nunique()
    )

    tpm_unique = unique_sub["tpm"].sum()

    tpm_non_unique = non_unique_sub["tpm"].sum()

    votu_location_rows.append({
        "timepoint_location": tpl,
        "unique_vOTUs": unique_votus_n,
        "non_unique_vOTUs": non_unique_votus_n,
        "TPM_unique": tpm_unique,
        "TPM_non_unique": tpm_non_unique,
        "pct_unique_TPM":
            100 * tpm_unique /
            (tpm_unique + tpm_non_unique)
            if (tpm_unique + tpm_non_unique) > 0
            else 0
    })

votu_location_table = pd.DataFrame(
    votu_location_rows
)

votu_location_table.to_csv(
    votu_location_output,
    sep="\t",
    index=False
)

# ============================================================
# TABLE 4
# TIMEPOINT + LOCATION TAXON COMPOSITION (% TPM)
# ============================================================

taxon_location_abundance = (
    tpm.groupby(
        ["timepoint_location", "family_all"],
        as_index=False
    )["tpm"]
    .sum()
)

taxon_location_abundance["percent"] = (
    taxon_location_abundance["tpm"]
    /
    taxon_location_abundance.groupby(
        "timepoint_location"
    )["tpm"]
    .transform("sum")
    * 100
)

taxon_location_wide = (
    taxon_location_abundance
    .pivot(
        index="timepoint_location",
        columns="family_all",
        values="percent"
    )
    .fillna(0)
)

taxon_location_wide.reset_index(inplace=True)

taxon_location_wide.to_csv(
    taxon_location_output,
    sep="\t",
    index=False
)

# ============================================================
# TABLE 5
# TIMEPOINT + LOCATION
# TAXON TPM SPLIT INTO UNIQUE / NON-UNIQUE
# WIDE FORMAT
# ============================================================

taxon_status_abundance = (
    present.groupby(
        [
            "timepoint_location",
            "family_all",
            "status"
        ],
        as_index=False
    )["tpm"]
    .sum()
)

taxon_status_abundance["taxon_status"] = (
    taxon_status_abundance["family_all"]
    + "_"
    + taxon_status_abundance["status"]
)

taxon_status_wide = (
    taxon_status_abundance
    .pivot(
        index="timepoint_location",
        columns="taxon_status",
        values="tpm"
    )
    .fillna(0)
)

taxon_status_wide.reset_index(inplace=True)

taxon_status_wide.to_csv(
    taxon_unique_nonunique_output,
    sep="\t",
    index=False
)

# ============================================================
# SUMMARY
# ============================================================

print("Written:")
print(votu_output)
print(taxon_output)
print(votu_location_output)
print(taxon_location_output)
print(taxon_unique_nonunique_output)