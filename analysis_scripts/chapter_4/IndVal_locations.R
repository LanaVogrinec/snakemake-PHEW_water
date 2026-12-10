#!/usr/bin/env Rscript

# Runs indicator species analysis (IndVal) to find vOTUs associated with one
# sampling location (US, DS1, DS2, EFF) or a combination of locations.
# The significant vOTUs are written to a table with their group
# (e.g. "US-DS1-DS2") and their taxon.


library(indicspecies)
library(permute)

# -----------------------------
# INPUT
# -----------------------------

TPM_FILE <- "tpm_long.tsv"
METADATA_FILE <- "sample_metadata.tsv"
TAXONOMY_FILE <- "parsed_lineages.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

ALL_RESULTS_FILE <- "IndVal_location_all_vOTUs.txt"
SIGNIFICANT_RESULTS_FILE <- "IndVal_locations_significant_vOTUs.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

N_PERM <- 999
P_VALUE_THRESHOLD <- 0.05
EXCLUDED_LOCATION <- "INF"
LOCATION_LEVELS <- c("US", "DS1", "DS2", "EFF")
GROUP_LABEL_ORDER <- c("US", "EFF", "DS1", "DS2")
FALLBACK_RANKS <- c("order", "class", "phylum", "kingdom", "realm", "organism")

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
log_msg <- function(msg) cat(sprintf("[INFO] %s\n", msg))

# loads the data, excludes influent samples
load_data <- function(tpm_file, metadata_file) {
  tpm <- read.delim(tpm_file, header = TRUE, sep = "\t", check.names = FALSE)
  meta <- read.delim(metadata_file, header = TRUE, sep = "\t")
  
  meta <- meta[meta$location_id != EXCLUDED_LOCATION, ]
  tpm <- tpm[tpm$sample_id %in% meta$sample_id, ]
  
  list(tpm = tpm, meta = meta)
}

# makes a table with one row per sample and column for each vOTU (tpm values)
build_abundance_matrix <- function(tpm, meta) {
  mat <- as.matrix(xtabs(tpm ~ sample_id + rep_contig, data = tpm))
  meta <- meta[match(rownames(mat), meta$sample_id), ]
  list(matrix = mat, meta = meta)
}

# runs the indicator species analysis (grouping variable = location)
run_indval <- function(abundance_matrix, meta) {
  groups <- factor(meta$location_id, levels = LOCATION_LEVELS)
  set.seed(123)
  multipatt(abundance_matrix, groups, func = "IndVal.g", control = how(nperm = N_PERM))
}

# for each vOTU marked as indicator for a location or combination of locations, it names the group (e.g. US-DS1-DS2)
assign_group_label <- function(sign_df) {
  sign_cols <- paste0("s.", GROUP_LABEL_ORDER)
  labels <- apply(sign_df[, sign_cols], 1, function(row) {
    paste(GROUP_LABEL_ORDER[row == 1], collapse = "-")
  })
  sign_df$group <- labels
  other_cols <- setdiff(colnames(sign_df), c("rep_contig", "group"))
  sign_df[, c("rep_contig", "group", other_cols)]
}

# assigns a taxon to each vOTU, starting with family and assigning the next higher rank if the family is not available
assign_family_all <- function(tax_df) {
  family_all <- ifelse(!is.na(tax_df$family) & tax_df$family != "", tax_df$family, NA)
  
  for (rank in FALLBACK_RANKS) {
    need_fill <- is.na(family_all)
    val <- tax_df[[rank]]
    fill_val <- ifelse(!is.na(val) & val != "", paste("unclassified", val), NA)
    family_all[need_fill] <- fill_val[need_fill]
  }
  
  family_all[is.na(family_all)] <- "unclassified"
  family_all
}

# adds the assigned vOTU taxon to the table of vOTUs marked as 'significant' by the IndVal analysis
add_taxon <- function(sign_df, tax_df) {
  tax_df$family_all <- assign_family_all(tax_df)
  merged <- merge(sign_df, tax_df[, c("rep_contig", "family_all")], by = "rep_contig",
                  all.x = TRUE, sort = FALSE)
  merged$taxon <- merged$family_all
  merged$family_all <- NULL
  other_cols <- setdiff(colnames(merged), c("rep_contig", "group", "taxon"))
  merged[, c("rep_contig", "group", "taxon", other_cols)]
}

# -----------------------------
# MAIN
# -----------------------------

main <- function() {
  log_msg(sprintf("Reading TPM-long table: %s", TPM_FILE))
  log_msg(sprintf("Reading sample metadata: %s", METADATA_FILE))
  data <- load_data(TPM_FILE, METADATA_FILE)
  
  log_msg("Building abundance matrix...")
  built <- build_abundance_matrix(data$tpm, data$meta)
  
  log_msg(sprintf("Running IndVal (multipatt, IndVal.g, %d permutations)...", N_PERM))
  indval <- run_indval(built$matrix, built$meta)
  
  capture.output(summary(indval), file = ALL_RESULTS_FILE)
  log_msg(sprintf("Output written to: %s", ALL_RESULTS_FILE))
  
  results_df <- data.frame(rep_contig = rownames(indval$sign), indval$sign)
  significant_results <- subset(results_df, p.value < P_VALUE_THRESHOLD)
  
  log_msg("Assigning combined group labels...")
  significant_results <- assign_group_label(significant_results)
  
  log_msg(sprintf("Reading taxonomy table: %s", TAXONOMY_FILE))
  tax_df <- read.delim(TAXONOMY_FILE, sep = "\t", stringsAsFactors = FALSE)
  
  log_msg("Adding each vOTU's taxon (family, else next non-blank higher rank)...")
  significant_results <- add_taxon(significant_results, tax_df)
  
  write.table(significant_results, file = SIGNIFICANT_RESULTS_FILE, sep = "\t",
              quote = FALSE, row.names = FALSE)
  log_msg(sprintf("Output written to: %s", SIGNIFICANT_RESULTS_FILE))
  
  log_msg(sprintf("Total vOTUs tested: %d", nrow(results_df)))
  log_msg(sprintf("Significant indicator vOTUs: %d", nrow(significant_results)))
  log_msg("Processing complete!")
}

main()