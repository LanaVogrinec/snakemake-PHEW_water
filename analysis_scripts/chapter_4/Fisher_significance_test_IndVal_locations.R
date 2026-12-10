#!/usr/bin/env Rscript

# Runs a per-taxon Fisher's exact test for each IndVal location group (US,
# DS1, ..., US-DS1-DS2, etc.) against all other groups combined, on the
# significant vOTUs from the location-based IndVal analysis.


# -----------------------------
# INPUT
# -----------------------------

INDVAL_FILE <- "IndVal_locations_significant_vOTUs.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_TABLE <- "IndVal_family_enrichment_locations.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
log_msg <- function(msg) cat(sprintf("[INFO] %s\n", msg))

# performs Fisher's exact test for one taxon within one group vs. all other groups
run_taxon_fisher <- function(data, target_group, tax) {
  in_taxon <- data$taxon == tax
  in_group <- data$group == target_group
  
  yes_taxon <- sum(in_taxon & in_group, na.rm = TRUE)
  no_taxon <- sum(in_taxon & !in_group, na.rm = TRUE)
  yes_other <- sum(!in_taxon & in_group, na.rm = TRUE)
  no_other <- sum(!in_taxon & !in_group, na.rm = TRUE)
  
  contingency <- matrix(c(yes_taxon, no_taxon, yes_other, no_other), nrow = 2, byrow = TRUE)
  fisher_res <- fisher.test(contingency)
  contingency_corrected <- contingency + 0.5
  odds_ratio_corrected <- (contingency_corrected[1, 1] * contingency_corrected[2, 2]) /
    (contingency_corrected[1, 2] * contingency_corrected[2, 1])
  se_log_or_corrected <- sqrt(sum(1 / contingency_corrected))

  data.frame(
    group = target_group,
    taxon = tax,
    n_indicator_vOTUs_within_group_taxon = yes_taxon,
    n_indicator_vOTUs_outside_group_taxon = no_taxon,
    total_taxon = yes_taxon + no_taxon,
    n_indicator_vOTUs_within_group = sum(in_group),
    n_indicator_vOTUs_outside_group = sum(!in_group),
    proportion_in_group = yes_taxon / (yes_taxon + no_taxon),
    odds_ratio = unname(fisher_res$estimate),
    odds_ratio_corrected = odds_ratio_corrected,
    ci_lower_corrected = exp(log(odds_ratio_corrected) - qnorm(0.975) * se_log_or_corrected),
    ci_higher_corrected = exp(log(odds_ratio_corrected) + qnorm(0.975) * se_log_or_corrected),
    p_value = fisher_res$p.value,
    stringsAsFactors = FALSE
  )
}

# runs run_taxon_fisher for every taxon in one group and adjusts the p-values
run_group_fisher <- function(data, target_group) {
  taxa <- sort(unique(data$taxon))
  results <- lapply(taxa, function(tax) run_taxon_fisher(data, target_group, tax))
  results <- do.call(rbind, results)
  results$p_adj <- p.adjust(results$p_value, method = "BH")
  results[order(results$p_adj), ]
}

# -----------------------------
# MAIN
# -----------------------------

main <- function() {
  log_msg(sprintf("Reading IndVal significant vOTUs: %s", INDVAL_FILE))
  df <- read.delim(INDVAL_FILE, sep = "\t", stringsAsFactors = FALSE)
  
  groups <- sort(unique(df$group))
  log_msg(sprintf("Running Fisher's exact tests for %d groups...", length(groups)))
  
  all_results <- lapply(groups, function(gr) {
    log_msg(sprintf("Running: %s", gr))
    run_group_fisher(df, gr)
  })
  final <- do.call(rbind, all_results)
  rownames(final) <- NULL
  
  write.table(final, OUTPUT_TABLE, sep = "\t", quote = FALSE, row.names = FALSE)
  log_msg(sprintf("Output written to: %s", OUTPUT_TABLE))
  log_msg("Processing complete!")
}

main()