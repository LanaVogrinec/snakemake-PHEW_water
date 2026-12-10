#!/usr/bin/env Rscript

# Runs a per-taxon Fisher's exact test for each location, testing whether a
# taxon is enriched among seasonally recurring vOTUs compared with all other
# vOTUs detected in both years. For every significantly enriched taxon, counts
# how many vOTUs were detected in each sampled month.

library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(tibble)

# -----------------------------
# INPUT
# -----------------------------

SEASONAL_FILE <- "seasonal_vOTUs_based_on_presence_absence.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

TAXON_COL <- "taxon_all"
MIN_TAXON_N <- 1
PADJ_THRESHOLD <- 0.05

SAMPLED_MONTHS <- list(
  `2023` = c("April", "May", "June", "July", "August", "September", "October"),
  `2024` = c("May", "June", "July", "August", "September", "October")
)

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_ENRICHMENT <- "taxon_enrichment_seasonally_recurring_vOTUs.tsv"
OUTPUT_MONTH_COUNTS <- "enriched_taxon_month_counts.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
log_msg <- function(...) {
  cat("[INFO]", ..., "\n")
}


# runs Fisher's exact test for every taxon per location to test whether a taxon is enriched among seasonally recurring vOTUs compared to all other vOTUs
taxon_enrichment <- function(df, taxon_col, min_taxon_n) {

  counts <- df %>%
    count(.data[[taxon_col]], seasonal_group, name = "n") %>%
    pivot_wider(names_from = seasonal_group, values_from = n, values_fill = 0)

  for (cat_name in c("seasonally_recurring", "not_seasonally_recurring")) {
    if (!cat_name %in% colnames(counts)) counts[[cat_name]] <- 0
  }

  counts$total <- counts$seasonally_recurring + counts$not_seasonally_recurring
  grand_total <- sum(counts$total)
  total_recurring <- sum(counts$seasonally_recurring)
  total_not_recurring <- grand_total - total_recurring

  test_rows <- which(!is.na(counts[[taxon_col]]) & counts$total >= min_taxon_n)

  results <- map_dfr(test_rows, function(i) {
    taxon <- counts[[taxon_col]][i]
    a <- counts$seasonally_recurring[i]
    b <- counts$total[i] - a
    c <- total_recurring - a
    d <- total_not_recurring - b

    ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2))
    odds_ratio_corrected <- ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
    se_log_or_corrected <- sqrt(1 / (a + 0.5) + 1 / (b + 0.5) + 1 / (c + 0.5) + 1 / (d + 0.5))

    tibble(
      taxon = taxon,
      n_seasonally_recurring_vOTUs_taxon = a,
      n_all_taxon_vOTUs = counts$total[i],
      n_seasonally_recurring_vOTUs_total = total_recurring,
      n_all_vOTUs_per_location = grand_total,
      odds_ratio = unname(ft$estimate),
      odds_ratio_corrected = odds_ratio_corrected,
      ci_lower_corrected = exp(log(odds_ratio_corrected) - qnorm(0.975) * se_log_or_corrected),
      ci_higher_corrected = exp(log(odds_ratio_corrected) + qnorm(0.975) * se_log_or_corrected),
      p_value = ft$p.value
    )
  })

  results %>%
    mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
    mutate(direction = ifelse(odds_ratio > 1, "enriched", "depleted")) %>%
    arrange(p_adj)
}


# changes the text string of detected months into a list of single months
parse_months <- function(months_str) {
  if (is.na(months_str) || months_str == "") return(character(0))
  strsplit(months_str, ",")[[1]]
}


# counts how many seasonally recurring vOTUs were detected in each month, per significantly enriched taxon
enriched_taxon_month_counts <- function(df, enrichment_sig, taxon_col, sampled_months) {

  map_dfr(seq_len(nrow(enrichment_sig)), function(i) {
    tax <- enrichment_sig$taxon[i]
    sub <- df %>% filter(.data[[taxon_col]] == tax)

    map_dfr(names(sampled_months), function(yr) {
      month_col <- paste0("detected_months_", yr)
      months_detected <- unlist(lapply(sub[[month_col]], parse_months))
      counts <- table(factor(months_detected, levels = sampled_months[[yr]]))

      tibble(
        taxon = tax,
        year = as.integer(yr),
        month = sampled_months[[yr]],
        n_detections = as.integer(counts[sampled_months[[yr]]])
      )
    })
  })
}

# -----------------------------
# MAIN
# -----------------------------

main <- function() {

  log_msg("Reading:", SEASONAL_FILE)
  df_all <- read_tsv(SEASONAL_FILE, show_col_types = FALSE)
  df_all$is_seasonally_recurring <- as.logical(df_all$is_seasonally_recurring)

  df_all <- df_all %>% filter(n_months_2023 > 0, n_months_2024 > 0)
  df_all$seasonal_group <- ifelse(df_all$is_seasonally_recurring, "seasonally_recurring", "not_seasonally_recurring")

  locations <- sort(unique(df_all$location_id))

  enrichment_all <- list()
  month_counts_all <- list()

  for (loc in locations) {
    log_msg("Running:", loc)
    df <- df_all %>% filter(location_id == loc)

    enrichment_results <- taxon_enrichment(df, taxon_col = TAXON_COL, min_taxon_n = MIN_TAXON_N)
    enrichment_results$location_id <- loc
    enrichment_all[[loc]] <- enrichment_results

    sig <- enrichment_results %>% filter(p_adj < PADJ_THRESHOLD, direction == "enriched")
    if (nrow(sig) > 0) {
      counts <- enriched_taxon_month_counts(df %>% filter(is_seasonally_recurring), sig, TAXON_COL, SAMPLED_MONTHS)
      counts$location_id <- loc
      month_counts_all[[loc]] <- counts
    }

    log_msg(" ", loc, "-", nrow(enrichment_results), "taxa tested,", nrow(sig), "significantly enriched")
  }

  bind_long <- function(lst, empty_cols) {
    if (length(lst) == 0) return(as_tibble(setNames(rep(list(character(0)), length(empty_cols)), empty_cols)))
    bind_rows(lst) %>% relocate(taxon, location_id)
  }

  enrichment_long <- bind_long(enrichment_all, c("taxon", "location_id", "n_seasonally_recurring_vOTUs_taxon",
    "n_all_taxon_vOTUs", "n_seasonally_recurring_vOTUs_total", "n_all_vOTUs_per_location", "odds_ratio",
    "odds_ratio_corrected", "ci_lower_corrected", "ci_higher_corrected", "p_value", "p_adj", "direction"))
  month_counts_long <- bind_long(month_counts_all, c("taxon", "location_id", "year", "month", "n_detections"))

  write_tsv(enrichment_long, OUTPUT_ENRICHMENT)
  log_msg("Output written to:", OUTPUT_ENRICHMENT)

  write_tsv(month_counts_long, OUTPUT_MONTH_COUNTS)
  log_msg("Output written to:", OUTPUT_MONTH_COUNTS)

  log_msg("Processing complete!")
}

main()