#!/usr/bin/env Rscript

# Exports the DESeq2-normalized abundance change of the vOTUs from the origin (US, EFF)
# to DS2 as two separate tables, one for each origin (US-derived, EFF-derived).
# These tables are used for the downstream abundance change analysis.

library(DESeq2)
library(readxl)

# -----------------------------
# INPUT
# -----------------------------

FULL_PIVOT_FILE <- "full_pivot_raw_counts_with_Sep24.tsv"
CATEGORIZED_US_FILE <- "vOTU_US_categorized.tsv"
CATEGORIZED_EFF_FILE <- "vOTU_EFF_categorized_with_Sep24.tsv"
FLOW_FILE <- "Supplementary_Table_1.xlsx"
FLOW_SHEET <- "Suppl.Table_1a"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_CHANGE_US <- "abundance_change_US.tsv"
OUTPUT_CHANGE_EFF <- "abundance_change_EFF.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

PERSISTENT_LABEL <- "persisting"

MIN_TIMEPOINTS <- 4

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
log_msg <- function(...) cat("[INFO]", ..., "\n")

# builds a matrix with raw read counts, one row per vOTU and one column per sample
build_full_count_matrix <- function(full_pivot_file) {
  full_pivot <- read.delim(full_pivot_file, sep = "\t", stringsAsFactors = FALSE)
  
  locations <- c("EFF", "DS1", "DS2", "US")
  long_parts <- vector("list", length(locations))
  for (i in seq_along(locations)) {
    loc <- locations[i]
    long_parts[[i]] <- data.frame(
      rep_contig = full_pivot$rep_contig,
      sample_name = paste(full_pivot$timepoint, loc, sep = "__"),
      raw_count = full_pivot[[loc]]
    )
  }
  long <- do.call(rbind, long_parts)
  
  sample_names <- sort(unique(long$sample_name))
  rep_contigs <- unique(long$rep_contig)
  count_matrix <- matrix(
    0L, nrow = length(rep_contigs), ncol = length(sample_names),
    dimnames = list(rep_contigs, sample_names)
  )
  count_matrix[cbind(long$rep_contig, long$sample_name)] <- as.integer(long$raw_count)
  storage.mode(count_matrix) <- "integer"
  count_matrix <- count_matrix[, colSums(count_matrix) > 0, drop = FALSE]
  count_matrix
}

# reads the flow rates and averages them per month and location
load_flow_rates <- function(flow_file, flow_sheet) {
  flow <- as.data.frame(read_excel(flow_file, sheet = flow_sheet))
  flow$month <- tolower(trimws(flow$sampling_month))
  flow$year <- as.integer(flow$sampling_year)
  agg <- aggregate(
    flow[["flow_rate_Vir_[m3/s]"]],
    by = list(year = flow$year, month = flow$month, location_id = flow$location_id),
    FUN = mean
  )
  names(agg)[names(agg) == "x"] <- "flow_rate_m3s"
  agg
}

# keeps only the rows (vOTUs x timepoints) which are persisting in at least 4 months, per origin, then adds the flow rate and calculates normalized abundance
build_model_input <- function(categorized_file, origin_label, flow_location,
                              size_factors, flow_agg) {
  all_rows <- read.delim(categorized_file, sep = "\t", stringsAsFactors = FALSE)
  log_msg(origin_label, ": categorized table has", nrow(all_rows), "rows; zero_category counts:")
  print(table(all_rows$zero_category, useNA = "ifany"))
  persist <- all_rows[all_rows$zero_category == PERSISTENT_LABEL, ]
  log_msg(origin_label, ":", nrow(persist), "vOTU-timepoints with zero_category =", PERSISTENT_LABEL)
  
  parts <- strsplit(persist$timepoint, "_")
  persist$year <- as.integer(vapply(parts, `[`, character(1), 1))
  persist$month <- vapply(parts, `[`, character(1), 2)
  flow_sub <- flow_agg[flow_agg$location_id == flow_location, c("year", "month", "flow_rate_m3s")]
  log_msg(origin_label, ": flow table has", nrow(flow_sub), "rows for location", flow_location)
  persist <- merge(persist, flow_sub, by = c("year", "month"), all.x = TRUE, sort = FALSE)
  n_no_flow <- sum(is.na(persist$flow_rate_m3s))
  if (n_no_flow > 0) log_msg("WARNING:", origin_label, ":", n_no_flow, "vOTU-timepoints have no flow value and are dropped.")
  persist <- persist[!is.na(persist$flow_rate_m3s), ]
  log_msg(origin_label, ":", nrow(persist), "vOTU-timepoints with flow.")
  if (nrow(persist) == 0) stop(paste("No rows left for", origin_label, "- see the counts printed above."))
  
  n_tp <- tapply(persist$timepoint, persist$rep_contig, function(x) length(unique(x)))
  keep <- names(n_tp)[n_tp >= MIN_TIMEPOINTS]
  persist <- persist[persist$rep_contig %in% keep, ]
  log_msg(origin_label, ":", length(keep), "vOTUs with >=", MIN_TIMEPOINTS, "timepoints,",
          nrow(persist), "vOTU-timepoints.")
  
  n <- nrow(persist)
  long <- data.frame(
    rep_contig = rep(persist$rep_contig, each = 3),
    origin = origin_label,
    timepoint = rep(persist$timepoint, each = 3),
    location_id = rep(c(origin_label, "DS1", "DS2"), times = n),
    raw_count = as.vector(t(as.matrix(persist[, c("origin_abundance", "DS1", "DS2")]))),
    flow_rate_m3s = rep(persist$flow_rate_m3s, each = 3),
    stringsAsFactors = FALSE
  )
  
  sample_name <- paste(long$timepoint, long$location_id, sep = "__")
  missing_sf <- setdiff(unique(sample_name), names(size_factors))
  if (length(missing_sf) > 0) {
    stop(paste0("No size factor found for ", length(missing_sf), " sample(s), e.g. '", missing_sf[1], "'."))
  }
  long$size_factor <- as.numeric(size_factors[sample_name])
  long$normalized_abundance <- long$raw_count / long$size_factor
  
  long <- long[order(long$rep_contig, long$timepoint, match(long$location_id, c(origin_label, "DS1", "DS2"))), ]
  rownames(long) <- NULL
  long
}

# calculates the log2 fold change in normalized abundance between the origin and DS2 for each vOTU and timepoint
make_change <- function(long, origin_label) {
  key <- function(x) paste(x$rep_contig, x$timepoint)
  o <- long[long$location_id == origin_label, ]
  d2 <- long[long$location_id == "DS2", ]
  parts <- strsplit(o$timepoint, "_")
  year <- as.integer(vapply(parts, `[`, character(1), 1))
  df <- data.frame(
    rep_contig = o$rep_contig,
    timepoint = o$timepoint,
    year = year,
    flow_rate_m3s = o$flow_rate_m3s,
    norm_origin = o$normalized_abundance,
    norm_DS2 = d2$normalized_abundance[match(key(o), key(d2))],
    stringsAsFactors = FALSE
  )
  df$log2FC_DS2 <- log2(df$norm_DS2 / df$norm_origin)
  df
}

# -----------------------------
# MAIN
# -----------------------------

main <- function() {
  log_msg("Loading full raw count matrix and estimating size factors (type = 'poscounts')...")
  count_matrix <- build_full_count_matrix(FULL_PIVOT_FILE)
  size_factors <- estimateSizeFactorsForMatrix(count_matrix, type = "poscounts")
  
  log_msg("Loading flow rates...")
  flow_agg <- load_flow_rates(FLOW_FILE, FLOW_SHEET)
  
  out_us <- build_model_input(CATEGORIZED_US_FILE, "US", "US", size_factors, flow_agg)
  write.table(make_change(out_us, "US"), OUTPUT_CHANGE_US, sep = "\t", row.names = FALSE, quote = FALSE)
  
  out_eff <- build_model_input(CATEGORIZED_EFF_FILE, "EFF", "EFF", size_factors, flow_agg)
  write.table(make_change(out_eff, "EFF"), OUTPUT_CHANGE_EFF, sep = "\t", row.names = FALSE, quote = FALSE)
  
  log_msg("Written:", OUTPUT_CHANGE_US, ",", OUTPUT_CHANGE_EFF)
  log_msg("Done!")
}

main()