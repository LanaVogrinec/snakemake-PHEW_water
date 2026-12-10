#!/usr/bin/env Rscript

# Fits per-vOTU negative binomial generalized linear model to model abundance
# based on distance from the source, flow and the interaction between them.
# This is done separately for vOTUs from each origin. Each vOTU
# uses only its own persisting (no-zero) months, filtered from the
# categorized vector tables. DESeq2 size factors are estimated once from
# the full raw-count matrix and used for normalization of abundance.


suppressMessages({
  library(DESeq2)
  library(MASS)
  library(readxl)
})

# -----------------------------
# INPUT
# -----------------------------

FULL_PIVOT_FILE <- "full_pivot_raw_counts.tsv"
CATEGORIZED_US_FILE <- "vOTU_US_categorized.tsv"
CATEGORIZED_EFF_FILE <- "vOTU_EFF_categorized.tsv"
FLOW_FILE <- "Supplementary_Table_1.xlsx"
FLOW_SHEET <- "Suppl.Table_1a"
DISTANCE_SHEET <- "Suppl.Table_1d"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_INTERACTION_US <- "deseq2_distance_flow_interaction_model_centered_US.tsv"
OUTPUT_INTERACTION_EFF <- "deseq2_distance_flow_interaction_model_centered_EFF.tsv"
OUTPUT_INTERACTION_SKIPPED <- "deseq2_distance_flow_interaction_model_centered_skipped_vOTUs.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

MIN_TIMEPOINTS_INTERACTION <- 4

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
log_msg <- function(...) cat("[INFO]", ..., "\n")

# builds a matrix with raw read counts with one row per vOTU and one column per sample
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
  count_matrix
}

# loads the table with distances between locations
load_distance_lookup <- function(distance_file, distance_sheet) {
  dist_df <- as.data.frame(read_excel(distance_file, sheet = distance_sheet))
  lookup <- new.env()
  for (i in seq_len(nrow(dist_df))) {
    parts <- strsplit(trimws(as.character(dist_df$location_pairs[i])), "-")[[1]]
    a <- trimws(parts[1]); b <- trimws(parts[2])
    d <- as.numeric(dist_df[["distance_[km]"]][i])
    assign(paste(a, b, sep = "__"), d, envir = lookup)
    assign(paste(b, a, sep = "__"), d, envir = lookup)
  }
  for (loc in c("US", "DS1", "DS2", "EFF")) {
    assign(paste(loc, loc, sep = "__"), 0, envir = lookup)
  }
  lookup
}

# returns the distance between two locations
get_distance <- function(lookup, a, b) {
  key <- paste(a, b, sep = "__")
  if (!exists(key, envir = lookup)) {
    stop(sprintf("No distance found for pair '%s-%s' in %s.", a, b, FLOW_FILE))
  }
  get(key, envir = lookup)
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

# adds the origin's flow rate to each row (vOTU x timepoint)
attach_flow <- function(persist_df, flow_agg, origin_location_id) {
  parts <- strsplit(persist_df$timepoint, "_")
  persist_df$year <- as.integer(vapply(parts, `[`, character(1), 1))
  persist_df$month <- vapply(parts, `[`, character(1), 2)
  
  flow_sub <- flow_agg[flow_agg$location_id == origin_location_id, c("year", "month", "flow_rate_m3s")]
  merged <- merge(persist_df, flow_sub, by = c("year", "month"), all.x = TRUE)
  merged$year <- NULL
  merged$month <- NULL
  
  n_missing <- sum(is.na(merged$flow_rate_m3s))
  if (n_missing > 0) {
    log_msg("WARNING:", n_missing, "of", nrow(merged), "rows for", origin_location_id,
            "got no matching flow rate (check FLOW_FILE covers all timepoints used here).")
  }
  merged
}

# fits the negative binomial model to each vOTU and adjusts the p-values. Model: count ~ offset(log(size_factor)) + distance_km * flow_rate_m3s
fit_interaction_model_for_origin <- function(persist_df, origin_label, size_factors, dist_km_vec, min_timepoints, flow_center) {
  persist_df <- persist_df[!is.na(persist_df$flow_rate_m3s), ]
  
  n_tp_rows <- nrow(persist_df)
  long <- data.frame(
    rep_contig = rep(persist_df$rep_contig, each = 3),
    timepoint = rep(persist_df$timepoint, each = 3),
    location_id = rep(c(origin_label, "DS1", "DS2"), times = n_tp_rows),
    count = as.vector(t(as.matrix(persist_df[, c("origin_abundance", "DS1", "DS2")]))),
    distance_km = rep(c(dist_km_vec["origin"], dist_km_vec["DS1"], dist_km_vec["DS2"]), times = n_tp_rows),
    flow_rate_m3s = rep(persist_df$flow_rate_m3s, each = 3)
  )
  long$sample_name <- paste(long$timepoint, long$location_id, sep = "__")
  
  missing_sf <- setdiff(unique(long$sample_name), names(size_factors))
  if (length(missing_sf) > 0) {
    stop(paste0("No size factor found for ", length(missing_sf), " sample(s), e.g. '", missing_sf[1],
                "'. Check that full_pivot_raw_counts.tsv covers every timepoint used here."))
  }
  long$size_factor <- as.numeric(size_factors[long$sample_name])
  
  results_list <- list()
  skipped_list <- list()
  
  rep_contigs <- unique(long$rep_contig)
  n_rep_contigs <- length(rep_contigs)
  log_msg(origin_label, ": fitting", n_rep_contigs, "candidate vOTUs one at a time...")
  start_time <- Sys.time()
  
  for (i in seq_along(rep_contigs)) {
    rc <- rep_contigs[i]
    if (i %% 500 == 0 || i == n_rep_contigs) {
      elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
      log_msg(origin_label, ":", i, "/", n_rep_contigs, "vOTUs processed (",
              round(elapsed, 1), "sec elapsed,", round(elapsed / i, 3), "sec/vOTU )")
    }
    
    sub <- long[long$rep_contig == rc, ]
    n_clean_tp <- length(unique(sub$timepoint))
    
    if (n_clean_tp < min_timepoints) {
      skipped_list[[length(skipped_list) + 1]] <- data.frame(
        rep_contig = rc, n_clean_timepoints = n_clean_tp,
        reason = paste0("fewer than ", min_timepoints, " clean timepoints")
      )
      next
    }
    if (length(unique(sub$flow_rate_m3s)) < 2) {
      skipped_list[[length(skipped_list) + 1]] <- data.frame(
        rep_contig = rc, n_clean_timepoints = n_clean_tp,
        reason = "no flow variation across this vOTU's clean months"
      )
      next
    }
    
    fit_warning_msg <- NULL
    fit <- tryCatch(
      withCallingHandlers(
        MASS::glm.nb(count ~ offset(log(size_factor)) + distance_km * flow_rate_m3s, data = sub),
        warning = function(w) {
          fit_warning_msg <<- paste(fit_warning_msg, conditionMessage(w), sep = "; ")
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit)) {
      skipped_list[[length(skipped_list) + 1]] <- data.frame(
        rep_contig = rc, n_clean_timepoints = n_clean_tp, reason = "model failed to fit/converge"
      )
      next
    }
    
    co <- summary(fit)$coefficients
    required_terms <- c("distance_km", "flow_rate_m3s", "distance_km:flow_rate_m3s")
    if (!all(required_terms %in% rownames(co))) {
      skipped_list[[length(skipped_list) + 1]] <- data.frame(
        rep_contig = rc, n_clean_timepoints = n_clean_tp,
        reason = "distance_km, flow_rate_m3s, or the interaction term not estimable"
      )
      next
    }
    
    results_list[[length(results_list) + 1]] <- data.frame(
      rep_contig = rc, origin = origin_label, n_clean_timepoints = n_clean_tp, n_samples = nrow(sub),
      intercept = co["(Intercept)", "Estimate"],
      distance_km_coef = co["distance_km", "Estimate"],
      distance_km_se = co["distance_km", "Std. Error"],
      distance_km_pvalue = co["distance_km", "Pr(>|z|)"],
      flow_m3s_coef = co["flow_rate_m3s", "Estimate"],
      flow_m3s_se = co["flow_rate_m3s", "Std. Error"],
      flow_m3s_pvalue = co["flow_rate_m3s", "Pr(>|z|)"],
      interaction_coef = co["distance_km:flow_rate_m3s", "Estimate"],
      interaction_se = co["distance_km:flow_rate_m3s", "Std. Error"],
      interaction_pvalue = co["distance_km:flow_rate_m3s", "Pr(>|z|)"],
      flow_center = flow_center,
      dispersion_theta = fit$theta,
      fit_note = if (is.null(fit_warning_msg)) "" else base::sub("^; ", "", fit_warning_msg)
    )
  }
  
  results_df <- if (length(results_list) > 0) do.call(rbind, results_list) else data.frame()
  if (nrow(results_df) > 0) {
    results_df$distance_km_padj <- p.adjust(results_df$distance_km_pvalue, method = "BH")
    results_df$flow_m3s_padj <- p.adjust(results_df$flow_m3s_pvalue, method = "BH")
    results_df$interaction_padj <- p.adjust(results_df$interaction_pvalue, method = "BH")
  }
  skipped_df <- if (length(skipped_list) > 0) do.call(rbind, skipped_list) else data.frame()
  list(results = results_df, skipped = skipped_df)
}

# writes the outputs from the model and the vOTUs that were skipped to output files
write_model_outputs <- function(out_us, out_eff, output_us, output_eff, output_skipped) {
  write.table(out_us$results, output_us, sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(out_eff$results, output_eff, sep = "\t", row.names = FALSE, quote = FALSE)
  log_msg("Written:", output_us, ",", output_eff)
  
  skipped_us <- out_us$skipped
  if (nrow(skipped_us) > 0) skipped_us$origin <- "US"
  skipped_eff <- out_eff$skipped
  if (nrow(skipped_eff) > 0) skipped_eff$origin <- "EFF"
  write.table(rbind(skipped_us, skipped_eff), output_skipped, sep = "\t", row.names = FALSE, quote = FALSE)
  log_msg("Written:", output_skipped)
}

# -----------------------------
# MAIN
# -----------------------------

main <- function() {
  log_msg("Loading full raw count matrix and estimating size factors (DESeq2, type='poscounts')...")
  full_count_matrix <- build_full_count_matrix(FULL_PIVOT_FILE)
  log_msg("Matrix is", nrow(full_count_matrix), "vOTUs x", ncol(full_count_matrix), "samples.")
  size_factors <- estimateSizeFactorsForMatrix(full_count_matrix, type = "poscounts")
  
  log_msg("Loading distances...")
  dist_lookup <- load_distance_lookup(FLOW_FILE, DISTANCE_SHEET)
  dist_km <- list(
    US = c(origin = 0,
           DS1 = get_distance(dist_lookup, "US", "DS1"),
           DS2 = get_distance(dist_lookup, "US", "DS2")),
    EFF = c(origin = 0,
            DS1 = get_distance(dist_lookup, "EFF", "DS1"),
            DS2 = get_distance(dist_lookup, "EFF", "DS2"))
  )
  
  log_msg("Loading categorized tables and keeping persistent vOTU-timepoints...")
  us_all <- read.delim(CATEGORIZED_US_FILE, sep = "\t", stringsAsFactors = FALSE)
  eff_all <- read.delim(CATEGORIZED_EFF_FILE, sep = "\t", stringsAsFactors = FALSE)
  persist_us <- us_all[us_all$zero_category == "persisting", ]
  persist_eff <- eff_all[eff_all$zero_category == "persisting", ]
  
  log_msg("Loading flow rates and attaching to each persistent vOTU-timepoint's own month...")
  flow_agg <- load_flow_rates(FLOW_FILE, FLOW_SHEET)
  persist_us_flow <- attach_flow(persist_us, flow_agg, "US")
  persist_eff_flow <- attach_flow(persist_eff, flow_agg, "EFF")
  
  flow_center <- mean(unique(persist_us_flow[, c("timepoint", "flow_rate_m3s")])$flow_rate_m3s, na.rm = TRUE)
  persist_us_flow$flow_rate_m3s <- persist_us_flow$flow_rate_m3s - flow_center
  persist_eff_flow$flow_rate_m3s <- persist_eff_flow$flow_rate_m3s - flow_center
  
  log_msg("Fitting US-origin distance*flow interaction model (", nrow(persist_us_flow), "persistent vOTU-timepoints )...")
  out_us_int <- fit_interaction_model_for_origin(persist_us_flow, "US", size_factors, dist_km$US, MIN_TIMEPOINTS_INTERACTION, flow_center)
  log_msg("US: fit", nrow(out_us_int$results), "vOTUs, skipped", nrow(out_us_int$skipped))
  
  log_msg("Fitting EFF-origin distance*flow interaction model (", nrow(persist_eff_flow), "persistent vOTU-timepoints )...")
  out_eff_int <- fit_interaction_model_for_origin(persist_eff_flow, "EFF", size_factors, dist_km$EFF, MIN_TIMEPOINTS_INTERACTION, flow_center)
  log_msg("EFF: fit", nrow(out_eff_int$results), "vOTUs, skipped", nrow(out_eff_int$skipped))
  
  write_model_outputs(out_us_int, out_eff_int, OUTPUT_INTERACTION_US, OUTPUT_INTERACTION_EFF, OUTPUT_INTERACTION_SKIPPED)
  
  log_msg("Processing complete!")
}

main()