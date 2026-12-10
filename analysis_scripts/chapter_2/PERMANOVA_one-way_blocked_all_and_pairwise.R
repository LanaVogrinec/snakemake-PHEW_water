#!/usr/bin/env Rscript

# Runs PERMANOVA (vegan::adonis2) on Bray-Curtis dissimilarities to test:
#   1) whether timepoint explains community variation, blocked by location
#   2) whether location explains community variation, blocked by timepoint
#   3) pairwise location comparisons, blocked by timepoint
# for all locations except influent.
# Influent is excluded due to sparse sampling.

library(vegan)

# -----------------------------
# INPUT
# -----------------------------

BC_FILE <- "BrayCurtis_distance_matrix.tsv"
METADATA_FILE <- "sample_metadata.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_TABLE <- "permanova_timepoint_and_pairwise.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

N_PERM <- 999
EXCLUDED_LOCATION <- "INF"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
log_msg <- function(msg) cat(sprintf("[INFO] %s\n", msg))

# loads and reads the input files, creates the 'timepoint' variable
load_data <- function(bc_file, metadata_file) {
  bc_matrix <- read.table(bc_file, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)

  meta <- read.table(metadata_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  meta$sample_id <- trimws(as.character(meta$sample_id))
  meta$location_id <- as.factor(trimws(meta$location_id))
  meta$sample_type <- as.factor(trimws(meta$sample_type))
  meta$month <- as.factor(trimws(meta$month))
  meta$year <- as.factor(trimws(meta$year))
  meta$timepoint <- interaction(meta$month, meta$year, sep = "_")

  common <- intersect(rownames(bc_matrix), meta$sample_id)
  bc_matrix <- bc_matrix[common, common]
  meta <- meta[match(common, meta$sample_id), ]

  list(dist = bc_matrix, meta = meta)
}

# filters both input tables to remove influent samples
subset_data <- function(bc_matrix, meta, sample_ids) {
  ids <- intersect(sample_ids, rownames(bc_matrix))
  meta_sub <- meta[match(ids, meta$sample_id), ]
  meta_sub$location_id <- droplevels(meta_sub$location_id)
  meta_sub$timepoint <- droplevels(meta_sub$timepoint)
  list(dist = as.dist(bc_matrix[ids, ids]), meta = meta_sub)
}

# runs PERMANOVA and outputs the statistical parameters
run_blocked <- function(dist_mat, meta, term, strata) {
  form <- as.formula(paste("dist_mat ~", term))
  model <- adonis2(form, data = meta, permutations = N_PERM, strata = meta[[strata]])
  res <- as.data.frame(model)
  res$predicting_variable <- term
  res$stratifying_variable <- strata
  res[1, c("predicting_variable", "stratifying_variable", "Df", "R2", "F", "Pr(>F)")]
}

# runs the blocked PERMANOVA for every pair of locations and adjusts the p-values
run_pairwise <- function(dist_mat, meta) {
  dist_mat <- as.matrix(dist_mat)
  groups <- levels(droplevels(meta$location_id))
  pairs <- combn(groups, 2, simplify = FALSE)

  rows <- lapply(pairs, function(pair) {
    ids <- meta$sample_id[meta$location_id %in% pair]
    sub_meta <- meta[match(ids, meta$sample_id), ]
    sub_meta$location_id <- droplevels(sub_meta$location_id)
    sub_meta$timepoint <- droplevels(sub_meta$timepoint)
    sub_dist <- as.dist(dist_mat[ids, ids])

    res <- run_blocked(sub_dist, sub_meta, "location_id", "timepoint")
    res$PERMANOVA_type <- "pairwise"
    res$comparison <- paste(pair, collapse = " vs ")
    res
  })

  out <- do.call(rbind, rows)
  out$p_adj <- p.adjust(out[["Pr(>F)"]], method = "BH")
  out
}

# calls run_blocked for both combinations of terms x strata (omnibus PERMANOVA) and calls run_pairwise once for all pairs (pairwise PERMANOVA)
run_all_models <- function(dataset_name, dist_mat, meta) {
  time_res <- run_blocked(dist_mat, meta, "timepoint", "location_id")
  time_res$PERMANOVA_type <- "omnibus"
  time_res$comparison <- "all timepoints"
  time_res$p_adj <- NA

  loc_res <- run_blocked(dist_mat, meta, "location_id", "timepoint")
  loc_res$PERMANOVA_type <- "omnibus"
  loc_res$comparison <- "all locations"
  loc_res$p_adj <- NA

  pair_res <- run_pairwise(dist_mat, meta)

  combined <- rbind(time_res, loc_res, pair_res)
  combined$dataset <- dataset_name
  combined
}

# -----------------------------
# MAIN
# -----------------------------

main <- function() {
  log_msg(sprintf("Reading Bray-Curtis matrix: %s", BC_FILE))
  log_msg(sprintf("Reading sample metadata: %s", METADATA_FILE))
  data <- load_data(BC_FILE, METADATA_FILE)

  log_msg("Sample counts by location_id:")
  print(table(data$meta$location_id))

  all_minus_influent <- subset_data(
    data$dist, data$meta,
    data$meta$sample_id[data$meta$location_id != EXCLUDED_LOCATION]
  )

  log_msg("Running PERMANOVA models (all locations except influent)...")
  final <- run_all_models("all_without_INF", all_minus_influent$dist, all_minus_influent$meta)

  colnames(final)[colnames(final) == "Pr(>F)"] <- "p_value"
  final <- final[, c("dataset", "predicting_variable", "stratifying_variable", "PERMANOVA_type",
                     "comparison", "Df", "R2", "F", "p_value", "p_adj")]
  rownames(final) <- NULL

  write.table(final, OUTPUT_TABLE, sep = "\t", quote = FALSE, row.names = FALSE)
  log_msg(sprintf("Output written to: %s", OUTPUT_TABLE))
  print(final)
  log_msg("Processing complete!")
}

main()