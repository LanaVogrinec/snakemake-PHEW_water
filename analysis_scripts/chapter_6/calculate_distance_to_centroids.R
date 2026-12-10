#!/usr/bin/env Rscript

# Calculates the distance of each sample to the centroid of its location
# with betadisper (vegan) on the Bray-Curtis distance matrix. 

library(vegan)
library(dplyr)
library(readr)

# -----------------------------
# INPUT
# -----------------------------

NMDS_COORDS_FILE <- "NMDS_coordinates.tsv"
BC_MATRIX_FILE <- "BrayCurtis_distance_matrix.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

EXCLUDED_LOCATION <- "INF"
LOCATION_LEVELS <- c("US", "DS1", "DS2", "EFF")

MONTH_ABBR <- c(april = "Apr", may = "May", june = "Jun", july = "Jul",
                 august = "Aug", september = "Sep", october = "Oct")

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_TABLE <- "distances_to_centroids.tsv"

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
log_msg <- function(...) cat("[INFO]", ..., "\n")

# loads and reads the Bray Curtis distance matrix
load_dist_matrix <- function(file) {
  as.matrix(read.table(file, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE))
}

# -----------------------------
# MAIN
# -----------------------------

main <- function() {
  log_msg("Reading NMDS metadata:", NMDS_COORDS_FILE)
  meta <- read_tsv(NMDS_COORDS_FILE, show_col_types = FALSE)
  meta <- meta %>% filter(location_id != EXCLUDED_LOCATION)
  meta$timepoint <- paste0(unname(MONTH_ABBR[meta$month]), substr(as.character(meta$year), 3, 4))

  log_msg("Reading Bray-Curtis distance matrix:", BC_MATRIX_FILE)
  dist_mat <- load_dist_matrix(BC_MATRIX_FILE)

  meta <- meta %>% filter(sample_id %in% rownames(dist_mat))
  dist_full <- as.dist(dist_mat[meta$sample_id, meta$sample_id])

  log_msg("Sample counts:",
          paste(names(table(meta$location_id)), table(meta$location_id), sep = "=", collapse = ", "))

  log_msg("Running betadisper()...")
  meta$location_id <- factor(meta$location_id, levels = LOCATION_LEVELS)
  bd <- betadisper(dist_full, meta$location_id, type = "centroid")
  meta$distance_to_centroid <- bd$distances

  out <- meta %>%
    group_by(location_id) %>%
    mutate(
      rank_within_location = rank(-distance_to_centroid, ties.method = "min"),
      n_samples_in_location = n()
    ) %>%
    ungroup() %>%
    arrange(location_id, rank_within_location) %>%
    transmute(
      sample_id,
      location_id = as.character(location_id),
      timepoint,
      distance_to_centroid,
      n_samples_in_location,
      rank_within_location
    )

  write_tsv(out, OUTPUT_TABLE)
  log_msg("Output written to:", OUTPUT_TABLE, "--", nrow(out), "rows")

  log_msg("")
  log_msg("=== Most dispersed sample per location (rank 1) ===")
  print(out %>% filter(rank_within_location == 1) %>%
          select(location_id, timepoint, sample_id, distance_to_centroid), n = Inf)

  log_msg("Processing complete!")
}

main()