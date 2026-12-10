#!/usr/bin/env Rscript

# ==============================================================================
# Distance-to-centroid (multivariate dispersion), per location and sampling
# month -- the metric behind the distance-to-centroid heatmap that sits
# under the NMDS panel. Uses vegan::betadisper() on the full-dimensional
# Bray-Curtis distance matrix (not a 2D re-measurement off the NMDS plot
# itself, which would understate true dispersion since NMDS is a lossy
# projection). A larger distance means that sample's community composition
# sits further from its own location's average (centroid) that month --
# i.e. a bigger within-location deviation, which is what the Oct23/Jul24
# anomaly highlighting in this chapter is built on.
#
# Inputs:
#   NMDS_COORDS_FILE -- sample_id, NMDS1, NMDS2, location_id, sample_type,
#                       year, month (used here only for sample_id/location_id/
#                       year/month -- the authoritative sample metadata; see
#                       nmds_envfit_PC_parameters.R for how NMDS1/NMDS2
#                       themselves were fit)
#   BC_MATRIX_FILE    -- full sample x sample Bray-Curtis distance matrix
#                        (same one behind the NMDS ordination)
#
# Output:
#   betadisper_distance_to_centroid_FINAL.tsv
#     location, timepoint, sample_id, distance_to_centroid,
#     rank_within_location (1 = furthest from its location's centroid that
#     month), n_in_location
#
# Scope: all locations including influent are kept in the output table (this
# matches every other location in the distance matrix during the betadisper
# fit, so excluding influent here wouldn't change anyone else's centroid
# anyway); downstream figures just select US/DS1/DS2/EFF via LOCATION_ORDER.
# ==============================================================================

library(vegan)
library(dplyr)
library(readr)

NMDS_COORDS_FILE <- "/root/.claude/uploads/6b6c190b-a4fc-5be0-beef-b9db4fb3a420/bbacac4c-NMDS_coordinates.tsv"
BC_MATRIX_FILE <- "/root/.claude/uploads/6b6c190b-a4fc-5be0-beef-b9db4fb3a420/473dac0f-BrayCurtis_distance_matrix.tsv"

LOC_ORDER <- c("US", "DS1", "DS2", "effluent", "influent")
LOC_LABEL <- c(US = "US", DS1 = "DS1", DS2 = "DS2", effluent = "EFF", influent = "INF")
MONTH_ABBR <- c(april = "Apr", may = "May", june = "Jun", july = "Jul",
                 august = "Aug", september = "Sep", october = "Oct")

OUTPUT_TABLE <- "betadisper_distance_to_centroid_FINAL.tsv"

log_msg <- function(...) cat("[INFO]", ..., "\n")

load_dist_matrix <- function(file) {
  mat <- as.matrix(read.table(file, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE))
  as.dist(mat)
}

main <- function() {
  meta <- read_tsv(NMDS_COORDS_FILE, show_col_types = FALSE)
  meta$timepoint <- paste0(unname(MONTH_ABBR[meta$month]), substr(as.character(meta$year), 3, 4))

  dist_full <- load_dist_matrix(BC_MATRIX_FILE)
  all_ids <- labels(dist_full)

  # keep sample order identical between the metadata and the distance matrix
  meta <- meta %>% filter(sample_id %in% all_ids) %>% arrange(match(sample_id, all_ids))
  stopifnot(identical(meta$sample_id, all_ids))

  log_msg("Sample counts (all locations):",
          paste(names(table(meta$location_id)), table(meta$location_id), sep = "=", collapse = ", "))

  # betadisper's grouping factor covers every location in the distance
  # matrix (dispersion is computed relative to each group's own centroid in
  # the full PCoA space); influent is kept in the output table (not
  # filtered out here) since downstream figures just select the locations
  # they want from LOCATION_ORDER.
  meta$location_id <- factor(meta$location_id, levels = LOC_ORDER)
  bd <- betadisper(dist_full, meta$location_id, type = "centroid")
  meta$distance_to_centroid <- bd$distances

  out <- meta %>%
    group_by(location_id) %>%
    mutate(
      rank_within_location = rank(-distance_to_centroid, ties.method = "min"),
      n_in_location = n()
    ) %>%
    ungroup() %>%
    arrange(location_id, rank_within_location) %>%
    transmute(
      location = unname(LOC_LABEL[as.character(location_id)]),
      timepoint,
      sample_id,
      distance_to_centroid,
      rank_within_location,
      n_in_location
    )

  write_tsv(out, OUTPUT_TABLE)
  log_msg("Written:", OUTPUT_TABLE, "--", nrow(out), "rows")

  log_msg("")
  log_msg("=== Most dispersed sample per location (rank 1) ===")
  print(out %>% filter(rank_within_location == 1) %>%
          select(location, timepoint, sample_id, distance_to_centroid), n = Inf)
}

main()
