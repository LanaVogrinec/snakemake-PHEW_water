#!/usr/bin/env Rscript

# Calculates, from the NMDS ordination, the centroid of each location (mean NMDS1 and NMDS2 of its samples),
# the distances between all pairs of location centroids and the dispersion of each location, i.e. the distance of each sample to its location centroid

# -----------------------------
# INPUT
# -----------------------------

NMDS_FILE <- "NMDS_coordinates.tsv"

# -----------------------------
# OUTPUT
# -----------------------------

OUTPUT_CENTROID_DISTANCES <- "centroid_distances.tsv"
OUTPUT_DISPERSION <- "location_dispersion.tsv"

# -----------------------------
# PARAMETERS
# -----------------------------

LOCATION_ORDER <- c("US", "INF", "EFF", "DS1", "DS2")

# -----------------------------
# FUNCTIONS
# -----------------------------

# prints a progress message
log_msg <- function(msg) cat(sprintf("[INFO] %s\n", msg))

# calculates the centroid (mean NMDS1/NMDS2) of each location
compute_centroids <- function(nmds) {
  centroids <- aggregate(cbind(NMDS1, NMDS2) ~ location_id, data = nmds, FUN = mean)
  centroids <- centroids[match(LOCATION_ORDER, centroids$location_id), ]
  rownames(centroids) <- NULL
  centroids
}

# calculates Euclidean distance between every pair of centroids
compute_centroid_distances <- function(centroids) {
  coords <- as.matrix(centroids[, c("NMDS1", "NMDS2")])
  rownames(coords) <- centroids$location_id
  d <- as.matrix(dist(coords))

  pairs <- combn(centroids$location_id, 2)
  out <- data.frame(
    location_1 = pairs[1, ],
    location_2 = pairs[2, ],
    distance = d[cbind(pairs[1, ], pairs[2, ])]
  )
  out[order(-out$distance), ]
}

# calculates distance of each sample to its location centroid, summarised per location
compute_dispersion <- function(nmds, centroids) {
  idx <- match(nmds$location_id, centroids$location_id)
  nmds$dist_to_centroid <- sqrt((nmds$NMDS1 - centroids$NMDS1[idx])^2 +
                                (nmds$NMDS2 - centroids$NMDS2[idx])^2)

  out <- data.frame(location_id = centroids$location_id)
  by_loc <- split(nmds$dist_to_centroid, nmds$location_id)[out$location_id]
  out$mean_dispersion <- sapply(by_loc, mean)
  out$median_dispersion <- sapply(by_loc, median)
  out$sd_dispersion <- sapply(by_loc, sd)
  out
}

# -----------------------------
# MAIN
# -----------------------------

main <- function() {
  log_msg(sprintf("Reading NMDS coordinates: %s", NMDS_FILE))
  nmds <- read.table(NMDS_FILE, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  nmds$location_id <- trimws(nmds$location_id)
  log_msg("Sample counts by location_id:")
  print(table(nmds$location_id))

  centroids <- compute_centroids(nmds)

  centroid_distances <- compute_centroid_distances(centroids)
  write.table(centroid_distances, OUTPUT_CENTROID_DISTANCES, sep = "\t", quote = FALSE, row.names = FALSE)
  log_msg(sprintf("Centroid distances written to: %s", OUTPUT_CENTROID_DISTANCES))

  dispersion <- compute_dispersion(nmds, centroids)
  write.table(dispersion, OUTPUT_DISPERSION, sep = "\t", quote = FALSE, row.names = FALSE)
  log_msg(sprintf("Dispersion written to: %s", OUTPUT_DISPERSION))

  print(centroid_distances)
  print(dispersion)
  log_msg("Processing complete!")
}

main()