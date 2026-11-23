#!/usr/bin/env Rscript
# Generate the presampling Phase 4 design manifest only. This does not simulate data.
# The row order below is part of the protocol and determines per-cell seeds.

master_seed <- 20261124L
replicates <- 1900L
J_grid <- c(10L, 25L, 50L, 100L)
scale_grid <- c("common", "heterogeneous")

cells <- list()
add_cell <- function(arm, scenario, J, affected = NA_integer_, scale = "none",
                     matched_alt_id = "", placement = "none", role = "") {
  cells[[length(cells) + 1L]] <<- data.frame(
    arm = arm, scenario = scenario, J = as.integer(J),
    affected = as.integer(affected), scale = scale,
    matched_alt_id = matched_alt_id, placement = placement, role = role,
    attempted = replicates, stringsAsFactors = FALSE
  )
}

# Primary null cells: scenario order, then ascending J.
nulls <- c("homogeneous", "heterogeneous_loadings", "heterogeneous_scales",
           "mixed_signs", "near_boundary_psi001", "near_boundary_psi005",
           "exact_boundary_pd")
for (scenario in nulls) {
  for (J in J_grid) {
    add_cell("null", scenario, J, role = "primary_null",
             scale = if (scenario == "heterogeneous_scales") "heterogeneous" else "none")
  }
}
# Rank-one stress diagnostics; structurally unavailable and excluded from gates.
for (J in J_grid) add_cell("singular_null", "exact_rank_one", J,
                            role = "structural_unavailability")

# Alternative order: scenario, J, affected count (dense, half, sparse), scale.
for (scenario in c("W", "F50", "D20", "O20", "O30")) {
  for (J in J_grid) {
    for (affected in unique(c(J, floor(J / 2), 1L))) {
      for (scale in scale_grid) {
        add_cell("alternative", scenario, J, affected, scale,
                 placement = "affected_first", role = "alternative")
      }
    }
  }
}
for (scenario in c("H", "balanced_cancellation")) {
  for (J in J_grid) {
    for (scale in scale_grid) {
      add_cell("alternative", scenario, J, J, scale,
               placement = if (scenario == "balanced_cancellation")
                 "positive_odd_negative_even_balanced" else "all_affected",
               role = "alternative")
    }
  }
}

# Matched calibration and audit cells, adjacent to each alternative target.
alt <- do.call(rbind, cells[vapply(cells, function(x) x$arm == "alternative", logical(1))])
for (i in seq_len(nrow(alt))) {
  alt_id <- sprintf("ALT-%03d", i)
  for (arm in c("matched_calibration", "matched_audit")) {
    add_cell(arm, paste0("matched_", alt$scenario[i]), alt$J[i],
             alt$affected[i], alt$scale[i], matched_alt_id = alt_id,
             placement = alt$placement[i], role = "matched_null_diagnostic")
  }
}

manifest <- do.call(rbind, cells)
manifest$cell_index <- seq_len(nrow(manifest))
manifest$cell_id <- sprintf("CELL-%03d", manifest$cell_index)
manifest$matched_covariance_id <- ifelse(
  manifest$arm %in% c("matched_calibration", "matched_audit"),
  paste0("Q-", manifest$matched_alt_id), "")

# Scalar seeds are for reproducibility, not a claim of mathematically independent streams.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(master_seed)
manifest$seed <- sample.int(.Machine$integer.max, nrow(manifest), replace = FALSE)
manifest <- manifest[, c("cell_index", "cell_id", "arm", "scenario", "J",
                         "affected", "scale", "placement", "role", "attempted",
                         "matched_alt_id", "matched_covariance_id", "seed")]

stopifnot(nrow(manifest) == 440L,
          sum(manifest$arm == "null") == 28L,
          sum(manifest$arm == "singular_null") == 4L,
          sum(manifest$arm == "alternative") == 136L,
          sum(manifest$arm %in% c("matched_calibration", "matched_audit")) == 272L,
          all(manifest$attempted == replicates),
          !anyDuplicated(manifest$seed))

out <- file.path("data-raw", "phase4-cell-manifest.csv")
utils::write.csv(manifest, out, row.names = FALSE, na = "")
cat(sprintf("Wrote %d design rows (%d attempted cohorts), no data simulated.\n",
            nrow(manifest), sum(manifest$attempted)))
cat(sprintf("Master seed: %d; first/last cell seeds: %d / %d\n",
            master_seed, manifest$seed[1], manifest$seed[nrow(manifest)]))
