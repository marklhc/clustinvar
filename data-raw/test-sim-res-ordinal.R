## Standalone regression checks for the research generator and archive tooling.
## Run from the package root: Rscript data-raw/test-sim-res-ordinal.R
source("data-raw/compact-sim-res-ordinal.R")
library(testthat)

fixture <- sanity_check_ordinal()
condition <- ordinal_design()
condition$n_j_base[1L] <- 100L
condition$K[1L] <- 5L
condition$shape[1L] <- "skewed"
manifest <- list(design = condition, methods = ordinal_methods, reps = 1L, batch = 1L,
                 seed = 20261111L, continuous = FALSE,
                 rng_kind = c("L'Ecuyer-CMRG", "Inversion", "Rejection"))
states <- ordinal_rng_plan(manifest)[[1L]]

test_that("live checkpoints have lightweight diagnostics and retained convergence", {
  expect_false(ordinal_contains_model(fixture))
  expect_true(all(fixture$results$n_converged == 10L))
  expect_equal(fixture$results$n_converged_contributing, fixture$results$n_clusters)
  expect_lt(as.numeric(object.size(fixture)), 2e6)
  local <- fixture$analysis$ordinal$local_fits[[1L]]
  expect_null(attr(local$results, "lavaan_fits"))
  expect_true(all(local$diagnostics$retained_converged))
  expect_true(all(unlist(strsplit(local$diagnostics$information, ",", fixed = TRUE)) %in% c("expected", "observed")))
  expect_invisible(ordinal_validate_checkpoint(list(fixture), manifest, 1L, 1L, states))
  expect_identical(compact_ordinal_replication(fixture), fixture)
})

test_that("unretained fits are unknown optimizer states, not nonconvergence", {
  local <- fixture$analysis$ordinal$local_fits[[1L]]$results
  attr(local, "lavaan_fits") <- setNames(rep(list(NULL), nrow(local)), local$cluster)
  local$note <- "Fit failed, did not converge, or produced an invalid robust scaling factor"
  diag <- ordinal_fit_diagnostics(local)
  expect_true(all(is.na(diag$retained_converged)))
  expect_false(any(diag$fit_retained))
  expect_true(all(diag$fit_status == "unretained_cause_unresolved"))
})

test_that("checkpoint validation rejects corrupt metadata, keys, cohorts and RNG", {
  expect_error(ordinal_validate_checkpoint(list(fixture, fixture), manifest, 1L, 1L, states), "replication count")
  bad <- fixture
  bad$rng[2L] <- bad$rng[2L] + 1L
  expect_error(ordinal_validate_checkpoint(list(bad), manifest, 1L, 1L, states), "RNG")
  bad <- fixture
  bad$results$method[1L] <- bad$results$method[2L]
  expect_error(ordinal_validate_checkpoint(list(bad), manifest, 1L, 1L, states), "response-method")
  bad <- fixture
  bad$results$estimator[1L] <- "MLM"
  expect_error(ordinal_validate_checkpoint(list(bad), manifest, 1L, 1L, states), "metadata")
  bad <- fixture
  bad$results$T[1L] <- bad$results$T[1L] + 1
  expect_error(ordinal_validate_checkpoint(list(bad), manifest, 1L, 1L, states), "probability")
  bad <- fixture
  bad$checkpoint_schema <- NULL
  expect_error(ordinal_validate_checkpoint(list(bad), c(manifest, list(checkpoint_schema = 2L)),
                                           1L, 1L, states), "schema")
  bad <- fixture
  bad$results$cluster_ids[1L] <- "1,1"
  expect_error(ordinal_validate_checkpoint(list(bad), manifest, 1L, 1L, states), "cohort")
  bad <- fixture
  attr(bad$analysis$ordinal$local_fits[[1L]]$results, "hidden") <- new.env()
  expect_error(ordinal_validate_checkpoint(list(bad), manifest, 1L, 1L, states), "heavyweight")
})

test_that("schema-2 usable rows require a verified flag and a blank error", {
  validate <- function(entry) ordinal_validate_checkpoint(list(entry), manifest, 1L, 1L, states)
  i <- which(fixture$results$status != "unavailable")[1L]
  for (provenance in list(FALSE, NA, "TRUE", 1L)) {
    bad <- fixture
    bad$results$provenance_ok[i] <- provenance
    expect_error(validate(bad), "verified provenance")
  }
  for (error in c("fit failed", " ", NA_character_)) {
    bad <- fixture
    bad$results$error[i] <- error
    expect_error(validate(bad), "blank error")
  }
  bad <- fixture
  bad$results$provenance_ok <- NULL
  expect_error(validate(bad), "verified provenance")
  bad <- fixture
  bad$results$error <- NULL
  expect_error(validate(bad), "blank error")

  unavailable <- fixture
  unavailable$results$status[i] <- "unavailable"
  unavailable$results$full_cluster[i] <- FALSE
  unavailable$results$provenance_ok[i] <- FALSE
  unavailable$results$error[i] <- "fit failed"
  expect_invisible(validate(unavailable))
})

test_that("paired scopes, discordance and MCSE use actual matched denominators", {
  a <- fixture$results[rep(1L, 4L), ]
  a$replication <- 1:4
  a$reject <- c(1, 1, 0, 0)
  b <- a
  b$reject <- c(0, 1, 1, 0)
  pair <- ordinal_pair_statistics(a, b)
  expect_equal(pair$rejection_difference_a_minus_b, c(0, 0))
  expect_equal(pair$difference_mcse, rep(sqrt(1 / 6), 2L))
  expect_equal(pair$a_only_reject, c(1, 1))
  expect_equal(pair$b_only_reject, c(1, 1))
  a$full_cluster[1L] <- b$full_cluster[1L] <- FALSE
  a$cluster_ids[1L] <- b$cluster_ids[1L] <- "1,2"
  b$cluster_ids[2L] <- "2,3"
  pair <- ordinal_pair_statistics(a, b)
  expect_equal(pair$paired_usable, c(3L, 2L))
  expect_equal(pair$cohort_mismatches, c(1L, 1L))
  expect_equal(pair$rejection_difference_a_minus_b, c(0, -.5))
  a$reject <- b$reject <- rep(1, 4L)
  pair <- ordinal_pair_statistics(a, b)
  expect_true(all(pair$boundary_mcse))
  expect_true(all(pair$rejection_a_lower < 1))
})

test_that("response bridges pair on replication and save both cohort scopes", {
  a <- fixture$results
  b <- a
  b$response <- "continuous"
  bridge <- ordinal_response_summary(rbind(a, b))
  expect_equal(nrow(bridge), 2L * nrow(ordinal_methods))
  expect_true(all(bridge$paired_usable == 1L))
  expect_true(all(bridge$rejection_difference_a_minus_b == 0))
  expect_null(ordinal_response_summary(a))
})

test_that("compaction retains the original response-comparison table", {
  output <- tempfile("ordinal-compact-")
  dir.create(output)
  on.exit(unlink(output, recursive = TRUE))
  ordinal_save(manifest, file.path(output, "manifest.rds"))
  checkpoint <- ordinal_checkpoint_plan(manifest, output)$path[1L]
  ordinal_save(list(fixture), checkpoint)

  originals <- list(
    summary = data.frame(version = "pre-compaction-summary"),
    `paired-comparisons` = data.frame(version = "pre-compaction-pairs"),
    `response-comparisons` = data.frame(version = "pre-compaction-response-contrasts")
  )
  for (name in names(originals)) {
    ordinal_save(originals[[name]], file.path(output, paste0(name, ".rds")))
  }

  compact_ordinal_archive(output)
  backups <- lapply(names(originals), function(name) {
    readRDS(file.path(output, paste0(name, "-before-lightweight.rds")))
  })
  names(backups) <- names(originals)
  expect_identical(backups, originals)
  expect_identical(readRDS(file.path(output, "compaction.rds"))$source_response_comparisons,
                   "response-comparisons-before-lightweight.rds")

  # Recompaction regenerates the live summaries but must not replace the
  # original pre-migration response-comparison backup.
  compact_ordinal_archive(output)
  backups_after_resume <- lapply(names(originals), function(name) {
    readRDS(file.path(output, paste0(name, "-before-lightweight.rds")))
  })
  names(backups_after_resume) <- names(originals)
  expect_identical(backups_after_resume, originals)
})

test_that("legacy summaries and compaction do not invent verification", {
  output <- tempfile("ordinal-legacy-")
  dir.create(output)
  on.exit(unlink(output, recursive = TRUE))
  legacy <- fixture
  legacy$checkpoint_schema <- NULL
  legacy$results$provenance_ok <- legacy$results$error <- NULL
  ordinal_save(manifest, file.path(output, "manifest.rds"))
  path <- ordinal_checkpoint_plan(manifest, output)$path[1L]
  ordinal_save(list(legacy), path)

  expected <- ordinal_summarize(fixture$results, manifest$design)
  res <- ordinal_summarize_archive(output, 1L)
  observed <- ordinal_plain_frame(res$summary)
  rownames(observed) <- rownames(expected) <- NULL
  expect_identical(observed, expected)
  compact_ordinal_archive(output)
  saved <- readRDS(path)[[1L]]
  expect_null(saved$checkpoint_schema)
  expect_false(any(c("provenance_ok", "error") %in% names(saved$results)))
  expect_false(ordinal_contains_model(saved))
})

test_that("selected completion differs from global completion without changing generation provenance", {
  output <- tempfile("ordinal-test-")
  dir.create(output)
  on.exit(unlink(output, recursive = TRUE))
  ordinal_save(manifest, file.path(output, "manifest.rds"))
  path <- ordinal_checkpoint_plan(manifest, output)$path[1L]
  ordinal_save(list(fixture), path)
  old_rng <- .Random.seed
  result <- ordinal_summarize_archive(output, 1L)
  expect_identical(.Random.seed, old_rng)
  expect_true(result$selected_complete)
  expect_false(result$grid_complete)
  expect_identical(result$completion$completed_cells, 1L)
  expect_identical(attr(result$summary, "simulation_provenance"), manifest)
  expect_true(file.exists(file.path(output, "response-comparisons.rds")))
  bad <- fixture
  bad$replication <- 2L
  ordinal_save(list(bad), path)
  expect_error(ordinal_summarize_archive(output, 1L), "key mismatch")
})

test_that("runner validates checkpoints before reuse and preserves serial RNG state", {
  output <- tempfile("ordinal-runner-")
  withr::local_envvar(c(
    SIM_DEFINE_ONLY = "true", SIM_PRODUCTION = "false", SIM_REPS = "1", SIM_CORES = "1", SIM_BATCH = "1",
    SIM_CELLS = "1", SIM_CONTROLS = "false", SIM_CONTINUOUS = "true", SIM_OUTPUT = output
  ))
  on.exit(unlink(output, recursive = TRUE))
  old_rng <- .Random.seed
  first <- run_ordinal_simulation()
  expect_identical(old_rng, .Random.seed)
  expect_true(first$selected_complete)
  expect_false(first$grid_complete)
  expect_true(all(first$response_comparisons$attempted == 1L))
  original <- ordinal_replication
  assign("ordinal_replication", function(...) stop("unexpected refit"), .GlobalEnv)
  on.exit(assign("ordinal_replication", original, .GlobalEnv), add = TRUE)
  second <- run_ordinal_simulation()
  expect_equal(ordinal_plain_frame(first$summary), ordinal_plain_frame(second$summary))
  path <- ordinal_checkpoint_plan(readRDS(file.path(output, "manifest.rds")), output)$path[1L]
  checkpoint <- readRDS(path)
  bad <- checkpoint
  bad[[1L]]$results$method[1L] <- "invalid"
  ordinal_save(bad, path)
  expect_error(run_ordinal_simulation(), "response-method")
  expect_error(ordinal_summarize_archive(output, 1L), "response-method")

  i <- which(checkpoint[[1L]]$results$status != "unavailable")[1L]
  expect_false(is.na(i))
  bad <- checkpoint
  bad[[1L]]$results$provenance_ok[i] <- FALSE
  ordinal_save(bad, path)
  expect_error(run_ordinal_simulation(), "verified provenance")
  expect_error(ordinal_summarize_archive(output, 1L), "verified provenance")

  bad <- checkpoint
  bad[[1L]]$results$error[i] <- "fit failed"
  ordinal_save(bad, path)
  expect_error(run_ordinal_simulation(), "blank error")
  expect_error(ordinal_summarize_archive(output, 1L), "blank error")
})

test_that("production rejects noncanonical settings before creating output", {
  output <- tempfile("ordinal-noncanonical-")
  withr::local_envvar(c(
    SIM_DEFINE_ONLY = "true", SIM_PRODUCTION = "true", SIM_REPS = "2500",
    SIM_SEED = "12345", SIM_CONTROLS = "true", SIM_CONTINUOUS = "false",
    SIM_OUTPUT = output
  ))
  original <- unname(tools::md5sum("data/sim_res_ordinal.rda"))
  for (setting in c("SIM_CONTROLS", "SIM_CONTINUOUS", "SIM_SEED")) {
    value <- switch(setting, SIM_CONTROLS = "false", SIM_CONTINUOUS = "true", SIM_SEED = "7")
    do.call(Sys.setenv, stats::setNames(list(value), setting))
    expect_error(run_ordinal_simulation(), "SIM_CONTROLS=true.*SIM_CONTINUOUS=false.*SIM_SEED=12345")
    expect_false(dir.exists(output))
    do.call(Sys.setenv, stats::setNames(list(switch(setting, SIM_CONTROLS = "true",
      SIM_CONTINUOUS = "false", SIM_SEED = "12345")), setting))
  }
  expect_identical(unname(tools::md5sum("data/sim_res_ordinal.rda")), original)
})

message("Ordinal archive and contrast regression checks passed.")
