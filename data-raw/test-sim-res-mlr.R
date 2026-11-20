# Run from the package root: Rscript data-raw/test-sim-res-mlr.R
Sys.setenv(SIM_DEFINE_ONLY = "true")
sim <- new.env()
sys.source("data-raw/sim_res_mlr.R", envir = sim)

testthat::test_that("MLR provenance covers saturated and Swain-only contributors", {
  res <- data.frame(
    chisq.scaled = c(1, 0, 1, NA),
    chisq.scaled.swain = c(NA, 0, 1, 1),
    df.scaled = c(1, 0, 1, 1),
    chisq.scaling.factor = c(1, NA, -1, 1)
  )
  u <- sim$mlr_pool_cohort(res, "chisq.scaled")
  s <- sim$mlr_pool_cohort(res, "chisq.scaled.swain")
  testthat::expect_identical(u, c(1L, 2L))
  testthat::expect_identical(s, c(2L, 4L))
  good <- list(estimator = "MLR", estimator.effective = "ML",
               test = paste0("standard,", sim$robust_test), likelihood = "normal")
  pv <- rep(list(good), 4L)
  pv[3] <- list(NULL)
  testthat::expect_true(sim$mlr_provenance_ok(pv, 4L, union(u, s), "normal"))
  pv[[4]]$likelihood <- "wishart"
  testthat::expect_false(sim$mlr_provenance_ok(pv, 4L, union(u, s), "normal"))
})

testthat::test_that("a mismatched MLR arm contributes no stats and blocks bundling", {
  set.seed(12346L)
  condition <- data.frame(J = 10, n_j_base = 20, balance = "balanced")
  dat <- sim$Generate(condition)
  good <- sim$Analyze(condition, dat)
  testthat::expect_true(all(good$valid))

  check <- sim$mlr_provenance_ok
  sim$mlr_provenance_ok <- function(pv, n, cohort, likelihood) {
    if (likelihood == "normal") pv[[cohort[1]]]$test <- "standard,satorra.bentler"
    check(pv, n, cohort, likelihood)
  }
  bad <- tryCatch(sim$Analyze(condition, dat), finally = sim$mlr_provenance_ok <- check)
  normal <- startsWith(names(bad$valid), "normal_")
  testthat::expect_identical(unname(bad$valid), !normal)
  testthat::expect_true(all(is.na(bad$stats[grepl("_normal_", names(bad$stats))])))
  testthat::expect_setequal(bad$status$arm[bad$status$stage == "pool_provenance"],
                            names(bad$valid)[normal])

  # Another valid replication must not hide the provenance failure.
  results <- as.data.frame(rbind(good$stats, bad$stats))
  summary <- as.data.frame(t(sim$Summarize(condition, results)))
  testthat::expect_equal(summary$Valid_Reps_normal_config, 0.5)
  testthat::expect_equal(summary$Mean_T_normal_config, unname(good$stats["T_normal_config"]))
  testthat::expect_no_error(sim$validate_production(list(summary = summary, status = good$status)))
  testthat::expect_error(sim$validate_production(list(summary = summary, status = bad$status)),
                         "provenance validation failed")
})
