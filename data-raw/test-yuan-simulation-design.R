## Run from the package root: Rscript data-raw/test-yuan-simulation-design.R
library(testthat)

test_that("Gaussian random intercepts are constant within cluster and item", {
  design <- new.env()
  # Leave only the cluster-by-item intercepts in the generated observations.
  design$rnorm <- function(n, sd = 1) {
    if (sd == sqrt(.10)) seq_len(n) else rep(0, n)
  }
  sys.source("data-raw/yuan-gaussian-design.R", envir = design)

  for (k in 1:2) {
    condition <- data.frame(k = k, J = 2L, n_j_base = 50L, balance = "unbalanced")
    dat <- design$yuan_gaussian_generate(condition)
    clusters <- rep(1:2, c(10, 90))
    intercepts <- matrix(seq_len(8L * k), nrow = 2L)
    expect_equal(dat$cluster, clusters)
    expect_equal(unname(as.matrix(dat[-ncol(dat)])),
                 intercepts[clusters, , drop = FALSE])
  }
})

test_that("each ordinal sensitivity cell has an observed-score null counterpart", {
  design <- new.env()
  # Load the research definitions without starting the grid.
  withr::local_envvar(c(SIM_DEFINE_ONLY = "true"))
  sys.source("data-raw/sim_res_ordinal_yuan.R", envir = design)
  grid <- design$ordinal_design()
  sampling <- c("J", "n_j_base", "balance", "K", "shape")
  sensitivity <- grid[grid$dgp == "latent_response_null", sampling]
  calibration <- grid[grid$dgp == "observed_covariance_null", sampling]
  expect_equal(nrow(calibration), 48L)
  expect_equal(nrow(merge(calibration, sensitivity, by = sampling)), 48L)
  expect_true(all(grid$item_shift_var[grid$dgp == "observed_covariance_null"] == 0))
})
