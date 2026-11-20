## Standalone statistical/reproducibility checks, including public lavaan fits.
Sys.setenv(INFO_DEFINE_ONLY = "true")
source("data-raw/sim_res_ordinal_information.R")
library(testthat)

set.seed(20261118)
dat <- info_generate(info_design()[1L, ])$ordinal[1:50, ]
base <- do.call(lavaan::cfa, info_fit_args(dat))

test_that("cached-fit inference matches independently requested lavaan options", {
  for (i in seq_len(nrow(info_settings))) {
    setting <- info_settings[i, ]
    a <- info_retest(base, setting)
    args <- info_fit_args(dat, setting)
    args$test <- info_tests
    b <- lavaan::lavInspect(do.call(lavaan::cfa, args), "test")
    for (test in info_tests) {
      for (field in c("stat", "df", "scaling.factor", "shift.parameter")) {
        expect_equal(as.numeric(a[[test]][[field]]),
                     as.numeric(b[[test]][[field]]), tolerance = 1e-7)
      }
    }
  }
  expect_identical(names(lavaan::lavInspect(base, "test")), "standard")
  # The MLR shortcut includes SE computation; verify it does not change the test.
  args <- info_fit_args(dat, info_settings[3L, ])
  args$estimator <- "MLR"
  args$se <- "robust.huber.white"
  args$test <- "yuan.bentler.mplus"
  fit <- do.call(lavaan::cfa, args)
  expect_equal(as.numeric(lavaan::lavInspect(fit, "test")$yuan.bentler.mplus$stat),
               as.numeric(info_retest(base, info_settings[3L, ])$yuan.bentler.mplus$stat))
  for (estimator in c("MLM", "MLMV", "MLMVS")) {
    test <- switch(estimator, MLM = "satorra.bentler", MLMV = "scaled.shifted",
                    MLMVS = "mean.var.adjusted")
    args <- info_fit_args(dat)
    args$estimator <- estimator
    args$se <- "robust.sem"
    args$test <- test
    fit <- do.call(lavaan::cfa, args)
    expect_equal(as.numeric(lavaan::lavInspect(fit, "test")[[test]]$stat),
                 as.numeric(info_retest(base, info_settings[1L, ])[[test]]$stat))
  }
})

test_that("manual package aggregation and Swain agree with actual pooler", {
  local <- info_local(dat, 1L)
  fixture <- local[rep(seq_len(nrow(local)), 50L), ]
  fixture$cluster <- rep(1:50, each = nrow(local))
  fixture$response <- "ordinal"
  fixture$T <- fixture$T * rep(seq(.8, 1.2, length.out = 50L), each = nrow(local))
  pools <- info_pools(fixture)
  swain <- getFromNamespace(".swain_correction_factor", "clustinvar")
  for (test in info_tests) {
    x <- fixture[fixture$setting == "expected_structured" & fixture$test == test, ]
    for (use_swain in if (test %in% info_tests[1:4]) c(FALSE, TRUE) else FALSE) {
      stat <- x$T * if (use_swain) swain(x$raw_df, x$n_j, 4L) else 1
      frame <- data.frame(chisq.scaled = stat, df.scaled = x$df,
                          chisq.scaling.factor = x$scaling, n_j = x$n_j)
      if (test == "standard") frame <- data.frame(chisq = stat, df = x$df, n_j = x$n_j)
      p <- suppressWarnings(clustinvar::pool_cluster_chisq(frame, use_swain = FALSE))
      q <- subset(pools, setting == "expected_structured" & J == 50 &
                    cohort_policy == "available" & pooling == "package")
      q <- q[q$test == test & q$use_swain == use_swain, ]
      expect_equal(nrow(q), 1L)
      expect_equal(q$T, p[[if (test == "standard") "chisq" else "chisq.scaled"]])
      expect_equal(q$df, p$df)
      expect_equal(q$p, p$p.value)
    }
  }
  expect_false(any(pools$use_swain[pools$test %in% c("scaled.shifted", "mean.var.adjusted")]))
  for (nm in c("setting", "test")) expect_true(nzchar(pools[[nm]][1L]))
  fixture$valid[fixture$cluster == 1L] <- FALSE
  partial <- info_pools(fixture)
  expect_true(all(partial$n_clusters[partial$J == 50L] == 49L))
  expect_false(any(partial$full_cluster))
})

test_that("RNG plans are independent of requests and restore caller RNG", {
  before <- .Random.seed
  a <- info_rng(812L, 3L)
  expect_identical(.Random.seed, before)
  b <- info_rng(812L, 5L)
  expect_identical(a[[2L]][[3L]], b[[2L]][[3L]])
  expect_false(identical(a[[1L]][[1L]], a[[2L]][[1L]]))
  rm(".Random.seed", envir = .GlobalEnv)
  info_rng(812L, 1L)
  expect_false(exists(".Random.seed", .GlobalEnv, inherits = FALSE))
  assign(".Random.seed", before, .GlobalEnv)
})

test_that("Wilson uncertainty persists at boundaries and failed runs are excluded", {
  expect_gt(info_rate(rep(0, 100))["upper"], 0)
  expect_lt(info_rate(rep(1, 100))["lower"], 1)
  expect_equal(unname(info_rate(c(0, 1, NA))["n"]), 2)
  expect_true(is.na(info_rate(numeric())["rate"]))
})

test_that("checkpoints reject corrupt statistics, keys and RNG states", {
  one <- info_local(dat, 1L)
  local <- one[rep(seq_len(nrow(one)), 50L), ]
  local$cluster <- rep(1:50, each = nrow(one))
  local <- rbind(transform(local, response = "continuous"),
                  transform(local, response = "ordinal"))
  condition <- info_design()[1L, ]
  rng <- info_rng(812L, 1L)[[1L]][[1L]]
  x <- list(cell_id = 1L, replication = 1L, rng = rng,
             local = local, pools = info_pools(local))
  expect_invisible(info_validate(x, condition, 1L, rng))
  bad <- x
  bad$local$p[1L] <- .123456
  expect_error(info_validate(bad, condition, 1L, rng))
  bad <- x
  bad$local[1L, ] <- bad$local[2L, ]
  expect_error(info_validate(bad, condition, 1L, rng))
  bad <- x
  bad$rng[2L] <- bad$rng[2L] + 1L
  expect_error(info_validate(bad, condition, 1L, rng))
  before <- .Random.seed
  out <- tempfile("information-checkpoint-")
  dir.create(out)
  on.exit(unlink(out, recursive = TRUE))
  path <- file.path(out, "rep.rds")
  info_save(x, path)
  expect_identical(readRDS(path), x)
  expect_identical(.Random.seed, before)
})
message("Information sensitivity checks passed.")
