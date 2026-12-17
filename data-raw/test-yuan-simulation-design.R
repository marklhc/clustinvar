## Run from the package root: Rscript data-raw/test-yuan-simulation-design.R
library(testthat)
## Tests 3-6 exercise the development package, not a stale installed build.
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)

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

test_that("Yuan 2017 reproduces the public Wishart MLM arm", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  for (distribution in c("gaussian", "t10")) {
    set.seed(374)
    blocks <- lapply(c(50L, 50L), design$mlm_generate, distribution = distribution)
    dat <- do.call(rbind, lapply(seq_along(blocks), function(i) {
      transform(blocks[[i]], cluster = i)
    }))
    fit <- clustinvar::cluster_fit(
      dat, cluster = "cluster", model = design$mlm_model, estimator = "MLM",
      likelihood = "wishart", missing = "listwise", information = "expected",
      h1.information = "structured", constraint = "none", meanstructure = FALSE,
      adjust = "none", small_sample_correction = "yuan2017", warn = FALSE)
    expect_true(all(is.finite(fit$chisq.scaled.yuan2017)))
    expect_equal(fit$chisq.scaled.yuan2017, fit$c.yuan2017 * fit$chisq.scaled)
    expect_equal(fit$pvalue.scaled.yuan2017,
                 stats::pchisq(fit$chisq.scaled.yuan2017, fit$df.scaled,
                               lower.tail = FALSE))
    records <- attr(fit, "yuan2017_records")
    expect_true(all(vapply(records, function(r) identical(r$issue, ""), logical(1))))
  }
})

test_that("Yuan 2017 returns a reason instead of a wrong-likelihood correction", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  set.seed(374)
  blocks <- lapply(c(50L, 50L), design$mlm_generate, distribution = "gaussian")
  dat <- do.call(rbind, lapply(seq_along(blocks), function(i) {
    transform(blocks[[i]], cluster = i)
  }))
  fit <- clustinvar::cluster_fit(
    dat, cluster = "cluster", model = design$mlm_model, estimator = "MLM",
    likelihood = "normal", missing = "listwise", information = "expected",
    h1.information = "structured", constraint = "none", meanstructure = FALSE,
    adjust = "none", small_sample_correction = "yuan2017", warn = FALSE)
  expect_true(all(is.na(fit$chisq.scaled.yuan2017)))
  expect_true(all(grepl("Yuan 2017 unavailable", fit$note)))
})

test_that("Yuan 2017 is refused for out-of-scope MLR at the invariance entry point", {
  expect_error(clustinvar::cluster_invariance(
    lavaan::HolzingerSwineford1939, cluster = "school",
    model = "visual =~ x1 + x2 + x3
             textual =~ x4 + x5 + x6
             speed =~ x7 + x8 + x9",
    estimator = "MLR", small_sample_correction = "yuan2017"),
    "requires `estimator = \"MLM\"`")
})

test_that("enabling Yuan 2017 and Yuan 2015 leaves the archived arms unchanged", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  design$mlm_prefixes <- c(1L, 2L)
  set.seed(374)
  rng <- .Random.seed
  none <- design$mlm_replicate(50L, "gaussian", 1L, rng, yuan2017 = FALSE, yuan2015 = FALSE)
  only_y17 <- design$mlm_replicate(50L, "gaussian", 1L, rng, yuan2017 = TRUE, yuan2015 = FALSE)
  both <- design$mlm_replicate(50L, "gaussian", 1L, rng, yuan2017 = TRUE, yuan2015 = TRUE)
  ## All original local columns and the legacy pools are untouched by either arm.
  for (nm in names(none$local)) {
    expect_identical(none$local[[nm]], only_y17$local[[nm]])
    expect_identical(none$local[[nm]], both$local[[nm]])
  }
  expect_identical(none$pools, only_y17$pools)
  expect_identical(none$pools, both$pools)
  expect_true(any(only_y17$local$Yuan2017_available))
  expect_false("Yuan2015" %in% names(only_y17$local))
  expect_true(any(both$local$Yuan2015_available))
  expect_equal(is.finite(both$local$Yuan2017), both$local$Yuan2017_available)
  expect_equal(is.finite(both$local$Yuan2015), both$local$Yuan2015_available)
})

## Synthetic fixture for mlm_summarize: two replications, two clusters each.
## Cluster 1 is Yuan 2017-available in both replications; cluster 2 is usable
## but never available. Yuan 2017 rejects in replication 1 only; SB_wishart
## never rejects; SB/Swain/Yuan/ML/Bartlett reject in replication 2 (cluster
## 1, inside the Yuan 2017 cohort) and in replication 1 (cluster 2, outside
## it). With mlm_df = 19 and alpha = .05, statistics of 10 and 40 are safe
## non-rejections and rejections.
y17_synthetic <- function(design, prefixes) {
  local <- rbind(
    data.frame(cluster = 1:2, rep = 1L, SB = c(10, 40), Swain = c(10, 40),
               Yuan = c(10, 40), ML = c(10, 40), Bartlett = c(10, 40),
               Yuan2017 = c(40, NA_real_), SB_wishart = c(10, NA_real_),
               usable = TRUE, Yuan2017_available = c(TRUE, FALSE),
               usable_yuan2017 = c(TRUE, FALSE),
               Yuan2017_issue = c("", "synthetic gap"), scale = 1,
               Yuan2015 = c(40, NA_real_), usable_yuan2015 = c(TRUE, FALSE),
               Yuan2015_available = c(TRUE, FALSE),
               Yuan2015_issue = c("", "synthetic gap")),
    data.frame(cluster = 1:2, rep = 2L, SB = c(40, 40), Swain = c(40, 40),
               Yuan = c(40, 40), ML = c(40, 40), Bartlett = c(40, 40),
               Yuan2017 = c(10, NA_real_), SB_wishart = c(10, NA_real_),
               usable = TRUE, Yuan2017_available = c(TRUE, FALSE),
               usable_yuan2017 = c(TRUE, FALSE),
               Yuan2017_issue = c("", "synthetic gap"), scale = 1,
               Yuan2015 = c(10, NA_real_), usable_yuan2015 = c(TRUE, FALSE),
               Yuan2015_available = c(TRUE, FALSE),
               Yuan2015_issue = c("", "synthetic gap"))
  )
  pools <- do.call(rbind, lapply(prefixes, function(J) {
    do.call(rbind, lapply(1:2, function(r) data.frame(
      J = J, method = setdiff(design$mlm_methods, "MLMVS"), rep = r,
      k = J, p = .5, stat = 25, df = 19 * J, n_converged = J,
      n_admissible = J, n_valid_ml = J, n_valid_sb = J, n_admissible_sb = J)))
  }))
  list(local = local, pools = pools)
}

## Synthetic fixture for the Yuan 2015 arm: three clusters, two replications.
## Cluster 1 is available for both corrections; cluster 2 only for Yuan 2015;
## cluster 3 only for Yuan 2017. Yuan 2015 rejects clusters 1 and 2 in
## replication 1 and cluster 2 in replication 2; Yuan 2017 rejects cluster 1 in
## replication 2 and cluster 3 in both. The two corrections disagree on the
## common cohort (cluster 1) in both replications, so a self-comparison or an
## arm-specific cohort changes the discordances.
y15_synthetic <- function(design, prefixes) {
  local <- data.frame(
    cluster = rep(1:3, 2L), rep = rep(1:2, each = 3L),
    SB = c(10, 40, 40, 40, 40, 40), Swain = c(10, 40, 40, 40, 40, 40),
    Yuan = c(10, 40, 40, 40, 40, 40), ML = c(10, 40, 40, 40, 40, 40),
    Bartlett = c(10, 40, 40, 40, 40, 40),
    Yuan2017 = c(10, NA_real_, 40, 40, NA_real_, 40),
    SB_wishart = c(10, NA_real_, 40, 10, NA_real_, 40),
    usable = TRUE,
    Yuan2017_available = c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE),
    usable_yuan2017 = c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE),
    Yuan2017_issue = c("", "synthetic gap", "", "", "synthetic gap", ""),
    scale = 1,
    Yuan2015 = c(40, 40, NA_real_, 10, 40, NA_real_),
    usable_yuan2015 = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE),
    Yuan2015_available = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE),
    Yuan2015_issue = c("", "", "synthetic gap", "", "", "synthetic gap"),
    stringsAsFactors = FALSE
  )
  pools <- do.call(rbind, lapply(prefixes, function(J) {
    do.call(rbind, lapply(1:2, function(r) data.frame(
      J = J, method = setdiff(design$mlm_methods, "MLMVS"), rep = r,
      k = J, p = .5, stat = 25, df = 19 * J, n_converged = J,
      n_admissible = J, n_valid_ml = J, n_valid_sb = J, n_admissible_sb = J)))
  }))
  list(local = local, pools = pools)
}

test_that("mlm_summarize stacks Yuan 2017 availability across replications", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  design$mlm_prefixes <- c(1L, 2L)
  fx <- y17_synthetic(design, design$mlm_prefixes)
  sm <- design$mlm_summarize(fx$local, fx$pools, reps = 2L)
  avail <- sm$yuan2017_availability
  expect_equal(avail$J, c(1L, 2L))
  ## Slicing replication 1 only (the former seq_len(J) bug) would report 1
  ## and 2 attempted clusters instead of 2 and 4.
  expect_equal(avail$attempted_clusters, c(2L, 4L))
  expect_equal(avail$available_clusters, c(2L, 2L))
  expect_equal(avail$unavailable_clusters, c(0L, 2L))
  expect_equal(avail$top_reason, c("", "synthetic gap"))
})

test_that("Yuan 2017 paired contrasts restrict both sides to the cohort", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  design$mlm_prefixes <- 1L
  fx <- y17_synthetic(design, design$mlm_prefixes)
  sm <- design$mlm_summarize(fx$local, fx$pools, reps = 2L)
  rates <- sm$local_rates
  y17_rates <- rates[rates$method %in% c("Yuan2017", "SB_wishart"), ]
  expect_equal(nrow(y17_rates), 2L)
  expect_equal(y17_rates$usable_clusters, rep(2L, 2L))
  expect_equal(y17_rates$rejections, c(1L, 0L))
  pairs <- sm$local_paired[sm$local_paired$a == "Yuan2017", ]
  expect_equal(nrow(pairs), 3L)
  expect_equal(sort(pairs$b), sort(c("SB", "SB_wishart", "Swain")))
  expect_equal(pairs$usable_clusters, rep(2L, 3L))
  ## Yuan 2017 rejects in replication 1 only. SB also rejects in replication
  ## 2 (cluster 1, in cohort) and replication 1 (cluster 2, outside cohort);
  ## an unmasked comparator would count the outside-cluster rejection and
  ## report a negative difference.
  sb <- pairs[pairs$b == "SB", ]
  expect_equal(sb$difference, 0)
  expect_equal(sb$a_only, 1L)
  expect_equal(sb$b_only, 1L)
  w <- pairs[pairs$b == "SB_wishart", ]
  expect_equal(w$difference, .5)
  expect_equal(w$a_only, 1L)
  expect_equal(w$b_only, 0L)
})

test_that("an empty Yuan 2017 cohort yields NA rates, not fabricated zeros", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  design$mlm_prefixes <- 1L
  fx <- y17_synthetic(design, design$mlm_prefixes)
  fx$local$Yuan2017_available <- FALSE
  fx$local$usable_yuan2017 <- FALSE
  fx$local$Yuan2017_issue <- "synthetic gap"
  sm <- design$mlm_summarize(fx$local, fx$pools, reps = 2L)
  y17_rates <- sm$local_rates[sm$local_rates$method == "Yuan2017", ]
  expect_equal(y17_rates$usable_clusters, 0L)
  expect_equal(y17_rates$rejections, 0L)
  expect_true(is.na(y17_rates$rate))
  pairs <- sm$local_paired[sm$local_paired$a == "Yuan2017", ]
  expect_equal(nrow(pairs), 3L)
  expect_equal(pairs$usable_clusters, rep(0L, 3L))
  expect_equal(pairs$a_only, rep(0L, 3L))
  expect_equal(pairs$b_only, rep(0L, 3L))
  expect_true(all(is.na(pairs$difference)))
  avail <- sm$yuan2017_availability
  expect_equal(avail$available_clusters, 0L)
  expect_equal(avail$unavailable_clusters, 2L)
  expect_equal(avail$top_reason, "synthetic gap")
})

test_that("mlm_attach_yuan2017 records clusters omitted from the fit", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  local <- data.frame(cluster = 1:3, usable = TRUE)
  y17 <- data.frame(
    cluster = 1:2, Yuan2017 = c(1, 2), Yuan2017_p = c(.5, .5),
    Yuan2017_factor = c(1, 1), SB_wishart = c(1, 2),
    Yuan2017_available = c(TRUE, TRUE), Yuan2017_issue = c("", ""),
    Yuan2017_extrapolation = c("", ""))
  out <- design$mlm_attach_yuan2017(local, y17)
  expect_equal(out$Yuan2017, c(1, 2, NA_real_))
  expect_false(out$Yuan2017_available[3])
  expect_equal(out$Yuan2017_issue[3], "cluster omitted from cluster_fit")
  expect_false(out$usable_yuan2017[3])
  expect_true(out$usable_yuan2017[1])
})

test_that("Yuan 2015 vs Yuan 2017 contrasts use the common cohort", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  design$mlm_prefixes <- c(1L, 3L)
  fx <- y15_synthetic(design, design$mlm_prefixes)
  sm <- design$mlm_summarize(fx$local, fx$pools, reps = 2L)
  rates <- sm$local_rates
  y15 <- rates[rates$method == "Yuan2015", ]
  y17 <- rates[rates$method == "Yuan2017", ]
  ## Yuan 2015 is available on clusters 1 and 2; Yuan 2017 on clusters 1 and 3.
  expect_equal(y15$usable_clusters, 4L)
  expect_equal(y15$rejections, 3L)
  expect_equal(y15$rate, .75)
  expect_equal(y17$usable_clusters, 4L)
  expect_equal(y17$rejections, 3L)
  expect_equal(y17$rate, .75)
  pairs <- sm$local_paired[sm$local_paired$a == "Yuan2015", ]
  expect_equal(nrow(pairs), 4L)
  expect_equal(sort(pairs$b), sort(c("Yuan2017", "SB_wishart", "SB", "Swain")))
  ## The common cohort is cluster 1 in both replications: two clusters, not
  ## either arm's four-cluster cohort.
  expect_equal(pairs$usable_clusters, rep(2L, 4L))
  pair <- pairs[pairs$b == "Yuan2017", ]
  ## Yuan 2015 rejects cluster 1 in replication 1; Yuan 2017 rejects it in
  ## replication 2. Using either arm's own cohort or comparing Yuan 2015 with
  ## itself would change the denominator or the discordances.
  expect_equal(pair$a_only, 1L)
  expect_equal(pair$b_only, 1L)
  expect_equal(pair$difference, 0)
  expect_equal(pair$mcse, 1)
  w <- pairs[pairs$b == "SB_wishart", ]
  expect_equal(w$difference, .5)
  expect_equal(w$a_only, 1L)
  expect_equal(w$b_only, 0L)
  avail <- sm$yuan2015_availability
  expect_equal(avail$attempted_clusters, c(2L, 6L))
  expect_equal(avail$available_clusters, c(2L, 4L))
  expect_equal(avail$unavailable_clusters, c(0L, 2L))
  expect_equal(avail$top_reason, c("", "synthetic gap"))
})

test_that("mlm_attach_yuan2015 records omitted clusters and unusable rows", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  local <- data.frame(cluster = c(3L, 1L, 2L), usable = c(TRUE, TRUE, FALSE))
  y15 <- data.frame(
    cluster = 1:2, Yuan2015 = c(1, 2), Yuan2015_p = c(.5, .5),
    Yuan2015_factor = c(1, 1), Yuan2015_available = c(TRUE, TRUE),
    Yuan2015_issue = c("", ""))
  out <- design$mlm_attach_yuan2015(local, y15)
  expect_equal(out$Yuan2015, c(NA_real_, 1, 2))
  expect_equal(out$Yuan2015_available, c(FALSE, TRUE, TRUE))
  expect_equal(out$Yuan2015_issue,
               c("cluster omitted from cluster_fit", "", ""))
  expect_equal(out$usable_yuan2015, c(FALSE, TRUE, FALSE))
})

test_that("an empty Yuan 2015 cohort yields NA rates, not fabricated zeros", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  design$mlm_prefixes <- c(1L, 3L)
  fx <- y15_synthetic(design, design$mlm_prefixes)
  fx$local$Yuan2015_available <- FALSE
  fx$local$usable_yuan2015 <- FALSE
  fx$local$Yuan2015_issue <- "synthetic gap"
  sm <- design$mlm_summarize(fx$local, fx$pools, reps = 2L)
  y15 <- sm$local_rates[sm$local_rates$method == "Yuan2015", ]
  expect_equal(y15$usable_clusters, 0L)
  expect_equal(y15$rejections, 0L)
  expect_true(is.na(y15$rate))
  expect_true(is.na(y15$mcse))
  pairs <- sm$local_paired[sm$local_paired$a == "Yuan2015", ]
  expect_equal(nrow(pairs), 4L)
  expect_equal(pairs$usable_clusters, rep(0L, 4L))
  expect_equal(pairs$a_only, rep(0L, 4L))
  expect_equal(pairs$b_only, rep(0L, 4L))
  expect_true(all(is.na(pairs$difference)))
  avail <- sm$yuan2015_availability
  expect_equal(avail$available_clusters, c(0L, 0L))
  expect_equal(avail$unavailable_clusters, c(2L, 6L))
  expect_equal(avail$top_reason, c("synthetic gap", "synthetic gap"))
})

test_that("an empty intersection leaves Yuan 2015 usable but its pairs empty", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  design$mlm_prefixes <- 1L
  fx <- y15_synthetic(design, design$mlm_prefixes)
  fx$local$Yuan2017_available <- FALSE
  fx$local$usable_yuan2017 <- FALSE
  fx$local$Yuan2017_issue <- "synthetic gap"
  sm <- design$mlm_summarize(fx$local, fx$pools, reps = 2L)
  y15 <- sm$local_rates[sm$local_rates$method == "Yuan2015", ]
  expect_equal(y15$usable_clusters, 4L)
  expect_equal(y15$rate, .75)
  pairs <- sm$local_paired[sm$local_paired$a == "Yuan2015", ]
  expect_equal(pairs$usable_clusters, rep(0L, 4L))
  expect_true(all(is.na(pairs$difference)))
})

test_that("mlm_summarize rejects a local missing an arm issue column", {
  design <- new.env()
  sys.source("data-raw/sim_res_mlm_yuan.R", envir = design)
  design$mlm_prefixes <- 1L
  fx <- y15_synthetic(design, design$mlm_prefixes)
  fx$local$Yuan2015_issue <- NULL
  expect_error(design$mlm_summarize(fx$local, fx$pools, reps = 2L),
               "lacks the Yuan 2017 or Yuan 2015 columns")
})
