test_that("fit_cluster_mcfa returns data frame with correct structure", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # Use a subset of Demo.twolevel with very few clusters for speed
    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    # Fit a simple two-level CFA using subset data
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster",
    )

    # Test configural invariance (no constraints)
    result <- fit_cluster_mcfa(fit, constraint = "none", warn = FALSE)

    expect_s3_class(result, "data.frame")
    expect_gt(nrow(result), 0)
    expect_true("cluster" %in% names(result))
    expect_true("n_j" %in% names(result))

    # Check that one row per cluster
    unique_clusters <- unique(demo_subset$cluster)
    expect_equal(nrow(result), length(unique_clusters))
})

test_that("fit_cluster_mcfa works with metric constraints", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # Use a subset of Demo.twolevel with very few clusters for speed
    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster",
    )

    # Test metric invariance (loadings fixed)
    result <- fit_cluster_mcfa(fit, constraint = "loadings", warn = FALSE)

    expect_s3_class(result, "data.frame")
    expect_gt(nrow(result), 0)
})

test_that("fit_cluster_mcfa returns note for small clusters", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # Create a tiny dataset with some clusters having n <= P (P = 4 here)
    set.seed(123)
    tiny_dat <- data.frame(
        cluster = rep(1:5, times = c(3, 10, 8, 6, 9)),
        y1 = rnorm(36),
        y2 = rnorm(36),
        y3 = rnorm(36),
        y4 = rnorm(36)
    )

    # Must specify both levels when data is clustered
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
    '

    fit <- cfa(
        model,
        data = tiny_dat,
        cluster = "cluster"
    )

    result <- fit_cluster_mcfa(fit, constraint = "none", warn = FALSE)

    # At least one row should have a note about small n (cluster 1 has n=3 < P=4)
    expect_true(any(grepl("n_j <= P", result$note, ignore.case = TRUE)))
})

test_that("fit_cluster_mcfa works with custom fit measures", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # Use a subset of Demo.twolevel with very few clusters for speed
    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster",
    )

    custom_measures <- c("chisq", "df", "pvalue", "rmsea", "cfi")

    result <- fit_cluster_mcfa(
        fit,
        fit_measures = custom_measures,
        constraint = "none",
        warn = FALSE
    )

    # With swain_correction=TRUE (default), chisq/pvalue/rmsea get ".swain"
    # suffixes; df, cfi are unaffected and keep their lavaan names
    expect_true("cfi" %in% names(result))
    expect_true("df" %in% names(result))
    expect_true("chisq.swain" %in% names(result))
    expect_true("pvalue.swain" %in% names(result))
    expect_true("rmsea.swain" %in% names(result))
    expect_true("c.swain" %in% names(result))
})

test_that(".detect_chisq_family detects ml family correctly", {
    measures <- c("chisq", "df", "pvalue", "rmsea")
    result <- clustinvar:::.detect_chisq_family(measures)

    expect_equal(result$family, "ml")
    expect_equal(result$chisq, "chisq")
    expect_equal(result$df, "df")
    expect_equal(result$pvalue, "pvalue")
    expect_equal(result$rmsea, "rmsea")
    expect_null(result$rmsea.robust)
})

test_that(".detect_chisq_family detects scaled family correctly", {
    measures <- c("chisq.scaled", "df.scaled", "pvalue.scaled", "rmsea.scaled")
    result <- clustinvar:::.detect_chisq_family(measures)

    expect_equal(result$family, "scaled")
    expect_equal(result$chisq, "chisq.scaled")
    expect_equal(result$df, "df.scaled")
    expect_equal(result$pvalue, "pvalue.scaled")
    expect_equal(result$rmsea, "rmsea.scaled")
    expect_null(result$rmsea.robust)
})

test_that(".detect_chisq_family detects rmsea.robust when present", {
    measures <- c("chisq.scaled", "df.scaled", "pvalue.scaled", "rmsea.robust")
    result <- clustinvar:::.detect_chisq_family(measures)

    expect_equal(result$family, "scaled")
    expect_equal(result$rmsea.robust, "rmsea.robust")
})

test_that(".detect_chisq_family returns NULLs when no chi-square requested", {
    result <- clustinvar:::.detect_chisq_family(c("cfi", "tli"))

    expect_null(result$family)
    expect_null(result$chisq)
    expect_null(result$df)
})

test_that(".needs_baseline_measures detects baseline-relative indices", {
    expect_true(clustinvar:::.needs_baseline_measures(c("chisq", "cfi")))
    expect_true(clustinvar:::.needs_baseline_measures(c("tli", "rmsea")))
    expect_false(clustinvar:::.needs_baseline_measures(c("chisq", "df", "pvalue")))
})

test_that(".is_valid_cluster_fit rejects try-error objects", {
    err <- try(stop("boom"), silent = TRUE)
    expect_false(clustinvar:::.is_valid_cluster_fit(err, is_scaled = FALSE))
})
