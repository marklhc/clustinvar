test_that("cluster_fit returns data frame with correct structure", {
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
    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    expect_s3_class(result, "data.frame")
    expect_gt(nrow(result), 0)
    expect_true("cluster" %in% names(result))
    expect_true("n_j" %in% names(result))

    # Check that one row per cluster
    unique_clusters <- unique(demo_subset$cluster)
    expect_equal(nrow(result), length(unique_clusters))
})

test_that("cluster_fit works with metric constraints", {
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
    result <- cluster_fit(fit, constraint = "loadings", warn = FALSE)

    expect_s3_class(result, "data.frame")
    expect_gt(nrow(result), 0)
})

test_that("cluster_fit returns note for small clusters", {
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

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    # At least one row should have a note about small n (cluster 1 has n=3 < P=4)
    expect_true(any(grepl("n_j <= P", result$note, ignore.case = TRUE)))
})

test_that("cluster_fit works with custom fit measures", {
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

    result <- cluster_fit(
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

# --- Step 2: cluster_fit.data.frame() method ---

test_that("cluster_fit.data.frame works with CFA and constraint = 'none'", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(4872)
    n_per <- 50
    n_clusters <- 10
    df <- data.frame(
        cluster = rep(1:n_clusters, each = n_per),
        y1 = rnorm(n_clusters * n_per),
        y2 = rnorm(n_clusters * n_per),
        y3 = rnorm(n_clusters * n_per),
        y4 = rnorm(n_clusters * n_per),
        y5 = rnorm(n_clusters * n_per)
    )

    model <- 'factor =~ y1 + y2 + y3 + y4 + y5'

    result <- cluster_fit(
        df,
        cluster = "cluster",
        model = model,
        fit_function = lavaan::cfa,
        constraint = "none",
        warn = FALSE,
        check.gradient = FALSE
    )

    expect_s3_class(result, "cluster_fit")
    expect_s3_class(result, "data.frame")
    expect_equal(nrow(result), n_clusters)
    # Adjustment adds .adj column for whichever pvalue variant is present
    adj_cols <- grep("\\.adj$", names(result), value = TRUE)
    expect_true(length(adj_cols) > 0)
})

test_that("cluster_fit.data.frame works with constraint = 'loadings'", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(6219)
    n_per <- 80
    n_clusters <- 5
    df <- data.frame(
        cluster = rep(1:n_clusters, each = n_per),
        y1 = rnorm(n_clusters * n_per),
        y2 = rnorm(n_clusters * n_per),
        y3 = rnorm(n_clusters * n_per),
        y4 = rnorm(n_clusters * n_per),
        y5 = rnorm(n_clusters * n_per)
    )

    model <- 'factor =~ y1 + y2 + y3 + y4 + y5'

    result <- cluster_fit(
        df,
        cluster = "cluster",
        model = model,
        fit_function = lavaan::cfa,
        constraint = "loadings",
        warn = FALSE,
        check.gradient = FALSE
    )

    expect_s3_class(result, "cluster_fit")
    expect_equal(nrow(result), n_clusters)
})

test_that("cluster_fit.data.frame errors for loadings + efa", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(3841)
    df <- data.frame(
        cluster = rep(1:5, each = 50),
        y1 = rnorm(250),
        y2 = rnorm(250),
        y3 = rnorm(250)
    )

    expect_error(
        cluster_fit(
            df,
            cluster = "cluster",
            fit_function = lavaan::efa,
            constraint = "loadings",
            fit_function_args = list(nfactors = 1),
            warn = FALSE
        ),
        "not supported for non-CFA/SEM"
    )
})

test_that("cluster_fit.data.frame accepts pre-fitted lavaan model", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(5173)
    n_per <- 60
    n_clusters <- 5
    df <- data.frame(
        cluster = rep(1:n_clusters, each = n_per),
        y1 = rnorm(n_clusters * n_per),
        y2 = rnorm(n_clusters * n_per),
        y3 = rnorm(n_clusters * n_per)
    )

    model <- 'factor =~ y1 + y2 + y3'
    ref_fit <- lavaan::cfa(model, data = df)

    result <- cluster_fit(
        df,
        cluster = "cluster",
        model = ref_fit,
        fit_function = lavaan::cfa,
        constraint = "loadings",
        warn = FALSE,
        check.gradient = FALSE
    )

    expect_s3_class(result, "cluster_fit")
})

# --- Step 3: p-value adjustment tests ---

test_that("adjust = 'BH' produces .adj columns matching stats::p.adjust()", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    if ("pvalue.adj" %in% names(result)) {
        expected <- stats::p.adjust(result$pvalue, method = "BH")
        expect_equal(result$pvalue.adj, expected, tolerance = 1e-10)
    } else if ("pvalue.swain.adj" %in% names(result)) {
        expected <- stats::p.adjust(result$pvalue.swain, method = "BH")
        expect_equal(result$pvalue.swain.adj, expected, tolerance = 1e-10)
    }
})

test_that("adjust = 'none' adds no .adj columns", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE, adjust = "none")

    adj_cols <- grep("\\.adj$", names(result), value = TRUE)
    expect_equal(length(adj_cols), 0)
})

# --- Step 4: print and summary tests ---

test_that("print.cluster_fit runs without error", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    expect_output(print(result))
})

test_that("summary.cluster_fit returns pooled chi-square matching pool_cluster_chisq()", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    summary_result <- summary(result)
    direct_result <- pool_cluster_chisq(result)

    expect_s3_class(summary_result, "cluster_fit_pooled")
    expect_s3_class(direct_result, "cluster_fit_pooled")

    # Both should give the same chi-square and p-value
    chisq_col <- names(summary_result)[names(summary_result) != "n_clusters" &
                                      names(summary_result) != "df" &
                                      names(summary_result) != "scaling.factor" &
                                      names(summary_result) != "p.value" &
                                      names(summary_result) != "rmsea" &
                                      names(summary_result) != "n_total"]
    expect_equal(summary_result[[chisq_col]], direct_result[[chisq_col]])
    expect_equal(summary_result$p.value, direct_result$p.value)
})

test_that("pool_cluster_chisq on cluster_fit object has correct class", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")
    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    pooled <- pool_cluster_chisq(result)

    expect_s3_class(pooled, "cluster_fit_pooled")
    expect_s3_class(pooled, "data.frame")
})

test_that("print.cluster_fit_pooled runs without error", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")
    result <- cluster_fit(fit, constraint = "none", warn = FALSE)
    pooled <- pool_cluster_chisq(result)

    expect_output(print(pooled))
})

test_that("pool_cluster_chisq on plain data.frame still works (backward compat)", {
    plain_df <- data.frame(
        cluster = c(1, 2, 3),
        chisq = c(10.5, 12.3, 8.7),
        df = c(5, 5, 5)
    )

    result <- pool_cluster_chisq(plain_df)

    expect_s3_class(result, "data.frame")
    expect_equal(result$chisq, 31.5)
})

# --- Step 6: return_lavaan tests ---

test_that("return_lavaan = TRUE stores lavaan objects as attribute", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")
    result <- cluster_fit(fit, constraint = "none", warn = FALSE, return_lavaan = TRUE)

    fits <- attr(result, "lavaan_fits")
    expect_false(is.null(fits))
    expect_true(is.list(fits))
    # Names should match cluster IDs
    expect_equal(sort(names(fits)), as.character(sort(unique(demo_subset$cluster))))
    # Each element should be a lavaan object (or NULL for failed fits)
    for (f in fits) {
        expect_true(inherits(f, "lavaan") || is.null(f))
    }
})

test_that("return_lavaan = FALSE stores no attribute", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")
    result <- cluster_fit(fit, constraint = "none", warn = FALSE, return_lavaan = FALSE)

    expect_null(attr(result, "lavaan_fits"))
})

test_that("return_lavaan works with data.frame method", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(7391)
    n_per <- 50
    n_clusters <- 5
    df <- data.frame(
        cluster = rep(1:n_clusters, each = n_per),
        y1 = rnorm(n_clusters * n_per),
        y2 = rnorm(n_clusters * n_per),
        y3 = rnorm(n_clusters * n_per),
        y4 = rnorm(n_clusters * n_per)
    )

    model <- 'factor =~ y1 + y2 + y3 + y4'

    result <- cluster_fit(
        df,
        cluster = "cluster",
        model = model,
        fit_function = lavaan::cfa,
        constraint = "none",
        return_lavaan = TRUE,
        warn = FALSE,
        check.gradient = FALSE
    )

    fits <- attr(result, "lavaan_fits")
    expect_false(is.null(fits))
    expect_equal(length(fits), n_clusters)
})

test_that("cluster_lavaan_fits accessor works and errors on missing attribute", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")
    result_with_fits <- cluster_fit(fit, constraint = "none", warn = FALSE, return_lavaan = TRUE)
    result_without_fits <- cluster_fit(fit, constraint = "none", warn = FALSE, return_lavaan = FALSE)

    # Accessor should succeed when fits are stored
    fits <- cluster_lavaan_fits(result_with_fits)
    expect_true(is.list(fits))

    # Accessor should error when no fits stored
    expect_error(
        cluster_lavaan_fits(result_without_fits),
        "No lavaan objects stored"
    )
})

# --- Step 7: New constraint levels (lv.variances, residuals) ---

test_that("cluster_fit works with lv.variances constraint", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result_lvvar <- cluster_fit(fit, constraint = "lv.variances", warn = FALSE)
    result_loadings <- cluster_fit(fit, constraint = "loadings", warn = FALSE)

    expect_s3_class(result_lvvar, "cluster_fit")
    expect_equal(nrow(result_lvvar), nrow(result_loadings))
    # lv.variances fixes more params than loadings → higher df
    expect_true(all(result_lvvar$df >= result_loadings$df))
})

test_that("cluster_fit works with residuals constraint", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result_resid <- cluster_fit(fit, constraint = "residuals", warn = FALSE)
    result_loadings <- cluster_fit(fit, constraint = "loadings", warn = FALSE)

    expect_s3_class(result_resid, "cluster_fit")
    expect_equal(nrow(result_resid), nrow(result_loadings))
    # residuals fixes more params than loadings → higher df
    expect_true(all(result_resid$df >= result_loadings$df))
})

test_that("cluster_fit.data.frame works with lv.variances and residuals constraints", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(6219)
    n_per <- 80
    n_clusters <- 5
    df <- data.frame(
        cluster = rep(1:n_clusters, each = n_per),
        y1 = rnorm(n_clusters * n_per),
        y2 = rnorm(n_clusters * n_per),
        y3 = rnorm(n_clusters * n_per),
        y4 = rnorm(n_clusters * n_per),
        y5 = rnorm(n_clusters * n_per)
    )

    model <- 'factor =~ y1 + y2 + y3 + y4 + y5'

    result_lvvar <- cluster_fit(
        df,
        cluster = "cluster",
        model = model,
        fit_function = lavaan::cfa,
        constraint = "lv.variances",
        warn = FALSE,
        check.gradient = FALSE
    )

    result_resid <- cluster_fit(
        df,
        cluster = "cluster",
        model = model,
        fit_function = lavaan::cfa,
        constraint = "residuals",
        warn = FALSE,
        check.gradient = FALSE
    )

    expect_s3_class(result_lvvar, "cluster_fit")
    expect_s3_class(result_resid, "cluster_fit")
    expect_equal(nrow(result_lvvar), n_clusters)
    expect_equal(nrow(result_resid), n_clusters)
})

test_that("cluster_fit.data.frame errors for new constraints + efa", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(3841)
    df <- data.frame(
        cluster = rep(1:5, each = 50),
        y1 = rnorm(250),
        y2 = rnorm(250),
        y3 = rnorm(250)
    )

    expect_error(
        cluster_fit(
            df,
            cluster = "cluster",
            fit_function = lavaan::efa,
            constraint = "lv.variances",
            fit_function_args = list(nfactors = 1),
            warn = FALSE
        ),
        "not supported for non-CFA/SEM"
    )

    expect_error(
        cluster_fit(
            df,
            cluster = "cluster",
            fit_function = lavaan::efa,
            constraint = "residuals",
            fit_function_args = list(nfactors = 1),
            warn = FALSE
        ),
        "not supported for non-CFA/SEM"
    )
})
