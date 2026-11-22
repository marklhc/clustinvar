test_that("cluster_fit returns data frame with correct structure", {
    result <- test_demo_fit()

    expect_s3_class(result, "data.frame")
    expect_gt(nrow(result), 0)
    expect_true("cluster" %in% names(result))
    expect_true("n_j" %in% names(result))

    # Check that one row per cluster
    unique_clusters <- unique(test_demo_data()$cluster)
    expect_equal(nrow(result), length(unique_clusters))
})

test_that("cluster_fit works with metric constraints", {
    result <- test_demo_fit(constraint = "loadings")

    expect_s3_class(result, "data.frame")
    expect_gt(nrow(result), 0)
})

test_that("cluster_fit returns note for small clusters", {
    result <- test_tiny_cluster_fit()

    # At least one row should have a note about small n (cluster 1 has n=3 < P=4)
    expect_true(any(grepl("n_j <= P", result$note, ignore.case = TRUE)))
})

test_that("cluster_fit works with custom fit measures", {
    custom_measures <- c("chisq", "df", "pvalue", "rmsea", "cfi")
    result <- test_demo_fit(fit_measures = custom_measures)

    # Correction columns are added; df and CFI retain their original values.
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

test_that("adjust = 'BH' produces .adj columns matching stats::p.adjust()", {
    result <- test_demo_fit()
    for (col in c("pvalue", "pvalue.swain")) {
        expected <- stats::p.adjust(result[[col]], method = "BH")
        expect_equal(result[[paste0(col, ".adj")]], expected, tolerance = 1e-10)
    }
})

test_that("adjust = 'none' adds no .adj columns", {
    result <- test_demo_fit(adjust = "none")

    adj_cols <- grep("\\.adj$", names(result), value = TRUE)
    expect_equal(length(adj_cols), 0)
})

test_that("summary.cluster_fit returns pooled chi-square matching pool_cluster_chisq()", {
    result <- test_demo_fit()

    summary_result <- summary(result)
    direct_result <- pool_cluster_chisq(result)

    expect_s3_class(summary_result, "cluster_fit_pooled")

    # Both should give the same chi-square and p-value
    chisq_col <- attr(direct_result, "chisq_col")
    expect_equal(summary_result[[chisq_col]], direct_result[[chisq_col]])
    expect_equal(summary_result$p.value, direct_result$p.value)
})

test_that("a pooled cluster_fit has the expected class and prints", {
    pooled <- pool_cluster_chisq(test_demo_fit())
    expect_s3_class(pooled, "cluster_fit_pooled")
    expect_s3_class(pooled, "data.frame")
    expect_output(print(pooled))
})

test_that("return_lavaan = TRUE stores lavaan objects as attribute", {
    result <- test_demo_fit(return_lavaan = TRUE)

    fits <- attr(result, "lavaan_fits")
    expect_false(is.null(fits))
    expect_true(is.list(fits))
    # Names should match cluster IDs
    expect_equal(sort(names(fits)), as.character(sort(unique(test_demo_data()$cluster))))
    # Each element should be a lavaan object (or NULL for failed fits)
    for (f in fits) {
        expect_true(inherits(f, "lavaan") || is.null(f))
    }
})

test_that("return_lavaan = FALSE stores no attribute", {
    result <- test_demo_fit(return_lavaan = FALSE)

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
    result_with_fits <- test_demo_fit(return_lavaan = TRUE)
    result_without_fits <- test_demo_fit(return_lavaan = FALSE)

    # Accessor should succeed when fits are stored
    fits <- cluster_lavaan_fits(result_with_fits)
    expect_true(is.list(fits))

    # Accessor should error when no fits stored
    expect_error(
        cluster_lavaan_fits(result_without_fits),
        "No lavaan objects stored"
    )
})

test_that("cluster_fit works with lv.variances constraint", {
    result_lvvar <- test_demo_fit(constraint = "lv.variances")
    result_loadings <- test_demo_fit(constraint = "loadings")

    expect_s3_class(result_lvvar, "cluster_fit")
    expect_equal(nrow(result_lvvar), nrow(result_loadings))
    # lv.variances fixes more params than loadings → higher df
    expect_true(all(result_lvvar$df >= result_loadings$df))
})

test_that("cluster_fit works with residuals constraint", {
    result_resid <- test_demo_fit(constraint = "residuals")
    result_loadings <- test_demo_fit(constraint = "loadings")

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
