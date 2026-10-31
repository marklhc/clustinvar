test_that("n_constrained is correctly computed for each constraint level", {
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

    # For one-factor CFA with 4 indicators:
    # Loadings free (excluding marker): y2, y3, y4 -> 3 params
    # Latent variance: fw~~fw -> 1 param
    # Residual variances: y1-y4 -> 4 params
    # Total free within-level params: 8

    result_none <- cluster_fit(fit, constraint = "none", warn = FALSE)
    result_loadings <- cluster_fit(fit, constraint = "loadings", warn = FALSE)
    result_lvvar <- cluster_fit(fit, constraint = "lv.variances", warn = FALSE)
    result_resid <- cluster_fit(fit, constraint = "residuals", warn = FALSE)
    result_all <- cluster_fit(fit, constraint = "all", warn = FALSE)

    expect_equal(attr(result_none, "n_constrained"), 0L)
    expect_equal(attr(result_loadings, "n_constrained"), 3L)
    expect_equal(attr(result_lvvar, "n_constrained"), 4L)
    expect_equal(attr(result_resid, "n_constrained"), 7L)
    expect_equal(attr(result_all, "n_constrained"), 8L)
})

test_that("pooled df is adjusted by subtracting n_constrained", {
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

    result_loadings <- cluster_fit(fit, constraint = "loadings", warn = FALSE)
    pooled <- pool_cluster_chisq(result_loadings)

    # Sum of per-cluster df minus n_constrained
    sum_df <- sum(result_loadings$df, na.rm = TRUE)
    expect_equal(pooled$df, sum_df - attr(result_loadings, "n_constrained"))
})

test_that("p-value is recomputed with adjusted df", {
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

    result_loadings <- cluster_fit(fit, constraint = "loadings", warn = FALSE)
    pooled <- pool_cluster_chisq(result_loadings)

    # Get the chi-square column used for pooling
    chisq_col <- attr(pooled, "chisq_col")

    # P-value should match pchisq with adjusted df
    expected_p <- pchisq(
        pooled[[chisq_col]],
        df = pooled$df,
        lower.tail = FALSE
    )
    expect_equal(pooled$p.value, expected_p, tolerance = 1e-10)
})

test_that("constraint = 'none' does not adjust pooled df (backward compat)", {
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

    result_none <- cluster_fit(fit, constraint = "none", warn = FALSE)
    pooled_none <- pool_cluster_chisq(result_none)

    # n_constrained = 0 so no adjustment
    expect_equal(pooled_none$df, sum(result_none$df, na.rm = TRUE))
})

test_that("plain data.frame pooling remains unchanged (backward compat)", {
    plain_df <- data.frame(
        cluster = c(1, 2, 3),
        chisq = c(10.5, 12.3, 8.7),
        df = c(5, 5, 5)
    )

    result <- pool_cluster_chisq(plain_df)

    expect_equal(result$chisq, 31.5)
    expect_equal(result$df, 15)
})

test_that("RMSEA is recomputed with adjusted df and the pooled cluster count", {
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

    result_all <- cluster_fit(fit, constraint = "all", warn = FALSE)
    pooled <- pool_cluster_chisq(result_all)

    # The adjusted df is unconditional: sum of per-cluster df minus n_constrained
    sum_df <- sum(result_all$df, na.rm = TRUE)
    n_constr <- attr(result_all, "n_constrained")
    expect_equal(pooled$df, sum_df - n_constr)
    expect_gt(pooled$df, 0)

    # Independent numeric check: J = number of poolable clusters,
    # E = N - J under the default Wishart likelihood,
    # RMSEA = sqrt(J * (T - D) / (D * E)) with the ADJUSTED df.
    # The default use_swain = TRUE pools the Swain-corrected statistic,
    # so T must come from the chisq.swain column.
    chisq_col <- attr(pooled, "chisq_col")
    valid <- !is.na(result_all[[chisq_col]]) & !is.na(result_all$df)
    J <- sum(valid)
    N <- sum(result_all$n_j[valid])
    E <- N - J
    T_pooled <- sum(result_all[[chisq_col]][valid])
    expect_equal(pooled$n_clusters, J)
    expect_equal(pooled$n_total, N)
    expect_equal(pooled$rmsea,
                 sqrt(J * max(0, T_pooled - pooled$df) / (pooled$df * E)),
                 tolerance = 1e-10)
})

test_that("pool_cluster_chisq stores n_constrained attribute", {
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

    result_loadings <- cluster_fit(fit, constraint = "loadings", warn = FALSE)
    pooled <- pool_cluster_chisq(result_loadings)

    expect_equal(attr(pooled, "n_constrained"), 3L)
})

test_that("df adjustment works with data.frame method", {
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

    # n_constrained should be non-zero for loadings
    expect_gt(attr(result, "n_constrained"), 0L)

    pooled <- pool_cluster_chisq(result)

    # Pooled df should be sum minus n_constrained
    expect_equal(pooled$df, sum(result$df, na.rm = TRUE) - attr(result, "n_constrained"))
})
