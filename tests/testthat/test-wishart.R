# Hand-computed Swain (1975) correction factor, mirroring the formula in
# R/swain-correction.R. `n_eff` is the effective sample size: `n_j` under the
# normal likelihood, `n_j - 1` under the Wishart likelihood. Used to
# cross-check the package's own correction values.
hand_c_swain <- function(df_j, n_eff, P) {
    cov_moments <- P * (P + 1) / 2
    q_cov <- cov_moments - df_j
    h_q <- (sqrt(1 + 8 * q_cov) - 1) / 2
    num_P <- P * (2 * P^2 + 3 * P - 1)
    num_q <- h_q * (2 * h_q^2 + 3 * h_q - 1)
    1 - (num_P - num_q) / (12 * df_j * n_eff)
}

test_that("Default cluster_fit uses Wishart (N-1) likelihood", {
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

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    # No likelihood specified: per-cluster fits default to Wishart
    result <- cluster_fit(
        fit,
        constraint = "none",
        warn = FALSE
    )
    expect_equal(attr(result, "likelihood"), "wishart")

    # Explicit likelihood = "normal" opts out of the Wishart default
    result_normal <- cluster_fit(
        fit,
        constraint = "none",
        likelihood = "normal",
        warn = FALSE
    )
    expect_equal(attr(result_normal, "likelihood"), "normal")

    valid <- !is.na(result$chisq) & !is.na(result$df) & result$df > 0 &
        !is.na(result_normal$chisq) & !is.na(result_normal$df) & result_normal$df > 0
    expect_true(any(valid))

    # Ratio should be exactly (n_j - 1) / n_j since the MLE is invariant
    # to the N vs N-1 likelihood multiplier; tolerance covers numerical
    # optimization differences
    for (i in which(valid)) {
        expect_equal(
            result$chisq[i] / result_normal$chisq[i],
            (result$n_j[i] - 1) / result$n_j[i],
            tolerance = 0.05
        )
    }
})

test_that("cluster_fit with likelihood = NULL still defaults to Wishart", {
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

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    # A bare likelihood = NULL (common when piping through an optional
    # argument) must be treated as "not specified", so the Wishart default
    # still applies rather than falling back to lavaan's default likelihood.
    result_null <- cluster_fit(
        fit,
        constraint = "none",
        likelihood = NULL,
        warn = FALSE
    )
    expect_equal(attr(result_null, "likelihood"), "wishart")

    # The NULL result should match the no-argument result (both Wishart).
    result_default <- cluster_fit(fit, constraint = "none", warn = FALSE)
    valid <- !is.na(result_null$chisq) & !is.na(result_default$chisq) &
        result_null$df > 0 & result_default$df > 0
    expect_true(any(valid))
    for (i in which(valid)) {
        expect_equal(
            result_null$chisq[i],
            result_default$chisq[i],
            tolerance = 1e-6
        )
    }
})

test_that("likelihood = 'normal' opt-out reproduces N-based output", {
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

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        likelihood = "normal",
        warn = FALSE
    )
    expect_equal(attr(result, "likelihood"), "normal")

    # The MLE does not depend on the N multiplier, so both runs share the
    # same fitted model and their chi-squares differ only by the multiplier:
    # the normal run carries the N-based (old) statistic, i.e.
    # chisq_normal = chisq_wishart * n_j / (n_j - 1).
    result_wishart <- cluster_fit(
        fit,
        constraint = "none",
        warn = FALSE
    )

    valid <- !is.na(result$chisq) & !is.na(result$df) & result$df > 0 &
        !is.na(result_wishart$chisq) & !is.na(result_wishart$df) & result_wishart$df > 0
    expect_true(any(valid))

    for (i in which(valid)) {
        expect_equal(
            result$chisq[i] / result_wishart$chisq[i],
            result$n_j[i] / (result$n_j[i] - 1),
            tolerance = 0.01
        )
    }

    # The Swain factor uses n_j (not n_j - 1) under the normal likelihood
    P <- 4
    for (i in which(valid)) {
        c_swain_expected <- hand_c_swain(result$df[i], result$n_j[i], P)
        expect_equal(result$c.swain[i], c_swain_expected, tolerance = 1e-10)
    }
})

test_that("Swain correction uses (n_j - 1) under Wishart", {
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

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        warn = FALSE
    )

    P <- 4
    valid_rows <- !is.na(result$c.swain) & !is.na(result$df) & result$df > 0
    expect_true(any(valid_rows))

    for (i in which(valid_rows)) {
        # Effective sample size is n_j - 1 under the Wishart likelihood
        c_swain_expected <- hand_c_swain(result$df[i], result$n_j[i] - 1, P)
        expect_equal(result$c.swain[i], c_swain_expected, tolerance = 1e-10)

        # Corrected chi-square relationship is preserved
        expect_equal(
            result$chisq.swain[i],
            result$chisq[i] * result$c.swain[i],
            tolerance = 1e-10
        )
    }
})

test_that("Swain correction uses n_j under normal likelihood", {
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

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        likelihood = "normal",
        warn = FALSE
    )

    P <- 4
    valid_rows <- !is.na(result$c.swain) & !is.na(result$df) & result$df > 0
    expect_true(any(valid_rows))

    for (i in which(valid_rows)) {
        # Effective sample size is n_j under the normal likelihood
        c_swain_expected <- hand_c_swain(result$df[i], result$n_j[i], P)
        expect_equal(result$c.swain[i], c_swain_expected, tolerance = 1e-10)
    }
})

test_that(".swain_correction_factor n_minus parameter", {
    P <- 4
    df_j <- 5
    n_j <- 100

    cov_moments <- P * (P + 1) / 2
    q_cov <- cov_moments - df_j
    h_q <- (sqrt(1 + 8 * q_cov) - 1) / 2
    num_P <- P * (2 * P^2 + 3 * P - 1)
    num_q <- h_q * (2 * h_q^2 + 3 * h_q - 1)

    # Old formula: full sample size n in the denominator
    c_old <- 1 - (num_P - num_q) / (12 * df_j * n_j)
    # n_minus = TRUE: effective sample size n - 1 in the denominator
    c_minus1 <- 1 - (num_P - num_q) / (12 * df_j * (n_j - 1))

    expect_equal(
        clustinvar:::.swain_correction_factor(df = df_j, n = n_j, p = P, n_minus = FALSE),
        c_old,
        tolerance = 1e-10
    )
    expect_equal(
        clustinvar:::.swain_correction_factor(df = df_j, n = n_j, p = P, n_minus = TRUE),
        c_minus1,
        tolerance = 1e-10
    )

    # A smaller effective sample size means a larger bias correction
    # (1 - c_swain), so the multiplicative factor c_swain itself is
    # smaller (further below 1) under n_minus = TRUE.
    c_n <- clustinvar:::.swain_correction_factor(df = df_j, n = n_j, p = P, n_minus = FALSE)
    c_nm1 <- clustinvar:::.swain_correction_factor(df = df_j, n = n_j, p = P, n_minus = TRUE)
    expect_lt(c_nm1, c_n)
    expect_gt(1 - c_nm1, 1 - c_n)
})

test_that("Swain RMSEA uses (n_j - 1) under Wishart", {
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

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        warn = FALSE
    )

    valid_rows <- !is.na(result$rmsea.swain) & !is.na(result$df) & result$df > 0
    expect_true(any(valid_rows))

    for (i in which(valid_rows)) {
        rmsea_expected <- sqrt(pmax(
            0,
            (result$chisq.swain[i] - result$df[i]) /
                (result$df[i] * (result$n_j[i] - 1))
        ))
        expect_equal(result$rmsea.swain[i], rmsea_expected, tolerance = 1e-10)
    }
})

test_that("Pooling works with Wishart results", {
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

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        warn = FALSE
    )

    # Pool the base (Wishart-based) chi-square column rather than the
    # Swain-corrected one
    pooled <- pool_cluster_chisq(result, use_swain = FALSE)

    # All 5 clusters are valid for this dataset/model
    expect_equal(pooled$n_clusters, 5)

    valid_rows <- !is.na(result$chisq) & !is.na(result$df)
    expect_equal(pooled$chisq, sum(result$chisq[valid_rows]), tolerance = 1e-10)
    expect_equal(pooled$df, sum(result$df[valid_rows]), tolerance = 1e-10)
})

test_that("Print method shows Wishart indicator", {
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

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        warn = FALSE
    )

    out <- capture.output(print(result))
    expect_true(any(grepl("likelihood = wishart (N-1)", out, fixed = TRUE)))

    result_normal <- cluster_fit(
        fit,
        constraint = "none",
        likelihood = "normal",
        warn = FALSE
    )

    out_normal <- capture.output(print(result_normal))
    expect_false(any(grepl("wishart", out_normal, fixed = TRUE)))
})

test_that("Wishart fit with chisq.scaled stores chisq.swain (Part A)", {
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

    fit <- cfa(model, data = demo_subset, cluster = "cluster",
               estimator = "MLR")

    # Request both chisq and chisq.scaled so both columns are present
    result <- cluster_fit(
        fit,
        constraint = "none",
        likelihood = "wishart",
        fit_measures = c("chisq", "chisq.scaled", "df", "df.scaled",
                         "pvalue", "pvalue.scaled", "rmsea"),
        warn = FALSE
    )

    # chisq.swain should now exist (stored by Part A)
    expect_true("chisq.swain" %in% names(result))

    # Verify: chisq.swain == chisq * c.swain
    expect_equal(result$chisq.swain, result$chisq * result$c.swain,
                 tolerance = 1e-10)

    # chisq.scaled.swain should also exist (from the family base)
    expect_true("chisq.scaled.swain" %in% names(result))
    expect_equal(result$chisq.scaled.swain,
                 result$chisq.scaled * result$c.swain,
                 tolerance = 1e-10)
})

test_that("pool_cluster_chisq(chisq_col='chisq') equals hand sum (Part B)", {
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

    fit <- cfa(model, data = demo_subset, cluster = "cluster",
               estimator = "MLR")

    result <- cluster_fit(
        fit,
        constraint = "none",
        likelihood = "wishart",
        fit_measures = c("chisq", "chisq.scaled", "df", "df.scaled",
                         "pvalue", "pvalue.scaled", "rmsea"),
        warn = FALSE
    )

    # Pool with chisq_col = "chisq" (unscaled Wishart omnibus)
    pooled <- pool_cluster_chisq(result, chisq_col = "chisq", use_swain = TRUE)

    # Hand computation: sum of chisq.swain across valid clusters
    valid <- !is.na(result$chisq.swain) & !is.na(result$df)
    hand_chisq <- sum(result$chisq.swain[valid])
    hand_df <- sum(result$df[valid])

    expect_equal(pooled$chisq.swain, hand_chisq, tolerance = 1e-10)
    expect_equal(pooled$df, hand_df)

    # Default pooling (auto-detect) should use the scaled family (unchanged)
    pooled_default <- pool_cluster_chisq(result)
    expect_true("chisq.scaled.swain" %in% names(pooled_default))
})
