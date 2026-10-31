test_that(".swain_correction_factor computes the hand-derived formula", {
    # Hand-computed Swain correction for known parameters
    # P = 4 variables, df = 5, n_j = 100
    P <- 4
    df_j <- 5
    n_j <- 100

    cov_moments <- P * (P + 1) / 2 # 10
    q_cov <- cov_moments - df_j # 5
    h_q <- (sqrt(1 + 8 * q_cov) - 1) / 2 # h_q = (sqrt(41) - 1) / 2

    num_term_P <- P * (2 * P^2 + 3 * P - 1) # 172
    num_term_q <- h_q * (2 * h_q^2 + 3 * h_q - 1)

    c_swain_expected <- 1 - (num_term_P - num_term_q) / (12 * df_j * n_j)

    expect_equal(
        clustinvar:::.swain_correction_factor(df_j, n_j, P),
        c_swain_expected,
        tolerance = 1e-10
    )
})

test_that(".swain_correction_factor returns NA for df <= 0", {
    expect_true(is.na(clustinvar:::.swain_correction_factor(0, 100, 4)))
    expect_true(is.na(clustinvar:::.swain_correction_factor(-1, 100, 4)))
    expect_true(is.na(clustinvar:::.swain_correction_factor(NA, 100, 4)))
})

test_that(".swain_correction_factor recycles df/n/p and is vectorized", {
    result <- clustinvar:::.swain_correction_factor(
        df = c(5, 5, 0),
        n = 100,
        p = 4
    )

    expect_length(result, 3)
    expect_true(all(!is.na(result[1:2])))
    expect_true(is.na(result[3]))
    expect_equal(result[1], result[2])
})

test_that(".swain_rmsea computes correct values with default c_hat = 1", {
    chisq_swain <- 15
    df <- 5
    n <- 100

    expected_rmsea <- sqrt(pmax(0, (chisq_swain - df) / (df * n)))

    expect_equal(
        clustinvar:::.swain_rmsea(chisq_swain, df, n),
        expected_rmsea,
        tolerance = 1e-10
    )
})

test_that(".swain_rmsea computes robust RMSEA with c_hat != 1", {
    chisq_swain <- 15
    df <- 5
    n <- 100
    c_hat <- 1.2

    # Matches lavaan's rmsea.robust: (chi2 - df * c_hat) / (df * n), where
    # chi2 is the *unscaled* (standard) chi-square and c_hat is the scaling factor.
    expected_rmsea <- sqrt(pmax(0, (chisq_swain - df * c_hat) / (df * n)))

    expect_equal(
        clustinvar:::.swain_rmsea(chisq_swain, df, n, c_hat = c_hat),
        expected_rmsea,
        tolerance = 1e-10
    )
})

test_that("chisq/df are always present and always uncorrected", {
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

    result_corrected <- cluster_fit(
        fit,
        constraint = "none",
        swain_correction = TRUE,
        warn = FALSE
    )
    result_uncorrected <- cluster_fit(
        fit,
        constraint = "none",
        swain_correction = FALSE,
        warn = FALSE
    )

    expect_true("df" %in% names(result_corrected))
    expect_true("df" %in% names(result_uncorrected))

    # df is never touched by the Swain correction
    expect_equal(result_corrected$df, result_uncorrected$df)
})

test_that("swain_correction = TRUE adds chisq.swain/pvalue.swain/c.swain", {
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

    expect_true(all(c("chisq.swain", "pvalue.swain", "c.swain") %in% names(result)))

    valid_rows <- !is.na(result$c.swain) & !is.na(result$df) & result$df > 0
    expect_true(any(valid_rows))

    # chisq.swain == chisq_uncorrected * c.swain; recover the uncorrected
    # value from an independent cluster_fit(swain_correction = FALSE) call
    result_uncorrected <- cluster_fit(
        fit,
        constraint = "none",
        swain_correction = FALSE,
        warn = FALSE
    )
    expect_equal(
        result$chisq.swain[valid_rows],
        result_uncorrected$chisq[valid_rows] * result$c.swain[valid_rows],
        tolerance = 1e-10
    )

    # pvalue.swain recomputed from the corrected chi-square
    for (i in which(valid_rows)) {
        expected_p <- pchisq(
            result$chisq.swain[i],
            df = result$df[i],
            lower.tail = FALSE
        )
        expect_equal(result$pvalue.swain[i], expected_p, tolerance = 1e-10)
    }
})

test_that("swain_correction = FALSE omits the .swain columns", {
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

    result_no_correction <- cluster_fit(
        fit,
        constraint = "none",
        swain_correction = FALSE,
        warn = FALSE
    )

    # Base columns still present, using lavaan's own names
    expect_true("chisq" %in% names(result_no_correction))
    expect_true("df" %in% names(result_no_correction))

    # No correction columns are added
    expect_false("c.swain" %in% names(result_no_correction))
    expect_false("chisq.swain" %in% names(result_no_correction))
    expect_false("pvalue.swain" %in% names(result_no_correction))
})

test_that("Swain correction with scaled (MLR) estimator", {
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
        cluster = "cluster",
        estimator = "MLR",
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        warn = FALSE
    )

    # Base columns always present (lavaan-style naming)
    expect_true(all(c("df.scaled", "chisq.scaling.factor") %in% names(result)))
    # Swain-corrected columns use dot-style suffixes
    expect_true(all(
        c("chisq.scaled.swain", "pvalue.scaled.swain", "c.swain") %in% names(result)
    ))

    valid_rows <- !is.na(result$c.swain) & !is.na(result$df.scaled) & result$df.scaled > 0
    expect_true(any(valid_rows))
})

test_that("Small-cluster results retain correction columns when fits fail", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # Create a tiny dataset where cluster sizes are minimal
    set.seed(4218)
    tiny_dat <- data.frame(
        cluster = c(rep(1, 5), rep(2, 8)),
        y1 = rnorm(13),
        y2 = rnorm(13),
        y3 = rnorm(13),
        y4 = rnorm(13)
    )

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

    result <- cluster_fit(
        fit,
        constraint = "none",
        warn = FALSE
    )

    expect_true("c.swain" %in% names(result))
})

test_that("Swain correction warns when chisq/df unavailable", {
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

    # Request fit measures that don't include chisq or chisq.scaled.
    # (Baseline-relative measures like cfi/tli now inject chisq/df, so use a
    # target-only measure here.)
    expect_warning(
        cluster_fit(
            fit,
            fit_measures = c("rmsea"),
            swain_correction = TRUE,
            warn = FALSE
        ),
        "Swain correction requested but neither 'chisq'/'df' nor 'chisq.scaled'/'df.scaled' found"
    )
})

test_that("Swain correction with metric constraint", {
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

    result_metric <- cluster_fit(
        fit,
        constraint = "loadings",
        warn = FALSE
    )

    # Should apply Swain correction by default even with metric constraint
    expect_true("c.swain" %in% names(result_metric))
    expect_true("chisq.swain" %in% names(result_metric))
})

test_that("Robust RMSEA gets a Swain correction when requested", {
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

    # Fit with MLR to enable robust RMSEA
    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster",
        estimator = "MLR"
    )

    # Request rmsea.robust along with scaled measures
    result <- cluster_fit(
        fit,
        fit_measures = c("chisq.scaled", "df.scaled", "rmsea.scaled", "rmsea.robust"),
        constraint = "none",
        warn = FALSE
    )

    # Robust RMSEA gains a separate corrected column.
    expect_true("rmsea.robust.swain" %in% names(result))
    expect_true("chisq.scaling.factor" %in% names(result))

    valid_rows <- !is.na(result$chisq.scaled.swain) & !is.na(result$df.scaled) &
        result$df.scaled > 0

    # Verify the robust RMSEA calculation. lavaan's rmsea.robust is defined
    # from the *unscaled* chi-square with c_hat multiplying df, so convert the
    # Swain-corrected scaled chi-square back to the unscaled scale first.
    for (i in which(valid_rows)) {
        c_hat <- result$chisq.scaling.factor[i]
        chi_std_corrected <- result$chisq.scaled.swain[i] * c_hat
        expected_rmsea <- sqrt(pmax(
            0,
            (chi_std_corrected - c_hat * result$df.scaled[i]) / (result$df.scaled[i] * (result$n_j[i] - 1))
        ))
        expect_equal(result$rmsea.robust.swain[i], expected_rmsea, tolerance = 1e-8)
    }
})
