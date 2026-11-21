# Independent scalar Swain formula, using the effective sample size explicitly.
wishart_hand_c_swain <- function(df, n_eff, p) {
    q <- p * (p + 1) / 2 - df
    h <- (sqrt(1 + 8 * q) - 1) / 2
    1 - (p * (2 * p^2 + 3 * p - 1) - h * (2 * h^2 + 3 * h - 1)) /
        (12 * df * n_eff)
}

test_that("cluster_fit defaults to the Wishart N-1 likelihood", {
    wishart <- test_demo_fit()
    normal <- test_demo_fit(likelihood = "normal")
    expect_identical(attr(wishart, "likelihood"), "wishart")
    expect_identical(attr(normal, "likelihood"), "normal")

    valid <- which(is.finite(wishart$chisq) & is.finite(normal$chisq) &
                       wishart$df > 0 & normal$df > 0)
    expect_gt(length(valid), 0L)
    expect_equal(normal$chisq[valid] / wishart$chisq[valid],
                 normal$n_j[valid] / (normal$n_j[valid] - 1), tolerance = .01)
})

test_that("an explicit NULL likelihood still defaults to Wishart", {
    result <- test_demo_fit(likelihood = NULL)
    default <- test_demo_fit()
    expect_identical(attr(result, "likelihood"), "wishart")
    expect_true(any(is.finite(default$chisq) & default$df > 0))
    expect_equal(result$chisq, default$chisq, tolerance = 1e-6)
})

test_that("Swain uses the likelihood-specific effective N", {
    for (likelihood in c("wishart", "normal")) {
        result <- if (likelihood == "wishart") test_demo_fit() else
            test_demo_fit(likelihood = "normal")
        valid <- which(is.finite(result$c.swain) & result$df > 0)
        expect_gt(length(valid), 0L)
        df <- result$df[valid]
        n_eff <- result$n_j[valid] - as.integer(likelihood == "wishart")
        factor <- wishart_hand_c_swain(df, n_eff, 4)
        expect_equal(result$c.swain[valid], factor, tolerance = 1e-10)
        if (likelihood == "wishart") {
            expect_equal(result$chisq.swain[valid], result$chisq[valid] * factor,
                         tolerance = 1e-10)
            expect_equal(result$rmsea.swain[valid],
                         sqrt(pmax(0, (result$chisq.swain[valid] - df) / (df * n_eff))),
                         tolerance = 1e-10)
        }
    }
})

test_that(".swain_correction_factor n_minus parameter", {
    factor <- clustinvar:::.swain_correction_factor
    c_n <- factor(df = 5, n = 100, p = 4, n_minus = FALSE)
    c_nm1 <- factor(df = 5, n = 100, p = 4, n_minus = TRUE)
    expect_equal(c_n, wishart_hand_c_swain(5, 100, 4), tolerance = 1e-10)
    expect_equal(c_nm1, wishart_hand_c_swain(5, 99, 4), tolerance = 1e-10)
    expect_lt(c_nm1, c_n)
})

test_that("Wishart fits pool base statistics and label their likelihood", {
    result <- test_demo_fit()
    pooled <- pool_cluster_chisq(result, use_swain = FALSE)
    valid <- !is.na(result$chisq) & !is.na(result$df)
    expect_equal(pooled$n_clusters, sum(valid))
    expect_equal(pooled$chisq, sum(result$chisq[valid]), tolerance = 1e-10)
    expect_equal(pooled$df, sum(result$df[valid]), tolerance = 1e-10)

    expect_output(print(result), "likelihood = wishart (N-1)", fixed = TRUE)
    normal <- test_demo_fit(likelihood = "normal")
    expect_false(any(grepl("wishart", capture.output(print(normal)), fixed = TRUE)))
})

test_that("robust Wishart stores and pools both Swain statistic families", {
    result <- test_demo_fit(
        likelihood = "wishart",
        fit_measures = c("chisq", "chisq.scaled", "df", "df.scaled",
                         "pvalue", "pvalue.scaled", "rmsea"),
        control = test_demo_control,
        reference_options = list(estimator = "MLR")
    )
    expect_true(all(c("chisq.swain", "chisq.scaled.swain") %in% names(result)))
    expect_true(any(is.finite(result$chisq.swain)))
    expect_equal(result$chisq.swain, result$chisq * result$c.swain,
                 tolerance = 1e-10)
    expect_equal(result$chisq.scaled.swain, result$chisq.scaled * result$c.swain,
                 tolerance = 1e-10)
    expect_equal(result$pvalue.scaled.swain,
                 pchisq(result$chisq.scaled.swain, result$df.scaled,
                        lower.tail = FALSE),
                 tolerance = 1e-10)

    pooled <- pool_cluster_chisq(result, chisq_col = "chisq", use_swain = TRUE)
    valid <- !is.na(result$chisq.swain) & !is.na(result$df)
    expect_equal(pooled$chisq.swain, sum(result$chisq.swain[valid]), tolerance = 1e-10)
    expect_equal(pooled$df, sum(result$df[valid]))
    expect_true("chisq.scaled.swain" %in% names(pool_cluster_chisq(result)))
})
