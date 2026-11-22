test_that(".swain_correction_factor computes the hand-derived formula", {
    # P = 4, df = 5, n_j = 100 implies 5 fitted covariance coordinates.
    h <- (sqrt(41) - 1) / 2
    expected <- 1 - (172 - h * (2 * h^2 + 3 * h - 1)) / (12 * 5 * 100)
    expect_equal(clustinvar:::.swain_correction_factor(5, 100, 4),
                 expected, tolerance = 1e-10)
})

test_that(".swain_correction_factor returns NA for nonpositive or missing df", {
    expect_true(is.na(clustinvar:::.swain_correction_factor(0, 100, 4)))
    expect_true(is.na(clustinvar:::.swain_correction_factor(-1, 100, 4)))
    expect_true(is.na(clustinvar:::.swain_correction_factor(NA, 100, 4)))
})

test_that(".swain_correction_factor recycles df/n/p and is vectorized", {
    result <- clustinvar:::.swain_correction_factor(df = c(5, 5, 0), n = 100, p = 4)
    expect_length(result, 3)
    expect_true(all(!is.na(result[1:2])))
    expect_true(is.na(result[3]))
    expect_equal(result[1], result[2])
})

test_that(".swain_rmsea uses the unscaled statistic and c_hat multiplying df", {
    rmsea <- clustinvar:::.swain_rmsea
    expect_equal(rmsea(15, 5, 100), sqrt((15 - 5) / 500), tolerance = 1e-10)
    expect_equal(rmsea(15, 5, 100, c_hat = 1.2),
                 sqrt((15 - 5 * 1.2) / 500), tolerance = 1e-10)
})

test_that("Swain correction with scaled (MLR) estimator", {
    result <- test_demo_fit(reference_options = list(estimator = "MLR"))
    expect_true(all(c("df.scaled", "chisq.scaling.factor", "chisq.scaled.swain",
                      "pvalue.scaled.swain", "c.swain") %in% names(result)))
    expect_true(any(!is.na(result$c.swain) & result$df.scaled > 0, na.rm = TRUE))
})

test_that("Small-cluster results retain correction columns when fits fail", {
    result <- test_tiny_cluster_fit()
    failed <- which(result$n_j <= 4)
    expect_gt(length(failed), 0L)
    expect_true(all(is.na(result$chisq[failed])))
    expect_true("c.swain" %in% names(result))
    expect_true(all(is.na(result$c.swain[failed])))
})

test_that("Swain correction warns when chisq/df unavailable", {
    fit <- test_demo_reference()
    # Baseline-relative measures inject chisq/df, so request RMSEA alone.
    expect_warning(
        cluster_fit(fit, fit_measures = "rmsea", swain_correction = TRUE, warn = FALSE),
        "Swain correction requested but neither 'chisq'/'df' nor 'chisq.scaled'/'df.scaled' found"
    )
})

test_that("Swain correction with metric constraint", {
    result <- test_demo_fit(constraint = "loadings")
    expect_true(all(c("c.swain", "chisq.swain") %in% names(result)))
})

test_that("Robust RMSEA gets a Swain correction when requested", {
    result <- test_demo_fit(
        fit_measures = c("chisq.scaled", "df.scaled", "rmsea.scaled", "rmsea.robust"),
        control = test_demo_control,
        reference_options = list(estimator = "MLR")
    )
    expect_true(all(c("rmsea.robust.swain", "chisq.scaling.factor") %in% names(result)))
    valid <- which(!is.na(result$chisq.scaled.swain) & result$df.scaled > 0)
    expect_gt(length(valid), 0L)

    # Return the Swain-corrected scaled chi-square to the unscaled scale.
    c_hat <- result$chisq.scaling.factor[valid]
    df <- result$df.scaled[valid]
    chi_std_corrected <- result$chisq.scaled.swain[valid] * c_hat
    expected <- sqrt(pmax(0, (chi_std_corrected - c_hat * df) /
                              (df * (result$n_j[valid] - 1))))
    expect_equal(result$rmsea.robust.swain[valid], expected, tolerance = 1e-8)
})
