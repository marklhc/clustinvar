test_that(".yuan2005_correction_factor computes the hand-derived formula", {
    # Herzog and Boomsma (2009, Equation 10): 1 - (2k + 2p + 7) / (6n).
    expect_equal(
        clustinvar:::.yuan2005_correction_factor(240, 200, 24, 4),
        1 - (2 * 4 + 2 * 24 + 7) / (6 * 200),
        tolerance = 1e-10
    )
})

test_that(".bartlett_correction_factor computes the hand-derived formula", {
    # Herzog and Boomsma (2009, Equation 7): 1 - (4k + 2p + 5) / (6n).
    expect_equal(
        clustinvar:::.bartlett_correction_factor(240, 200, 24, 4),
        1 - (4 * 4 + 2 * 24 + 5) / (6 * 200),
        tolerance = 1e-10
    )
})

test_that("Yuan 2005 and Bartlett coincide when k = 1", {
    expect_equal(
        clustinvar:::.yuan2005_correction_factor(5, 100, 4, 1),
        clustinvar:::.bartlett_correction_factor(5, 100, 4, 1),
        tolerance = 1e-12
    )
})

test_that("Yuan 2005 is less corrective than Bartlett but is not ordered against Swain", {
    p <- 8
    d <- 22
    n <- 20
    k <- 2
    bartlett <- clustinvar:::.bartlett_correction_factor(d, n, p, k)
    yuan2005 <- clustinvar:::.yuan2005_correction_factor(d, n, p, k)
    swain <- clustinvar:::.swain_correction_factor(d, n, p)

    expect_lt(bartlett, yuan2005)
    expect_lt(yuan2005, swain)
    expect_lt(swain, 1)

    expect_lt(.swain_correction_factor(1, 100, 25),
              .yuan2005_correction_factor(1, 100, 25, 2))
})

test_that("Swain matches the Herzog and Boomsma worked example", {
    # Their application has p = 25, d = 265, N = 54 (n = 53) and reports 0.819.
    expect_equal(clustinvar:::.swain_correction_factor(265, 53, 25),
                 0.819, tolerance = 1e-3)
})

test_that("Yuan 2005 correction factor respects n_minus", {
    expect_equal(
        clustinvar:::.yuan2005_correction_factor(5, 100, 4, 1, n_minus = TRUE),
        1 - (2 + 8 + 7) / (6 * 99),
        tolerance = 1e-12
    )
})

test_that("Yuan 2005 correction factor returns NA for invalid inputs", {
    expect_true(is.na(clustinvar:::.yuan2005_correction_factor(0, 100, 4, 1)))
    expect_true(is.na(clustinvar:::.yuan2005_correction_factor(-1, 100, 4, 1)))
    expect_true(is.na(clustinvar:::.yuan2005_correction_factor(NA, 100, 4, 1)))
    expect_true(is.na(clustinvar:::.yuan2005_correction_factor(11, 100, 4, 1)))
    expect_true(is.na(clustinvar:::.yuan2005_correction_factor(5, 0, 4, 1)))
    expect_true(is.na(clustinvar:::.yuan2005_correction_factor(5, 100, 4, NA)))
    expect_true(is.na(clustinvar:::.yuan2005_correction_factor(5, 100, 4, -1)))
})

test_that("Yuan 2005 correction factor recycles and is vectorized", {
    result <- clustinvar:::.yuan2005_correction_factor(
        df = c(5, 5, 0), n = 100, p = 4, k = 1
    )
    expect_length(result, 3)
    expect_true(all(!is.na(result[1:2])))
    expect_true(is.na(result[3]))
    expect_equal(result[1], result[2])
})

test_that(".apply_yuan2005_correction adds the expected columns", {
    results <- data.frame(
        cluster = c("a", "b"),
        n_j = c(100, 200),
        chisq = c(10, 20),
        df = c(5, 5),
        pvalue = c(0.1, 0.2),
        rmsea = c(0.05, 0.06),
        admissible = c(TRUE, TRUE),
        note = c("", ""),
        admissibility_note = c("", ""),
        stringsAsFactors = FALSE
    )
    family <- list(chisq = "chisq", df = "df", pvalue = "pvalue",
                   rmsea = "rmsea")
    out <- clustinvar:::.apply_yuan2005_correction(results, family, P = 4, k = 1)

    expect_true(all(c("chisq.yuan2005", "pvalue.yuan2005", "rmsea.yuan2005", "c.yuan2005") %in%
                      names(out)))
    expect_equal(out$chisq.yuan2005, out$chisq * out$c.yuan2005, tolerance = 1e-12)
    expect_equal(out$pvalue.yuan2005,
                 pchisq(out$chisq.yuan2005, out$df, lower.tail = FALSE),
                 tolerance = 1e-12)
    expect_equal(out$rmsea.yuan2005,
                 sqrt(pmax(0, (out$chisq.yuan2005 - out$df) / (out$df * out$n_j))),
                 tolerance = 1e-12)
    # Base columns are unchanged.
    expect_equal(out$chisq, results$chisq)
    expect_equal(out$pvalue, results$pvalue)
    expect_equal(out$rmsea, results$rmsea)
})

test_that(".with_yuan2005_correction works on a retained cluster_fit", {
    result <- test_demo_fit(swain_correction = TRUE)
    out <- clustinvar:::.with_yuan2005_correction(result, k = 1)

    expect_true(all(c("chisq.yuan2005", "pvalue.yuan2005", "rmsea.yuan2005", "c.yuan2005") %in%
                      names(out)))
    expect_true(isTRUE(attr(out, "yuan2005_correction")))
    expect_equal(out$chisq.yuan2005, out$chisq * out$c.yuan2005, tolerance = 1e-12)

    # The Demo model has one latent variable, so Yuan 2005 equals Bartlett.
    valid <- which(!is.na(out$c.yuan2005))
    expect_gt(length(valid), 0L)
    expected_bartlett <- clustinvar:::.bartlett_correction_factor(
        out$df[valid], out$n_j[valid], attr(out, "P"), 1, n_minus = TRUE
    )
    expect_equal(out$c.yuan2005[valid], expected_bartlett, tolerance = 1e-12)
})

test_that(".with_yuan2005_correction requires a cluster_fit", {
    expect_error(
        clustinvar:::.with_yuan2005_correction(data.frame(chisq = 1), k = 1),
        "cluster_fit"
    )
})

test_that(".apply_yuan2005_correction uses each row's own n_j", {
    rows <- data.frame(
        cluster = c("a", "b"), n_j = c(20, 200),
        chisq = c(10, 20), df = c(5, 5),
        pvalue = c(0.1, 0.001), rmsea = c(0.1, 0.2),
        admissible = c(TRUE, TRUE), stringsAsFactors = FALSE
    )
    family <- list(chisq = "chisq", df = "df", pvalue = "pvalue",
                   rmsea = "rmsea", rmsea.robust = NULL,
                   scaling.factor = NULL)
    out <- clustinvar:::.apply_yuan2005_correction(
        rows, family, P = 4, k = 2, n_minus = FALSE
    )
    expected <- clustinvar:::.yuan2005_correction_factor(c(5, 5), c(20, 200), 4, 2)
    expect_equal(out$c.yuan2005, expected)
    expect_equal(out$chisq.yuan2005, rows$chisq * expected)
})

test_that("nonfinite inputs and nonpositive factors yield NA corrections", {
    rows <- data.frame(
        cluster = c("a", "b", "c", "d"), n_j = c(0, -1, NA, 100),
        chisq = c(10, 20, 30, Inf), df = c(5, 5, 5, 5),
        pvalue = c(0.1, 0.1, 0.1, 0.1), rmsea = c(0.1, 0.1, 0.1, 0.1),
        admissible = c(TRUE, TRUE, TRUE, TRUE), stringsAsFactors = FALSE
    )
    family <- list(chisq = "chisq", df = "df", pvalue = "pvalue",
                   rmsea = "rmsea", rmsea.robust = NULL,
                   scaling.factor = NULL)
    out <- clustinvar:::.apply_yuan2005_correction(
        rows, family, P = 4, k = 2, n_minus = FALSE
    )
    expect_true(all(is.na(out$c.yuan2005[1:3])))
    expect_true(is.finite(out$c.yuan2005[4]))
    expect_true(all(is.na(out$chisq.yuan2005[1:3])))
})

test_that("partial Bartlett omissions are reported, not filled", {
    rows <- data.frame(
        cluster = c("a", "b", "c"), n_j = c(100, 200, 300),
        chisq = c(10, 20, 30), df = c(5, 5, 5),
        pvalue = c(0.1, 0.1, 0.1), rmsea = c(0.1, 0.1, 0.1),
        admissible = c(TRUE, TRUE, TRUE), stringsAsFactors = FALSE
    )
    family <- list(chisq = "chisq", df = "df", pvalue = "pvalue",
                   rmsea = "rmsea", rmsea.robust = NULL,
                   scaling.factor = NULL)
    out <- clustinvar:::.apply_bartlett_correction(rows, family, P = 4, k = 2)
    expect_true(all(is.finite(out$c.bartlett)))
    expect_equal(out$chisq.bartlett, rows$chisq * out$c.bartlett)

    out$chisq.bartlett[2] <- NA_real_
    expect_warning(
        pooled <- pool_cluster_chisq(
            out, chisq_col = "chisq.bartlett", use_swain = FALSE
        ),
        "remaining 2 cluster"
    )
    expect_equal(pooled$chisq.bartlett, sum(out$chisq.bartlett, na.rm = TRUE))
})
