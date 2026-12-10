test_that("Yuan-corrected columns pool by summing corrected statistics", {
    rows <- data.frame(
        cluster = c("a", "b"),
        n_j = c(100, 200),
        chisq = c(10, 20),
        df = c(5, 5),
        pvalue = c(0.1, 0.2),
        rmsea = c(0.05, 0.06),
        chisq.yuan = c(9, 18),
        admissible = c(TRUE, TRUE),
        stringsAsFactors = FALSE
    )
    pooled <- pool_cluster_chisq(rows, chisq_col = "chisq.yuan",
                               use_swain = FALSE)

    expect_equal(pooled$n_clusters, 2L)
    expect_equal(pooled$chisq.yuan, 27)
    expect_equal(pooled$df, 10)
    expect_equal(pooled$p.value, pchisq(27, 10, lower.tail = FALSE),
                 tolerance = 1e-12)
    expect_equal(pooled$rmsea, sqrt(2 * (27 - 10) / (10 * 298)),
                 tolerance = 1e-12)
    expect_identical(attr(pooled, "chisq_source"), "chisq.yuan")
})

test_that("Bartlett-corrected columns pool the same way", {
    rows <- data.frame(
        cluster = c("a", "b"),
        n_j = c(100, 200),
        chisq = c(10, 20),
        df = c(5, 5),
        chisq.bartlett = c(8, 16),
        admissible = c(TRUE, TRUE),
        stringsAsFactors = FALSE
    )
    pooled <- pool_cluster_chisq(rows, chisq_col = "chisq.bartlett",
                               use_swain = FALSE)
    expect_equal(pooled$chisq.bartlett, 24)
    expect_identical(attr(pooled, "chisq_source"), "chisq.bartlett")
})

test_that("scaled Yuan columns use the scaled df column", {
    rows <- data.frame(
        cluster = c("a", "b"),
        n_j = c(100, 200),
        chisq = c(10, 20),
        df = c(5, 5),
        chisq.scaled = c(8, 16),
        df.scaled = c(4, 4),
        chisq.scaled.yuan = c(7, 14),
        admissible = c(TRUE, TRUE),
        stringsAsFactors = FALSE
    )
    pooled <- pool_cluster_chisq(rows, chisq_col = "chisq.scaled.yuan",
                               use_swain = FALSE)
    expect_equal(pooled$chisq.scaled.yuan, 21)
    expect_equal(pooled$df, 8)
})

test_that("use_swain is rejected for an already-corrected column", {
    rows <- data.frame(
        cluster = c("a", "b"), n_j = c(100, 200),
        chisq = c(10, 20), df = c(5, 5),
        chisq.yuan = c(9, 18),
        stringsAsFactors = FALSE
    )
    expect_error(
        pool_cluster_chisq(rows, chisq_col = "chisq.yuan", use_swain = TRUE),
        "already selects a"
    )
})

test_that("a missing corrected column errors rather than falling back", {
    rows <- data.frame(
        cluster = c("a", "b"), n_j = c(100, 200),
        chisq = c(10, 20), df = c(5, 5),
        stringsAsFactors = FALSE
    )
    expect_error(
        pool_cluster_chisq(rows, chisq_col = "chisq.yuan", use_swain = FALSE),
        "chi-square/df columns not found"
    )
})

test_that("Yuan pooling reports invalid corrections instead of filling them", {
    rows <- data.frame(
        cluster = c("a", "b", "c"), n_j = c(100, 200, 300),
        chisq = c(10, 20, 30), df = c(5, 5, 5),
        chisq.yuan = c(9, NA, 27),
        admissible = c(TRUE, TRUE, TRUE),
        stringsAsFactors = FALSE
    )
    expect_warning(
        pooled <- pool_cluster_chisq(rows, chisq_col = "chisq.yuan",
                                    use_swain = FALSE),
        "remaining 2 cluster"
    )
    expect_equal(pooled$chisq.yuan, 36)
    expect_equal(attr(pooled, "yuan_omitted")$ids, "b")
    expect_equal(attr(pooled, "included_clusters"), c("a", "c"))
})

test_that("Yuan-corrected pooling supports an RMSEA interval", {
    result <- test_tiny_cluster_fit()
    corrected <- clustinvar:::.with_yuan_correction(result, k = 1)
    pooled <- pool_cluster_chisq(corrected, chisq_col = "chisq.yuan",
                                use_swain = FALSE, rmsea_ci = TRUE)
    expect_true(all(c("rmsea.ci.lower", "rmsea.ci.upper") %in% names(pooled)))
    expect_true(is.finite(pooled$rmsea.ci.lower))
    expect_true(is.finite(pooled$rmsea.ci.upper))
    expect_lte(pooled$rmsea.ci.lower, pooled$rmsea)
    expect_gte(pooled$rmsea.ci.upper, pooled$rmsea)
})
