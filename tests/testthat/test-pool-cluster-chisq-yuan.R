test_that("pooling rejects retired Yuan columns and indices rather than mapping them", {
    x <- data.frame(chisq = 8, df = 3)
    for (name in c("chisq.yuan", "chisq.scaled.yuan", "chisq.sb.fiml.yuan")) {
        expect_error(pool_cluster_chisq(x, use_swain = FALSE, chisq_col = name),
                     paste0("Use ", name, "2005"), fixed = TRUE)
    }
    for (name in c("cfi.yuan", "tli.yuan")) {
        expect_error(pool_cluster_chisq(x, use_swain = FALSE, fit_indices = name),
                     paste0("Use ", name, "2005"), fixed = TRUE)
    }
    pooled <- structure(data.frame(cfi.yuan2005 = 0.5),
                        class = c("cluster_fit_pooled", "data.frame"))
    expect_error(pooled$cfi.yuan, "Use cfi.yuan2005", fixed = TRUE)
    expect_equal(pooled$cfi.yuan2005, 0.5)
})

test_that("Yuan 2005-corrected columns pool by summing corrected statistics", {
    rows <- data.frame(
        cluster = c("a", "b"),
        n_j = c(100, 200),
        chisq = c(10, 20),
        df = c(5, 5),
        pvalue = c(0.1, 0.2),
        rmsea = c(0.05, 0.06),
        chisq.yuan2005 = c(9, 18),
        admissible = c(TRUE, TRUE),
        stringsAsFactors = FALSE
    )
    pooled <- pool_cluster_chisq(rows, chisq_col = "chisq.yuan2005",
                               use_swain = FALSE)

    expect_equal(pooled$n_clusters, 2L)
    expect_equal(pooled$chisq.yuan2005, 27)
    expect_equal(pooled$df, 10)
    expect_equal(pooled$p.value, pchisq(27, 10, lower.tail = FALSE),
                 tolerance = 1e-12)
    expect_equal(pooled$rmsea, sqrt(2 * (27 - 10) / (10 * 298)),
                 tolerance = 1e-12)
    expect_identical(attr(pooled, "chisq_source"), "chisq.yuan2005")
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

test_that("scaled Yuan 2005 columns use the scaled df column and scaling factor", {
    rows <- data.frame(
        cluster = c("a", "b"),
        n_j = c(100, 200),
        chisq = c(10, 20),
        df = c(5, 5),
        chisq.scaled = c(8, 16),
        df.scaled = c(4, 4),
        chisq.scaling.factor = c(0.9, 0.8),
        chisq.scaled.yuan2005 = c(7, 14),
        admissible = c(TRUE, TRUE),
        stringsAsFactors = FALSE
    )
    pooled <- pool_cluster_chisq(rows, chisq_col = "chisq.scaled.yuan2005",
                               use_swain = FALSE)
    # Same df-weighted legacy rescaling as the raw scaled arm:
    # (7 * 0.9 + 14 * 0.8) / ((0.9 * 4 + 0.8 * 4) / 8).
    expect_equal(pooled$chisq.scaled.yuan2005, 17.5 / 0.85)
    expect_equal(pooled$df, 8)
    expect_equal(pooled$scaling.factor, 0.85)
})

test_that("use_swain is rejected for an already-corrected column", {
    rows <- data.frame(
        cluster = c("a", "b"), n_j = c(100, 200),
        chisq = c(10, 20), df = c(5, 5),
        chisq.yuan2005 = c(9, 18),
        stringsAsFactors = FALSE
    )
    expect_error(
        pool_cluster_chisq(rows, chisq_col = "chisq.yuan2005", use_swain = TRUE),
        "already selects a"
    )
})

test_that("invalid chisq_col values are rejected before suffix parsing", {
    rows <- data.frame(
        cluster = c("a", "b"), n_j = c(100, 200),
        chisq = c(10, 20), df = c(5, 5),
        stringsAsFactors = FALSE
    )
    for (bad in list(NA_character_, character(0), c("chisq", "chisq.yuan2005"))) {
        expect_error(
            pool_cluster_chisq(rows, chisq_col = bad, use_swain = FALSE),
            "Invalid chisq_col"
        )
    }
})

test_that("a missing corrected column errors rather than falling back", {
    rows <- data.frame(
        cluster = c("a", "b"), n_j = c(100, 200),
        chisq = c(10, 20), df = c(5, 5),
        stringsAsFactors = FALSE
    )
    expect_error(
        pool_cluster_chisq(rows, chisq_col = "chisq.yuan2005", use_swain = FALSE),
        "chi-square/df columns not found"
    )
})

test_that("Yuan 2005 pooling reports invalid corrections instead of filling them", {
    rows <- data.frame(
        cluster = c("a", "b", "c"), n_j = c(100, 200, 300),
        chisq = c(10, 20, 30), df = c(5, 5, 5),
        chisq.yuan2005 = c(9, NA, 27),
        admissible = c(TRUE, TRUE, TRUE),
        stringsAsFactors = FALSE
    )
    expect_warning(
        pooled <- pool_cluster_chisq(rows, chisq_col = "chisq.yuan2005",
                                    use_swain = FALSE),
        "remaining 2 cluster"
    )
    expect_equal(pooled$chisq.yuan2005, 36)
    expect_equal(attr(pooled, "yuan2005_omitted")$ids, "b")
    expect_equal(attr(pooled, "included_clusters"), c("a", "c"))
})

test_that("Yuan 2005 pooling prints omitted contributors from a cluster_fit", {
    result <- test_demo_fit(swain_correction = TRUE)
    corrected <- clustinvar:::.with_yuan2005_correction(result, k = 1)
    corrected$chisq.yuan2005[2] <- NA_real_
    pooled <- pool_cluster_chisq(corrected, chisq_col = "chisq.yuan2005",
                                use_swain = FALSE)
    expect_equal(attr(pooled, "yuan2005_omitted")$n, 1L)
    expect_output(print(pooled), "Yuan 2005-corrected pooling omitted 1 cluster")
})

test_that("Yuan 2005-corrected pooling supports an RMSEA interval", {
    result <- test_tiny_cluster_fit(swain_correction = TRUE)
    corrected <- clustinvar:::.with_yuan2005_correction(result, k = 1)
    pooled <- pool_cluster_chisq(corrected, chisq_col = "chisq.yuan2005",
                                use_swain = FALSE, rmsea_ci = TRUE)
    expect_true(all(c("rmsea.ci.lower", "rmsea.ci.upper") %in% names(pooled)))
    expect_true(is.finite(pooled$rmsea.ci.lower))
    expect_true(is.finite(pooled$rmsea.ci.upper))
    expect_lte(pooled$rmsea.ci.lower, pooled$rmsea)
    expect_gte(pooled$rmsea.ci.upper, pooled$rmsea)
})

test_that("pooled CFI/TLI are withheld for Yuan 2005-corrected statistics", {
    result <- test_demo_fit(
        swain_correction = TRUE,
        fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi")
    )
    corrected <- clustinvar:::.with_yuan2005_correction(result, k = 1)
    pooled <- pool_cluster_chisq(corrected, chisq_col = "chisq.yuan2005",
                                use_swain = FALSE, fit_indices = c("cfi", "tli"))
    expect_true(is.na(pooled$cfi))
    expect_true(is.na(pooled$tli))
    notes <- attr(pooled, "fit_index_notes")
    expect_match(notes[["cfi"]], "not supported for yuan2005-corrected")
    expect_match(notes[["tli"]], "not supported for yuan2005-corrected")
})

test_that("Yuan 2005-corrected pooling withholds an interval for constrained fits", {
    result <- test_demo_fit(constraint = "loadings", swain_correction = TRUE)
    corrected <- clustinvar:::.with_yuan2005_correction(result, k = 1)
    pooled <- pool_cluster_chisq(corrected, chisq_col = "chisq.yuan2005",
                                use_swain = FALSE, rmsea_ci = TRUE)
    expect_true(is.na(pooled$rmsea.ci.lower))
    expect_true(is.na(pooled$rmsea.ci.upper))
    expect_match(attr(pooled, "rmsea_ci_note"),
                 "configural fit with n_constrained = 0")
})
test_that("scaled Yuan 2015 pools matched robust indices and honors exclusions", {
    d <- lavaan::HolzingerSwineford1939
    fit <- function(estimator) suppressWarnings(cluster_fit(
        d, "school", "f =~ x1+x2+x3+x4", estimator = estimator,
        likelihood = "normal", small_sample_correction = "yuan", warn = FALSE,
        fit_measures = c("rmsea.scaled", "rmsea.robust", "chisq.scaled", "cfi.robust")))
    x <- fit("MLR")
    indices <- paste0(c("rmsea", "cfi", "tli"), ".robust.yuan2015")
    pool <- function(x, ...) pool_cluster_chisq(x, use_swain = FALSE,
        chisq_col = "chisq.scaled.yuan2015", fit_indices = indices, ...)
    p <- pool(x, rmsea_ci = TRUE)
    df <- x$df.scaled
    scale <- x$chisq.scaling.factor
    expect_equal(p$chisq.scaled.yuan2015, sum(x$chisq.scaled.yuan2015 * scale) /
        stats::weighted.mean(scale, df))
    A <- sum(x$chisq.scaled.yuan2015 * scale - scale * df)
    A0 <- sum(x$baseline.chisq - x$baseline.chisq.scaling.factor * x$baseline.df)
    expect_equal(p$rmsea.robust.yuan2015, sqrt(nrow(x) * max(A, 0) / (sum(df) * sum(x$n_j))))
    expect_equal(p$cfi.robust.yuan2015, 1 - max(A, 0) / max(A, A0, 0))
    expect_equal(p$tli.robust.yuan2015, 1 - (A / sum(df)) / (A0 / sum(x$baseline.df)))
    expect_true(is.na(p$rmsea.ci.upper))
    expect_match(attr(p, "p_value_note"), "heuristic")
    for (est in c("MLMV", "MLMVS")) {
        expect_error(pool(fit(est)), "Scaled pooling is not supported")
    }
    # Filtering uses the selected family, never a row-wise fallback.
    x$pvalue.scaled.yuan2015 <- c(NA, 0.9)
    x$pvalue.yuan2015 <- c(0.9, 0.1)
    x$rmsea.scaled.yuan2015 <- c(NA, 0.01)
    x$rmsea.robust.yuan2015 <- c(0, 0.2)
    expect_identical(filter_clusters(x, p_cutoff = 0.5, verbose = FALSE)$cluster, x$cluster[2])
    expect_identical(filter_clusters(x, rmsea_cutoff = 0.05, verbose = FALSE)$cluster, x$cluster[2])
})

test_that("a verified saturated Yuan 2015 fit is undefined locally but pools as zero", {
    x <- suppressWarnings(cluster_fit(lavaan::HolzingerSwineford1939,
        "school", "f =~ x1+x2+x3", small_sample_correction = "yuan", warn = FALSE))
    expect_true(all(is.na(x$chisq.yuan2015)))
    p <- pool_cluster_chisq(x, chisq_col = "chisq.yuan2015", use_swain = FALSE)
    expect_equal(p$chisq.yuan2015, 0)
    expect_equal(p$df, 0)
    expect_identical(attr(p, "yuan2015_saturated_clusters"), as.character(x$cluster))
    expect_equal(p$n_clusters, nrow(x))
})
