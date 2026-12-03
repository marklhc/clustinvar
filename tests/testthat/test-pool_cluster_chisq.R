test_that("pool_cluster_chisq handles unscaled chi-square correctly", {
    # Create a small synthetic data frame for pooling
    cluster_results <- data.frame(
        cluster = c(1, 2, 3),
        n_j = c(50, 60, 40),
        chisq = c(10.5, 12.3, 8.7),
        df = c(5, 5, 5),
        note = c("", "", "")
    )

    result <- pool_cluster_chisq(cluster_results)
    expect_s3_class(result, "data.frame")

    # Expected: chi-square = 10.5 + 12.3 + 8.7 = 31.5
    # df = 5 + 5 + 5 = 15
    expect_equal(result$n_clusters, 3)
    expect_equal(result$chisq, 31.5)
    expect_equal(result$df, 15)
    expect_true(is.na(result$scaling.factor))

    # Verify p-value calculation (full precision, not rounded)
    expected_p <- pchisq(31.5, df = 15, lower.tail = FALSE)
    expect_equal(result$p.value, expected_p, tolerance = 1e-10)
})

test_that("pool_cluster_chisq selects cluster IDs exactly and once", {
    dat <- data.frame(cluster = c(2, 1, 3), n_j = c(20, 10, 30),
                      chisq = c(2, 1, 3), df = c(1, 1, 1))
    result <- pool_cluster_chisq(dat, clusters = c("3", 2, 3))
    expect_equal(result$n_clusters, 2L)
    expect_equal(result$chisq, 5)
    expect_equal(result$n_total, 50)
    expect_error(pool_cluster_chisq(dat, clusters = "02"), "Unknown cluster ID")
    expect_error(pool_cluster_chisq(dat, clusters = NA), "clusters.*character/numeric")
    expect_error(pool_cluster_chisq(dat, clusters = TRUE), "clusters.*character/numeric")
    expect_error(pool_cluster_chisq(dat, clusters = character()), "No valid clusters")
})

test_that("cluster_fit pooling aligns selected metadata and warns for constraints", {
    x <- structure(
        data.frame(cluster = c(1L, 2L, 3L), n_j = c(20, 20, 20),
                   chisq = c(4, 5, 6), df = c(3, 3, 3)),
        class = c("cluster_fit", "data.frame"), n_constrained = 1L,
        constraint = "loadings"
    )
    attr(x, "lavaan_fits") <- stats::setNames(list(NULL, NULL, NULL), c("1", "2", "3"))
    attr(x, "provenance") <- stats::setNames(list(list(a = 1), list(a = 2), list(a = 3)),
                                             c("1", "2", "3"))
    expect_warning(out <- pool_cluster_chisq(x, clusters = c("3", "1"), use_swain = FALSE),
                   "reference was not refitted")
    expect_equal(out$n_clusters, 2L)
    expect_equal(out$df, 5)
    expect_equal(attr(out, "n_constrained"), 1L)
    expect_equal(names(attr(.select_cluster_rows(x, c("3", "1")), "lavaan_fits")),
                 c("1", "3"))
    expect_equal(names(attr(.select_cluster_rows(x, c("3", "1")), "provenance")),
                 c("1", "3"))
})

test_that("cluster_lrt pooling accepts explicit cluster IDs", {
    x <- structure(
        data.frame(cluster = c("a", "b", "c"), n_j = c(10, 20, 30),
                   chisq.diff = c(1, 2, 3), df.diff = c(1, 1, 1)),
        class = c("cluster_lrt", "data.frame")
    )
    out <- pool_cluster_chisq(x, clusters = c("c", "a"))
    expect_equal(out$n_clusters, 2L)
    expect_equal(out$chisq.diff.pooled, 4)
    expect_equal(out$df, 2)
})

test_that("constrained cluster_lrt pooling warns and adjusts selected df", {
    x <- structure(
        data.frame(cluster = c("a", "b", "c"), n_j = c(10, 20, 30),
                   chisq.diff = c(1, 2, 3), df.diff = c(2, 2, 2)),
        class = c("cluster_lrt", "data.frame"), n_constrained = 2L
    )
    expect_warning(out <- pool_cluster_chisq(x, clusters = c("a", "c")),
                   "reference was not refitted")
    expect_equal(out$n_clusters, 2L)
    expect_equal(out$chisq.diff.pooled, 4)
    expect_equal(out$df, 2)
    expect_equal(attr(out, "n_constrained"), 2L)
})

test_that("selection aligns unnamed provenance and then drops invalid statistics", {
    x <- structure(
        data.frame(cluster = c(3L, 1L, 2L), n_j = c(30, 10, 20),
                   chisq = c(3, 1, NA_real_), df = c(2, 2, 2)),
        class = c("cluster_fit", "data.frame"), n_constrained = 0L,
        constraint = "none"
    )
    attr(x, "provenance") <- list(list(id = "three"), list(id = "one"),
                                   list(id = "two"))
    attr(x, "likelihood") <- "normal"
    selected <- .select_cluster_rows(x, c(2, 3))
    expect_equal(selected$cluster, c(3L, 2L))
    expect_equal(attr(selected, "constraint"), "none")
    expect_equal(attr(selected, "likelihood"), "normal")
    expect_equal(vapply(attr(selected, "provenance"), `[[`, character(1), "id"),
                 c("three", "two"))

    pooled <- pool_cluster_chisq(x, clusters = c(2, 3), use_swain = FALSE)
    expect_equal(pooled$n_clusters, 1L)
    expect_equal(pooled$chisq, 3)
    expect_equal(pooled$n_total, 30)
})

test_that("pool_cluster_chisq handles scaled chi-square correctly", {
    # Create synthetic data with scaling factors
    cluster_results <- data.frame(
        cluster = c(1, 2),
        n_j = c(50, 60),
        chisq.scaled = c(12.0, 14.0),
        df.scaled = c(5, 5),
        chisq.scaling.factor = c(1.2, 1.3)
    )

    result <- pool_cluster_chisq(cluster_results)

    # Step 1: Back-calculate unadjusted chi-square
    # Cluster 1: 12.0 * 1.2 = 14.4
    # Cluster 2: 14.0 * 1.3 = 18.2
    # Total unadj = 32.6

    # Step 2: Global scaling factor = mean(1.2, 1.3) = 1.25
    # Global scaled chi-square = 32.6 / 1.25 = 26.08

    expect_equal(result$n_clusters, 2)
    expect_equal(result$chisq.scaled, 26.08)
    expect_equal(result$df, 10) # sum of df across clusters
    expect_equal(result$scaling.factor, mean(c(1.2, 1.3)))

    expected_p <- pchisq(26.08, df = 10, lower.tail = FALSE)
    expect_equal(result$p.value, expected_p, tolerance = 1e-10)
})

test_that("pool_cluster_chisq excludes failed clusters", {
    cluster_results <- data.frame(
        cluster = c(1, 2, 3, 4),
        n_j = c(50, 60, 40, 30),
        chisq = c(10.5, NA, 8.7, 9.2),
        df = c(5, 5, 5, 5),
        note = c("", "Fit failed", "", "")
    )

    result <- pool_cluster_chisq(cluster_results)

    # Should only use clusters 1, 3, 4 (n_clusters = 3)
    expect_equal(result$n_clusters, 3)

    # Chi-square should be 10.5 + 8.7 + 9.2 = 28.4
    expect_equal(result$chisq, 28.4)
})

test_that("pool_cluster_chisq warns on non-constant df", {
    cluster_results <- data.frame(
        cluster = c(1, 2, 3),
        n_j = c(50, 60, 40),
        chisq = c(10.5, 12.3, 8.7),
        df = c(5, 6, 5),
        note = c("", "", "")
    )

    expect_warning(
        pool_cluster_chisq(cluster_results),
        "sums across clusters"
    )
})

test_that("pool_cluster_chisq pools Swain-corrected chi-square by default (unscaled)", {
    cluster_results <- data.frame(
        cluster = c(1, 2, 3),
        n_j = c(50, 60, 40),
        chisq = c(10.5, 12.3, 8.7),
        chisq.swain = c(10.0, 12.0, 8.5),
        df = c(5, 5, 5),
        c.swain = c(0.95, 0.98, 0.97)
    )

    result <- pool_cluster_chisq(cluster_results)

    # Default use_swain = TRUE should pool chisq.swain, not chisq
    expect_equal(result$chisq.swain, sum(cluster_results$chisq.swain))
    expect_equal(result$df, 15)
})

test_that("pool_cluster_chisq(use_swain = FALSE) pools the uncorrected column", {
    cluster_results <- data.frame(
        cluster = c(1, 2, 3),
        n_j = c(50, 60, 40),
        chisq = c(10.5, 12.3, 8.7),
        chisq.swain = c(10.0, 12.0, 8.5),
        df = c(5, 5, 5),
        c.swain = c(0.95, 0.98, 0.97)
    )

    result <- pool_cluster_chisq(cluster_results, use_swain = FALSE)

    expect_equal(result$chisq, sum(cluster_results$chisq))
    expect_equal(result$df, 15)
})

test_that("pool_cluster_chisq pools Swain-corrected scaled chi-square by default", {
    cluster_results <- data.frame(
        cluster = c(1, 2),
        n_j = c(50, 60),
        chisq.scaled = c(12.0, 14.0),
        chisq.scaled.swain = c(11.0, 13.0),
        df.scaled = c(5, 5),
        chisq.scaling.factor = c(1.2, 1.3),
        c.swain = c(0.95, 0.98)
    )

    result <- pool_cluster_chisq(cluster_results)

    # Default use_swain = TRUE should pool chisq.scaled.swain, not chisq.scaled
    # Unadj: 11*1.2 + 13*1.3 = 13.2 + 16.9 = 30.1
    # Global scale: df-weighted mean = mean(1.2, 1.3) = 1.25 (equal df)
    # Scaled: 30.1 / 1.25 = 24.08
    expect_equal(result$chisq.scaled.swain, 24.08)
    expect_equal(result$df, 10)
})

test_that("pool_cluster_chisq(use_swain = FALSE) pools uncorrected scaled column", {
    cluster_results <- data.frame(
        cluster = c(1, 2),
        n_j = c(50, 60),
        chisq.scaled = c(12.0, 14.0),
        chisq.scaled.swain = c(11.0, 13.0),
        df.scaled = c(5, 5),
        chisq.scaling.factor = c(1.2, 1.3),
        c.swain = c(0.95, 0.98)
    )

    result <- pool_cluster_chisq(cluster_results, use_swain = FALSE)

    expect_equal(result$chisq.scaled, 26.08)
    expect_equal(result$df, 10)
})

test_that("pool_cluster_chisq errors on invalid input", {
    cluster_results <- data.frame(
        cluster = c(1, 2),
        n_j = c(50, 60)
        # No chisq or df columns
    )

    expect_error(
        pool_cluster_chisq(cluster_results),
        "Input data frame must contain chi-square and df columns"
    )
})

# ------------------------------------------------------------------
# chisq_col parameter tests
# ------------------------------------------------------------------

# Helper: data frame with BOTH unscaled and scaled column sets
both_families_df <- function() {
    data.frame(
        cluster = c(1, 2, 3),
        n_j = c(50, 60, 40),
        chisq = c(10.5, 12.3, 8.7),
        df = c(5, 5, 5),
        pvalue = c(0.064, 0.031, 0.114),
        rmsea = c(0.05, 0.06, 0.03),
        chisq.swain = c(10.0, 12.0, 8.5),
        pvalue.swain = c(0.072, 0.034, 0.120),
        rmsea.swain = c(0.045, 0.055, 0.028),
        chisq.scaled = c(9.5, 11.0, 7.8),
        df.scaled = c(5, 5, 5),
        pvalue.scaled = c(0.080, 0.043, 0.164),
        rmsea.scaled = c(0.04, 0.05, 0.02),
        chisq.scaled.swain = c(9.0, 10.5, 7.5),
        pvalue.scaled.swain = c(0.090, 0.048, 0.180),
        rmsea.scaled.swain = c(0.035, 0.045, 0.018),
        chisq.scaling.factor = c(1.1, 1.12, 1.08),
        c.swain = c(0.95, 0.98, 0.97)
    )
}

test_that("chisq_col='chisq' forces unscaled branch (use_swain=TRUE)", {
    df <- both_families_df()
    result <- pool_cluster_chisq(df, chisq_col = "chisq", use_swain = TRUE)

    # Should pool chisq.swain (10.0 + 12.0 + 8.5 = 30.5)
    expect_equal(result$chisq.swain, 30.5)
    expect_equal(result$df, 15)
    expect_true(is.na(result$scaling.factor))
})

test_that("chisq_col='chisq' with use_swain=FALSE pools base chisq", {
    df <- both_families_df()
    result <- pool_cluster_chisq(df, chisq_col = "chisq", use_swain = FALSE)

    expect_equal(result$chisq, 10.5 + 12.3 + 8.7)
    expect_equal(result$df, 15)
})

test_that("chisq_col='chisq.scaled' forces scaled branch", {
    df <- both_families_df()
    result <- pool_cluster_chisq(df, chisq_col = "chisq.scaled", use_swain = FALSE)

    # Scaled pooling: unadj = 9.5*1.1 + 11*1.12 + 7.8*1.08
    unadj <- 9.5 * 1.1 + 11.0 * 1.12 + 7.8 * 1.08
    df_j <- c(5, 5, 5)
    sf_j <- c(1.1, 1.12, 1.08)
    global_sf <- sum(sf_j * df_j) / sum(df_j)
    expect_equal(result$chisq.scaled, unadj / global_sf)
    expect_equal(result$df, 15)
    expect_equal(result$scaling.factor, global_sf)
})

test_that("chisq_col='chisq.scaled' with use_swain=TRUE pools scaled swain", {
    df <- both_families_df()
    result <- pool_cluster_chisq(df, chisq_col = "chisq.scaled", use_swain = TRUE)

    # Scaled swain pooling: unadj = 9*1.1 + 10.5*1.12 + 7.5*1.08
    unadj <- 9.0 * 1.1 + 10.5 * 1.12 + 7.5 * 1.08
    df_j <- c(5, 5, 5)
    sf_j <- c(1.1, 1.12, 1.08)
    global_sf <- sum(sf_j * df_j) / sum(df_j)
    expect_equal(result$chisq.scaled.swain, unadj / global_sf)
    expect_equal(result$df, 15)
})

test_that("chisq_col=NULL (default) auto-detects unchanged", {
    # Only unscaled columns present
    df <- data.frame(
        cluster = c(1, 2),
        n_j = c(50, 60),
        chisq = c(10.5, 12.3),
        df = c(5, 5)
    )
    result <- pool_cluster_chisq(df)
    expect_equal(result$chisq, 22.8)

    # Only scaled columns present
    df2 <- data.frame(
        cluster = c(1, 2),
        n_j = c(50, 60),
        chisq.scaled = c(12.0, 14.0),
        df.scaled = c(5, 5),
        chisq.scaling.factor = c(1.2, 1.3)
    )
    result2 <- pool_cluster_chisq(df2)
    expect_equal(result2$chisq.scaled, 26.08)
})

test_that("chisq_col='chisq' RMSEA uses c_hat=1 and the multigroup J normalization", {
    df <- both_families_df()
    result <- pool_cluster_chisq(df, chisq_col = "chisq", use_swain = FALSE)

    # RMSEA = sqrt(J * max(0, chisq - df) / (df * (N - J)))
    N <- sum(df$n_j)
    J <- 3
    expected_rmsea <- sqrt(J * max(0, (31.5 - 15)) / (15 * (N - J)))
    expect_equal(result$rmsea, expected_rmsea)
})

# ------------------------------------------------------------------
# Absolute pooled RMSEA: independent fixtures (Stage A)
# ------------------------------------------------------------------

# Fixture from the implementation plan (frontier-approved). Independent of any
# package helper: constants computed with base R only.
stageA_fixture <- function(likelihood = NULL) {
    df <- data.frame(
        cluster = c("A", "B"),
        n_j = c(101, 201),
        chisq = c(25, 35),
        df = c(20, 20)
    )
    if (!is.null(likelihood)) attr(df, "likelihood") <- likelihood
    df
}

test_that("absolute pooled RMSEA matches independent Wishart and normal fixtures", {
    # J = 2, N = 302, T = 60, D = 40, excess = 20
    # Wishart: E = N - J = 300 -> sqrt(2 * 20 / (40 * 300)) = sqrt(1/300)
    # Normal:  E = N       = 302 -> sqrt(2 * 20 / (40 * 302)) = sqrt(1/302)
    rmsea_wishart <- pool_cluster_chisq(stageA_fixture())$rmsea
    expect_equal(rmsea_wishart, sqrt(1 / 300), tolerance = 1e-11)
    expect_equal(rmsea_wishart, 0.057735026919, tolerance = 1e-10)

    rmsea_normal <- pool_cluster_chisq(stageA_fixture("normal"))$rmsea
    expect_equal(rmsea_normal, sqrt(1 / 302), tolerance = 1e-11)
    expect_equal(rmsea_normal, 0.057543533765, tolerance = 1e-10)
})

test_that("one-cluster pooling equals the previous single-group formula", {
    df <- data.frame(
        cluster = "A",
        n_j = 101,
        chisq = 25,
        df = 20
    )
    result <- pool_cluster_chisq(df)
    # J = 1 cancels: sqrt(1 * (25 - 20) / (20 * 100))
    expect_equal(result$rmsea, sqrt(5 / 2000), tolerance = 1e-12)
})

test_that("duplicating all cluster rows under new IDs leaves absolute pooled RMSEA unchanged", {
    df <- stageA_fixture()
    result <- pool_cluster_chisq(df)

    # Replicate rows under genuinely new, unique cluster IDs
    dup <- rbind(df, df)
    dup$cluster <- c("A-copy", "B-copy", "A-copy2", "B-copy2")
    expect_true(!any(duplicated(dup$cluster)))
    dup_result <- pool_cluster_chisq(dup)

    # J, N, T, D all double: J=4, N=604, T=120, D=80
    expect_equal(dup_result$n_clusters, 4)
    expect_equal(dup_result$n_total, 604)
    expect_equal(dup_result$chisq, 120)
    expect_equal(dup_result$df, 80)
    expect_equal(dup_result$rmsea, result$rmsea, tolerance = 1e-12)
})

test_that("zero pooled excess gives RMSEA 0 regardless of J", {
    df <- data.frame(
        cluster = c("A", "B"),
        n_j = c(101, 201),
        chisq = c(20, 20),
        df = c(20, 20)
    )
    expect_equal(pool_cluster_chisq(df)$rmsea, 0)
})

test_that("pooled RMSEA is NA for missing/invalid sample size or nonpositive df", {
    # Missing n_j: rmsea must be NA
    df <- data.frame(cluster = c("A", "B"), chisq = c(25, 35), df = c(20, 20))
    expect_true(is.na(pool_cluster_chisq(df)$rmsea))

    # Nonpositive effective sample size: E = N - J <= 0 -> NA
    df_small <- data.frame(cluster = c("A", "B"), n_j = c(1, 1),
                           chisq = c(25, 35), df = c(20, 20))
    expect_true(is.na(pool_cluster_chisq(df_small)$rmsea))

    # Pooled df = 0 (saturated): NA, not a division by zero
    df_sat <- data.frame(cluster = c("A", "B"), n_j = c(101, 201),
                         chisq = c(0, 0), df = c(0, 0))
    expect_true(is.na(pool_cluster_chisq(df_sat)$rmsea))
})

test_that("a single invalid retained n_j makes pooled RMSEA NA even when the sum is fine", {
    # One nonpositive n_j with a positive total: the cohort is retained, the
    # chi-square/df pooling is unchanged, but RMSEA must be NA.
    df_bad <- data.frame(
        cluster = c("A", "B"),
        n_j = c(-1, 303),
        chisq = c(25, 35),
        df = c(20, 20)
    )
    result <- pool_cluster_chisq(df_bad)
    expect_equal(result$n_clusters, 2)
    expect_equal(result$chisq, 60)
    expect_equal(result$df, 40)
    expect_equal(result$n_total, 302)
    expect_true(is.na(result$rmsea))

    # Same with a zero n_j
    df_zero <- df_bad
    df_zero$n_j <- c(0, 302)
    expect_true(is.na(pool_cluster_chisq(df_zero)$rmsea))

    # Same with a nonfinite n_j
    df_inf <- df_bad
    df_inf$n_j <- c(Inf, 302)
    expect_true(is.na(pool_cluster_chisq(df_inf)$rmsea))

    # Control: all n_j valid -> finite RMSEA
    df_ok <- data.frame(cluster = c("A", "B"), n_j = c(101, 201),
                        chisq = c(25, 35), df = c(20, 20))
    expect_false(is.na(pool_cluster_chisq(df_ok)$rmsea))
})

test_that("invalid individual n_j with n_constrained keeps NA through the constrained recompute", {
    # Simulate a constrained cluster_fit: class + n_constrained attribute.
    # The default method already returns NA rmsea; the constrained recompute
    # in the cluster_fit method must not resurrect a finite value.
    df_bad <- data.frame(
        cluster = c("A", "B"),
        n_j = c(-1, 303),
        chisq = c(25, 35),
        df = c(20, 20)
    )
    class(df_bad) <- c("cluster_fit", "data.frame")
    attr(df_bad, "n_constrained") <- 5L
    attr(df_bad, "likelihood") <- "wishart"

    result <- pool_cluster_chisq(df_bad)
    expect_equal(result$df, 40 - 5)
    expect_true(is.na(result$rmsea))
})

test_that(".pooled_rmsea validates n_groups and handles boundaries", {
    f <- clustinvar:::.pooled_rmsea

    # Invalid n_groups: errors (not NA), even when other inputs are invalid
    expect_error(f(60, 40, 300, n_groups = 0), "n_groups")
    expect_error(f(60, 40, 300, n_groups = -1), "n_groups")
    expect_error(f(60, 40, 300, n_groups = 2.5), "n_groups")
    expect_error(f(60, 40, 300, n_groups = NA), "n_groups")
    expect_error(f(60, 40, 300, n_groups = c(1, 2)), "n_groups")
    expect_error(f(NA_real_, 40, 300, n_groups = 0), "n_groups")
    expect_error(f(60, 40, 300, n_groups = Inf), "n_groups")
    expect_error(f(60, 40, 300, n_groups = "2"), "n_groups")
    expect_error(f(60, 40, 300, n_groups = numeric(0)), "n_groups")

    # Valid n_groups applies the multiplier; n_groups = 1 is the old formula
    expect_equal(f(60, 40, 300, n_groups = 2), sqrt(2 * 20 / (40 * 300)))
    expect_equal(f(60, 40, 300), sqrt(20 / (40 * 300)))

    # Negative excess truncates to 0 regardless of n_groups
    expect_equal(f(30, 40, 300, n_groups = 2), 0)

    # Invalid statistic/df/n inputs still return NA
    expect_true(is.na(f(NA, 40, 300, n_groups = 2)))
    expect_true(is.na(f(60, 0, 300, n_groups = 2)))
    expect_true(is.na(f(60, 40, 0, n_groups = 2)))
    expect_true(is.na(f(-1, 40, 300, n_groups = 2)))
})

test_that("invalid chisq_col produces informative error", {
    df <- both_families_df()
    expect_error(
        pool_cluster_chisq(df, chisq_col = "chisq.bogus"),
        "Invalid chisq_col"
    )
})
test_that("Swain omission notes use the actual scaled pooling cohorts", {
    rows <- data.frame(
        cluster = letters[1:5], chisq.scaled = rep(5, 5), df.scaled = rep(2, 5),
        chisq.scaled.swain = c(4, NA, 4, 4, NA),
        chisq.scaling.factor = c(1, 1, NA, 1, NA)
    )
    expect_warning(pooled <- pool_cluster_chisq(rows), "remaining 2 cluster")
    expect_equal(pooled$n_clusters, 2)
    expect_equal(pooled$chisq.scaled.swain, 8)
    expect_equal(attr(pooled, "swain_omitted")$included, pooled$n_clusters)
    expect_identical(attr(pooled, "swain_omitted")$ids, "b")
})

test_that("Swain omission notes use retained projected IDs", {
    x <- structure(data.frame(cluster = c(2L, 10L), n_j = 50, df = 2,
                              chisq = c(5, 8), chisq.swain = c(NA, 7)),
                   class = c("cluster_fit", "data.frame"))
    projected <- x[setdiff(names(x), "cluster")]
    expect_warning(pooled <- pool_cluster_chisq(projected), "cluster IDs: 2")
    expect_identical(attr(pooled, "swain_omitted")$ids, "2")
    expect_identical(attr(pooled, "included_clusters"), "10")
})

test_that("Swain omissions report invalid corrections with retained projection IDs", {
    x <- structure(data.frame(
        cluster = c("used", "negative", "missing", "base_failed"),
        chisq = c(7, 9, 10, NA), chisq.swain = c(6, -1, NA, -2), df = 2
    ), class = c("cluster_fit", "data.frame"))
    projected <- x[c("chisq", "chisq.swain", "df")]
    expect_warning(pooled <- pool_cluster_chisq(projected),
                   "invalid or unavailable Swain corrections.*negative, missing")
    expect_identical(attr(pooled, "swain_omitted")$ids, c("negative", "missing"))
    expect_identical(attr(pooled, "included_clusters"), "used")
    expect_equal(pooled$chisq.swain, 6)
    expect_equal(pooled$df, 2)
})

test_that("LRT column projections keep pooling metadata and base drop behavior", {
    x <- structure(new_cluster_lrt(
        data.frame(cluster = c("a", "b"), n_j = c(20, 30),
                   chisq.diff = c(7, 9), df.diff = c(2, 2)),
        swain_correction = FALSE, adjust = "BH"
    ), likelihood = "normal", n_constrained = 1L)
    cols <- c("n_j", "chisq.diff", "df.diff")
    pooled <- pool_cluster_chisq(x, use_swain = FALSE)
    expect_equal(pooled$chisq.diff.pooled, 16)
    expect_equal(pooled$df, 3)
    expect_equal(pooled$p.value, stats::pchisq(16, 3, lower.tail = FALSE))
    expect_equal(pooled$rmsea, sqrt((16 - 3) / (3 * 50)))
    for (subset in list(x[cols], x[, cols])) {
        expect_s3_class(subset, "cluster_lrt")
        for (key in c("likelihood", "n_constrained", "swain_correction", "adjust")) {
            expect_identical(attr(subset, key), attr(x, key))
        }
        actual <- pool_cluster_chisq(subset, use_swain = FALSE)
        for (col in names(pooled)) expect_identical(actual[[col]], pooled[[col]])
    }
    expect_identical(x[, "n_j"], c(20, 30))
    expect_s3_class(x[, "n_j", drop = FALSE], "cluster_lrt")
    expect_s3_class(x["n_j"], "cluster_lrt")
})

test_that("malformed legacy size columns do not change omnibus inference", {
    raw <- data.frame(cluster = c("a", "b"), n_j = c(20, 30),
                      chisq = c(7, 9), df = c(2, 2))
    lrt <- new_cluster_lrt(
        stats::setNames(raw, c("cluster", "n_j", "chisq.diff", "df.diff")),
        swain_correction = FALSE, adjust = NULL
    )
    for (x in list(raw, lrt)) {
        ok <- pool_cluster_chisq(x, use_swain = FALSE)
        expect_gt(ok$rmsea, 0)
        for (bad_n in list(c("20", "30"), c(20 + 1i, 30 + 0i), matrix(c(20, 30), ncol = 1))) {
            x$n_j <- bad_n
            expect_silent(bad <- pool_cluster_chisq(x, use_swain = FALSE))
            expect_identical(bad$rmsea, NA_real_)
            expect_identical(bad$n_total, NA_real_)
            expect_identical(as.list(bad)[1:5], as.list(ok)[1:5])
            expect_identical(attr(bad, "included_clusters"), c("a", "b"))
        }
    }
})

test_that("optional legacy indices diagnose missing or malformed sample sizes", {
    raw <- data.frame(cluster = c("a", "b"), n_j = c(20, 30),
                      chisq = c(7, 9), df = 2,
                      baseline.chisq = c(25, 35), baseline.df = 5,
                      srmr = c(.04, .06))
    indices <- c("cfi", "tli", "srmr.rms")
    for (x in list(raw, structure(raw, class = c("cluster_fit", "data.frame")))) {
        ok <- pool_cluster_chisq(x, use_swain = FALSE, fit_indices = indices)
        expect_true(all(is.finite(unlist(as.list(ok)[indices]))))
        for (bad_n in list(NULL, c("20", "30"), list(20, 30),
                           c(20 + 1i, 30 + 0i), matrix(c(20, 30), ncol = 1))) {
            x$n_j <- bad_n
            expect_silent(bad <- pool_cluster_chisq(x, use_swain = FALSE, fit_indices = indices))
            expect_identical(as.list(bad)[1:5], as.list(ok)[1:5])
            expect_identical(bad$n_total, NA_real_)
            expect_identical(bad$rmsea, NA_real_)
            expect_identical(attr(bad, "included_clusters"), c("a", "b"))
            expect_identical(attr(bad, "cfi_tli_included_clusters"), character())
            for (index in indices) {
                expect_identical(bad[[index]], NA_real_)
                expect_match(attr(bad, "fit_index_notes")[[index]], "n_j")
            }
        }
    }
})

test_that("LRT RMSEA validates only contributing sample sizes, individually", {
    x <- structure(
        data.frame(cluster = c("a", "b", "failed"), n_j = c(20, 30, NA_real_),
                   chisq.diff = c(7, 9, NA_real_), df.diff = c(2, 2, 2)),
        class = c("cluster_lrt", "data.frame"), likelihood = "wishart"
    )
    ok <- pool_cluster_chisq(x, use_swain = FALSE)
    expect_equal(ok$rmsea, sqrt((16 - 4) / (4 * (50 - 2))))
    expect_output(print(ok), "RMSEA (LRT difference)", fixed = TRUE)
    expect_identical(attr(ok, "included_clusters"), c("a", "b"))
    for (bad_n in c(0, -1, NA_real_, Inf)) {
        x$n_j[1] <- bad_n
        bad <- pool_cluster_chisq(x, use_swain = FALSE)
        expect_identical(bad$rmsea, NA_real_)
        for (col in c("chisq.diff.pooled", "df", "p.value", "n_clusters")) {
            expect_identical(bad[[col]], ok[[col]])
        }
        expect_identical(attr(bad, "included_clusters"), c("a", "b"))
    }
})

test_that("LRT Swain source and fallback do not change the public statistic column", {
    x <- structure(
        data.frame(cluster = c("a", "b", "zero-df"), n_j = c(20, 30, 40),
                   chisq.diff = c(7, 9, 0), df.diff = c(2, 2, 0)),
        class = c("cluster_lrt", "data.frame")
    )
    expect_silent(raw <- pool_cluster_chisq(x))
    expect_equal(raw$chisq.diff.pooled, 16)
    expect_identical(attr(raw, "chisq_source"), "chisq.diff")
    expect_identical(attr(raw, "included_clusters"), c("a", "b"))
    expect_output(print(raw), "pooled the uncorrected statistic", fixed = TRUE)

    x$chisq.diff.swain <- c(6, NA_real_, NA_real_)
    expect_warning(corrected <- pool_cluster_chisq(x), "omitted 1 cluster")
    expect_equal(corrected$chisq.diff.pooled, 6)
    expect_identical(attr(corrected, "chisq_source"), "chisq.diff.swain")
    expect_identical(attr(corrected, "included_clusters"), "a")
    expect_identical(attr(corrected, "swain_omitted")$ids, "b")
    expect_null(attr(corrected, "swain_fallback_note"))
    expect_output(print(corrected), "Pooled from `chisq.diff.swain`", fixed = TRUE)

    x$chisq.diff.swain[] <- NA_real_
    expect_error(pool_cluster_chisq(x), "No clusters have a valid Swain-corrected difference")
    x$chisq.diff.swain[1] <- 6
    x$chisq.diff <- NULL
    expect_error(pool_cluster_chisq(x, use_swain = FALSE), "No chi-square difference")
    expect_identical(attr(pool_cluster_chisq(x), "chisq_source"), "chisq.diff.swain")
})

test_that("ordinary Swain fallbacks preserve the saturated-cohort distinction", {
    x <- structure(
        data.frame(cluster = c("a", "saturated"), n_j = c(40, 100),
                   chisq = c(8, 0), df = c(2, 0)),
        class = c("cluster_fit", "data.frame")
    )
    expect_warning(raw <- pool_cluster_chisq(x), "not constant")
    expect_identical(attr(raw, "chisq_source"), "chisq")
    expect_identical(attr(raw, "included_clusters"), c("a", "saturated"))
    expect_output(print(raw), "pooled the uncorrected statistic", fixed = TRUE)
    expect_silent(pool_cluster_chisq(x[1, ]))

    # Keep the numeric excess identical so the RMSEA change isolates J and N.
    x$chisq.swain <- c(8, NA_real_)
    expect_warning(corrected <- pool_cluster_chisq(x), "omitted 1 cluster")
    expect_equal(corrected$chisq.swain, raw$chisq)
    expect_equal(corrected$df, raw$df)
    expect_equal(raw$rmsea, sqrt(2 * 6 / (2 * (140 - 2))))
    expect_equal(corrected$rmsea, sqrt(6 / (2 * (40 - 1))))
    expect_identical(attr(corrected, "included_clusters"), "a")
    expect_identical(attr(corrected, "swain_omitted")$ids, "saturated")
    expect_null(attr(corrected, "swain_fallback_note"))

    x$chisq.swain[] <- NA_real_
    expect_error(pool_cluster_chisq(x), "No clusters have a valid Swain-corrected statistic")
    x$chisq.swain[1] <- 8
    x$chisq <- NULL
    expect_warning(fallback <- pool_cluster_chisq(x, use_swain = FALSE), "Uncorrected column")
    expect_identical(attr(fallback, "chisq_source"), "chisq.swain")
    expect_identical(attr(fallback, "included_clusters"), "a")
    expect_output(print(fallback), "pooled the Swain-corrected statistic", fixed = TRUE)
})

test_that("verified saturation retains the Swain RMSEA and baseline cohort", {
    d <- lavaan::HolzingerSwineford1939
    x <- cluster_fit(d, "school", "f =~ x1 + x2 + x3", warn = FALSE,
                     fit_measures = c("chisq", "df", "cfi", "tli"))
    # Give one row a positive-df statistic to isolate the effect of the other
    # row's genuinely saturated zero contribution.
    x$n_j <- c(40, 100)
    x$chisq[1] <- x$chisq.swain[1] <- 8
    x$df[1] <- 2
    expect_warning(pooled <- pool_cluster_chisq(x, fit_indices = c("cfi", "tli")),
                   "not constant")
    single <- pool_cluster_chisq(x[1, ])
    expect_equal(pooled$chisq.swain, single$chisq.swain)
    expect_equal(pooled$df, single$df)
    expect_equal(pooled$p.value, single$p.value)
    expect_equal(pooled$n_total, 140)
    expect_equal(pooled$rmsea, sqrt(2 * 6 / (2 * 138)))
    expect_equal(single$rmsea, sqrt(6 / (2 * 39)))
    ids <- as.character(x$cluster)
    expect_identical(attr(pooled, "swain_saturated_clusters"), ids[2])
    expect_identical(attr(pooled, "cfi_tli_included_clusters"), ids)
    baseline <- sum(x$baseline.chisq * .swain_correction_factor(
        x$baseline.df, x$n_j, 3, n_minus = TRUE
    ))
    baseline_df <- sum(x$baseline.df)
    expect_equal(pooled$cfi, 1 - 6 / (baseline - baseline_df))
    expect_equal(pooled$tli, 1 - (6 / 2) / ((baseline - baseline_df) / baseline_df))

    projected <- x[2:1, setdiff(names(x), "cluster")]
    selected <- pool_cluster_chisq(projected, clusters = ids[2])
    expect_identical(attr(selected, "swain_saturated_clusters"), ids[2])
    expect_null(attr(pool_cluster_chisq(x, use_swain = FALSE, clusters = ids[2]),
                     "swain_saturated_clusters"))
})

test_that("constrained scaled pooling weights the scale before adjusting the df", {
    x <- structure(
        data.frame(cluster = c("a", "b"), n_j = c(40, 60),
                   chisq.scaled = c(10, 14), df.scaled = c(2, 6),
                   chisq.scaling.factor = c(1, 2),
                   baseline.chisq.scaled = c(40, 50), baseline.df.scaled = c(10, 10),
                   baseline.chisq.scaling.factor = c(1, 1)),
        class = c("cluster_fit", "data.frame"), constraint = "loadings",
        n_constrained = 3L
    )
    expect_warning(pooled <- pool_cluster_chisq(x, use_swain = FALSE,
                                                fit_indices = c("cfi", "tli")),
                   "not constant")
    scale <- (1 * 2 + 2 * 6) / 8
    stat <- (10 * 1 + 14 * 2) / scale
    expect_equal(pooled$scaling.factor, scale)
    expect_equal(pooled$chisq.scaled, stat)
    expect_equal(pooled$df, 5)
    expect_equal(pooled$p.value, pchisq(stat, df = 5, lower.tail = FALSE))
    expect_equal(pooled$cfi, 1 - (stat - 5) / (90 - 20))
    expect_equal(pooled$tli, 1 - ((stat - 5) / 5) / ((90 - 20) / 20))
    expect_output(print(pooled), "nominal p-value", fixed = TRUE)
    expect_output(print(pooled), "cfi (scaled statistic)", fixed = TRUE)
    expect_output(print(pooled), "tli (scaled statistic)", fixed = TRUE)
    expect_false(any(c("cfi.robust", "tli.robust") %in% names(pooled)))
})
