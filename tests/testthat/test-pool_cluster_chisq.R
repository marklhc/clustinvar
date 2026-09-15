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

test_that("chisq_col='chisq' RMSEA uses c_hat=1", {
    df <- both_families_df()
    result <- pool_cluster_chisq(df, chisq_col = "chisq", use_swain = FALSE)

    # RMSEA = sqrt(max(0, (chisq - df) / (df * (N - J))))
    N <- sum(df$n_j)
    J <- 3
    expected_rmsea <- sqrt(max(0, (31.5 - 15) / (15 * (N - J))))
    expect_equal(result$rmsea, expected_rmsea)
})

test_that("invalid chisq_col produces informative error", {
    df <- both_families_df()
    expect_error(
        pool_cluster_chisq(df, chisq_col = "chisq.bogus"),
        "Invalid chisq_col"
    )
})
