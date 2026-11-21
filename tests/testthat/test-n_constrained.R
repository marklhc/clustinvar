test_that("n_constrained is correctly computed for each constraint level", {
    counts <- c(none = 0L, loadings = 3L, lv.variances = 4L,
                residuals = 7L, all = 8L)
    for (constraint in names(counts)) {
        result <- test_demo_fit(constraint = constraint)
        expect_equal(attr(result, "n_constrained"), counts[[constraint]])
    }
})

test_that("pooled df, p-value and RMSEA account for reused parameters", {
    fit <- structure(
        data.frame(cluster = 1:3, n_j = c(40, 50, 60), df = rep(6, 3),
                   chisq = c(12, 18, 16), chisq.swain = c(11, 16, 14)),
        class = c("cluster_fit", "data.frame"), constraint = "loadings",
        n_constrained = 3L, likelihood = "wishart"
    )
    pooled <- pool_cluster_chisq(fit)
    J <- nrow(fit)
    N <- sum(fit$n_j)
    D <- sum(fit$df) - 3
    T <- sum(fit$chisq.swain)
    expect_identical(attr(pooled, "chisq_col"), "chisq.swain")
    expect_identical(attr(pooled, "n_constrained"), 3L)
    expect_equal(pooled$df, D)
    expect_equal(pooled$p.value, pchisq(T, D, lower.tail = FALSE), tolerance = 1e-10)
    expect_equal(pooled$n_clusters, J)
    expect_equal(pooled$n_total, N)
    expect_equal(pooled$rmsea, sqrt(J * (T - D) / (D * (N - J))),
                 tolerance = 1e-10)

    attr(fit, "constraint") <- "none"
    attr(fit, "n_constrained") <- 0L
    expect_equal(pool_cluster_chisq(fit)$df, sum(fit$df))
})

test_that("df adjustment works with data.frame method", {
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
    result <- cluster_fit(
        df, cluster = "cluster", model = "factor =~ y1 + y2 + y3 + y4 + y5",
        fit_function = lavaan::cfa, constraint = "loadings",
        warn = FALSE, check.gradient = FALSE
    )
    expect_gt(attr(result, "n_constrained"), 0L)
    expect_equal(pool_cluster_chisq(result)$df,
                 sum(result$df, na.rm = TRUE) - attr(result, "n_constrained"))
})
