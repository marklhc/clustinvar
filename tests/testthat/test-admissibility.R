test_that("cluster_fit returns admissible and admissibility_note columns", {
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

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    expect_true("admissible" %in% names(result))
    expect_true("admissibility_note" %in% names(result))
    expect_type(result$admissible, "logical")
    expect_type(result$admissibility_note, "character")
})

test_that("successful fits are admissible", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # Use a simple CFA on large enough data to avoid post-check issues
    set.seed(7821)
    n <- 400
    latent <- rnorm(n)
    loadings <- c(0.8, 0.75, 0.7, 0.85)
    errors <- sapply(loadings, function(l) rnorm(n) * sqrt(1 - l^2))

    dat <- data.frame(
        y1 = latent * loadings[1] + errors[, 1],
        y2 = latent * loadings[2] + errors[, 2],
        y3 = latent * loadings[3] + errors[, 3],
        y4 = latent * loadings[4] + errors[, 4]
    )

    model <- 'fw =~ y1 + y2 + y3 + y4'

    fit <- cfa(model, data = dat)

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    # Clean fits on well-specified data should be admissible
    expect_true(all(result$admissible))
    expect_true(all(result$admissibility_note == ""))
})

test_that("small clusters are marked inadmissible", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(123)
    tiny_dat <- data.frame(
        cluster = rep(1:5, times = c(3, 10, 8, 6, 9)),
        y1 = rnorm(36),
        y2 = rnorm(36),
        y3 = rnorm(36),
        y4 = rnorm(36)
    )

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
    '

    fit <- cfa(model, data = tiny_dat, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    # Cluster 1 has n=3 < P=4, should be inadmissible
    expect_false(all(result$admissible))
    small_cl <- result[result$n_j <= 4, ]
    if (nrow(small_cl) > 0) {
        expect_false(any(small_cl$admissible))
    }
})

test_that("inadmissible clusters have non-empty admissibility_note", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(123)
    tiny_dat <- data.frame(
        cluster = rep(1:5, times = c(3, 10, 8, 6, 9)),
        y1 = rnorm(36),
        y2 = rnorm(36),
        y3 = rnorm(36),
        y4 = rnorm(36)
    )

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
    '

    fit <- cfa(model, data = tiny_dat, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    inadmissible_rows <- which(!result$admissible)
    if (length(inadmissible_rows) > 0) {
        expect_true(
            all(nchar(result$admissibility_note[inadmissible_rows]) > 0)
        )
    }
})

test_that("pooling uses non-missing chi-square/df for filtering", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # Generate correlated data from a factor structure to ensure clean fits
    set.seed(4521)
    n_per_cluster <- 30
    n_clusters <- 5
    n_total <- n_per_cluster * n_clusters

    latent <- rnorm(n_total)
    loadings <- c(0.7, 0.8, 0.6, 0.75)
    errors <- sapply(loadings, function(l) rnorm(n_total) * sqrt(1 - l^2))

    clean_dat <- data.frame(
        cluster = rep(1:n_clusters, each = n_per_cluster),
        y1 = latent * loadings[1] + errors[, 1],
        y2 = latent * loadings[2] + errors[, 2],
        y3 = latent * loadings[3] + errors[, 3],
        y4 = latent * loadings[4] + errors[, 4]
    )

    model <- 'fw =~ y1 + y2 + y3 + y4'

    fit <- cfa(model, data = clean_dat)

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    # Pooled n_clusters should equal total clusters (all have non-missing chi-square/df)
    pooled <- pool_cluster_chisq(result)
    expect_equal(pooled$n_clusters, nrow(result))
})

test_that("pooling does not filter by admissibility", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(123)
    tiny_dat <- data.frame(
        cluster = rep(1:5, times = c(3, 10, 8, 6, 9)),
        y1 = rnorm(36),
        y2 = rnorm(36),
        y3 = rnorm(36),
        y4 = rnorm(36)
    )

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
    '

    fit <- cfa(model, data = tiny_dat, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    pooled <- pool_cluster_chisq(result)

    # Pooling filters by non-missing chi-square/df, not by admissibility.
    # When Swain correction is on (default), the base column may be chisq.swain.
    chisq_col <- if ("chisq.swain" %in% names(result)) "chisq.swain" else "chisq"
    n_valid <- sum(!is.na(result[[chisq_col]]) & !is.na(result[["df"]]))
    expect_equal(pooled$n_clusters, n_valid)
})

test_that("pooling on plain data.frame still works without admissible column", {
    plain_df <- data.frame(
        cluster = c(1, 2, 3),
        chisq = c(10.5, 12.3, 8.7),
        df = c(5, 5, 5)
    )

    result <- pool_cluster_chisq(plain_df)

    expect_s3_class(result, "data.frame")
    expect_equal(result$chisq, 31.5)
})

# --- filter_clusters tests ---

test_that("filter_clusters keeps only admissible clusters", {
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

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    filtered <- filter_clusters(result, verbose = FALSE)

    expect_s3_class(filtered, "cluster_fit")
    expect_true(all(filtered$admissible))
})

test_that("filter_clusters preserves class and attributes", {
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

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    filtered <- filter_clusters(result, verbose = FALSE)

    expect_equal(attr(filtered, "constraint"), attr(result, "constraint"))
    expect_true(inherits(filtered, "data.frame"))
})

test_that("filter_clusters errors on non-cluster_fit input", {
    expect_error(
        filter_clusters(data.frame(a = 1, b = 2)),
        "must be a 'cluster_fit' object"
    )
})

test_that("filter_clusters verbose output works", {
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

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    expect_output(
        filter_clusters(result),
        "filter_clusters"
    )
})

test_that("filter_clusters with RMSEA cutoff works", {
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

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE, fit_measures = c("chisq", "df", "pvalue", "rmsea"))

    # Very high cutoff should retain all admissible clusters
    filtered <- filter_clusters(result, rmsea_cutoff = 1.0, verbose = FALSE)
    expect_true(all(filtered$admissible))
})

test_that("filter_clusters with p-value cutoff works", {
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

    fit <- cfa(model, data = demo_subset, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    # Very low cutoff should retain all admissible clusters
    filtered <- filter_clusters(result, p_cutoff = 0.0, verbose = FALSE)
    expect_true(all(filtered$admissible))
})

test_that("filter_clusters admissible = FALSE skips admissibility filter", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(42)
    tiny_dat <- data.frame(
        cluster = rep(1:5, times = c(3, 10, 8, 6, 9)),
        y1 = rnorm(36),
        y2 = rnorm(36),
        y3 = rnorm(36),
        y4 = rnorm(36)
    )

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
    '

    fit <- cfa(model, data = tiny_dat, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    # With admissible = TRUE (default), inadmissible clusters are dropped
    filtered_strict <- filter_clusters(result, verbose = FALSE)
    expect_true(all(filtered_strict$admissible))

    # With admissible = FALSE, all clusters with non-missing chi-square are kept
    filtered_loose <- filter_clusters(result, admissible = FALSE, verbose = FALSE)
    expect_true(nrow(filtered_loose) >= nrow(filtered_strict))
})

test_that("filter_clusters selects requested IDs before admissibility filtering", {
    x <- structure(
        data.frame(cluster = c(1L, 2L, 3L), admissible = c(TRUE, FALSE, TRUE),
                   rmsea = c(.04, .05, .06)),
        class = c("cluster_fit", "data.frame")
    )
    attr(x, "lavaan_fits") <- stats::setNames(list(NULL, NULL, NULL), c("1", "2", "3"))
    attr(x, "provenance") <- stats::setNames(list(list(id = 1), list(id = 2), list(id = 3)),
                                             c("1", "2", "3"))
    selected <- filter_clusters(x, clusters = c("3", 2), admissible = FALSE,
                                verbose = FALSE)
    expect_equal(selected$cluster, c(2L, 3L))
    expect_equal(names(attr(selected, "lavaan_fits")), c("2", "3"))
    expect_equal(names(attr(selected, "provenance")), c("2", "3"))
    selected_admissible <- filter_clusters(x, clusters = c("3", 2),
                                           admissible = TRUE, verbose = FALSE)
    expect_equal(selected_admissible$cluster, 3L)
    expect_true(all(selected_admissible$admissible))
    expect_error(filter_clusters(x, clusters = "02", verbose = FALSE),
                 "Unknown cluster ID")
    expect_error(filter_clusters(x, clusters = c(1, NA), verbose = FALSE),
                 "clusters.*character/numeric")
})

test_that("post-check marks clusters with Heywood cases as inadmissible", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(42)
    tiny_dat <- data.frame(
        cluster = rep(1:5, times = c(3, 10, 8, 6, 9)),
        y1 = rnorm(36),
        y2 = rnorm(36),
        y3 = rnorm(36),
        y4 = rnorm(36)
    )

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
    '

    fit <- cfa(model, data = tiny_dat, cluster = "cluster")

    result <- cluster_fit(fit, constraint = "none", warn = FALSE)

    # Inadmissible clusters should have admissibility_note explaining why
    inadmissible_rows <- which(!result$admissible)
    if (length(inadmissible_rows) > 0) {
        notes <- result$admissibility_note[inadmissible_rows]
        expect_true(all(nchar(notes) > 0))
        # At least one should mention Heywood case or small cluster
        expect_true(
            any(grepl("Post-check|n_j <= P|Fit failed", notes))
        )
    }
})
