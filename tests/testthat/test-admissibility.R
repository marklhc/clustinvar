test_that("cluster_fit returns typed admissibility diagnostics", {
    result <- test_demo_fit()
    expect_type(result$admissible, "logical")
    expect_type(result$admissibility_note, "character")
})

test_that("successful fits are admissible", {
    set.seed(7821)
    latent <- rnorm(400)
    loadings <- c(0.8, 0.75, 0.7, 0.85)
    dat <- as.data.frame(lapply(loadings, function(l) {
        latent * l + rnorm(length(latent)) * sqrt(1 - l^2)
    }))
    names(dat) <- paste0("y", 1:4)
    ref <- lavaan::cfa("fw =~ y1 + y2 + y3 + y4", data = dat)
    result <- cluster_fit(ref, constraint = "none", warn = FALSE)
    expect_true(all(result$admissible))
    expect_true(all(result$admissibility_note == ""))
})

test_that("small clusters are marked inadmissible with an explanation", {
    result <- test_tiny_cluster_fit()
    small <- result$n_j <= 4
    expect_true(any(small))
    expect_true(all(!result$admissible[small]))
    expect_true(all(nzchar(result$admissibility_note[!result$admissible])))
    expect_true(all(grepl("n_j <= P", result$admissibility_note[small], fixed = TRUE)))
})

test_that("pooling uses available statistics, not the admissibility flag", {
    result <- test_tiny_cluster_fit()
    stat <- result$chisq.swain
    valid <- !is.na(stat) & !is.na(result$df)
    expect_true(any(!valid))
    expect_true(any(valid & !result$admissible))
    expect_equal(pool_cluster_chisq(result)$n_clusters, sum(valid))
    expect_equal(pool_cluster_chisq(result[valid, ])$n_clusters, sum(valid))
})

test_that("filter_clusters preserves class and attributes and reports exclusions", {
    result <- test_demo_fit()
    filtered <- filter_clusters(result, verbose = FALSE)
    expect_s3_class(filtered, "cluster_fit")
    expect_s3_class(filtered, "data.frame")
    expect_identical(attr(filtered, "constraint"), attr(result, "constraint"))
    expect_identical(filtered$cluster, result$cluster[which(result$admissible)])
    expect_output(filter_clusters(result), "filter_clusters")
})

test_that("filter_clusters errors on non-cluster_fit input", {
    expect_error(filter_clusters(data.frame(a = 1)),
                 "must be a 'cluster_fit' object")
})

test_that("filter_clusters intersects fit cutoffs with admissibility", {
    result <- structure(
        data.frame(cluster = 1:6, admissible = c(TRUE, TRUE, TRUE, TRUE, FALSE, NA),
                   rmsea = c(.04, .06, .05, NA, .01, .01),
                   pvalue = c(.1, .05, .03, NA, .1, .1)),
        class = c("cluster_fit", "data.frame")
    )
    keep <- function(...) filter_clusters(result, verbose = FALSE, ...)$cluster
    expect_identical(keep(rmsea_cutoff = .05), c(1L, 3L))
    expect_identical(keep(p_cutoff = .05), c(1L, 2L))
    expect_identical(keep(rmsea_cutoff = .05, p_cutoff = .05), 1L)
    expect_identical(keep(admissible = FALSE), 1:6)
    expect_identical(keep(admissible = FALSE, rmsea_cutoff = .05),
                     c(1L, 3L, 5L, 6L))

    # The default fitted object has both base and Swain columns. Make them
    # disagree so selecting the base family by accident fails this test.
    result$rmsea.swain <- c(.12, .04, .06, NA, .01, .01)
    result$pvalue.swain <- c(.01, .01, .10, NA, .10, .10)
    expect_identical(keep(rmsea_cutoff = .05), 2L)
    expect_identical(keep(p_cutoff = .05), 3L)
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
    strict <- filter_clusters(x, clusters = c("3", 2), verbose = FALSE)
    expect_identical(strict$cluster, 3L)
    expect_true(all(strict$admissible))
    expect_error(filter_clusters(x, clusters = "02", verbose = FALSE),
                 "Unknown cluster ID")
    expect_error(filter_clusters(x, clusters = c(1, NA), verbose = FALSE),
                 "clusters.*character/numeric")
})

test_that("filter_clusters reports missing p-values separately from low p-values", {
    x <- structure(
        data.frame(cluster = 1:6, admissible = c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE),
                   rmsea = c(.04, .04, .04, .04, .04, .12),
                   pvalue = rep(.1, 6),
                   pvalue.swain = c(.05, .01, NA, NaN, NA, .01),
                   pvalue.swain.adj = rep(.01, 6)),
        class = c("cluster_fit", "data.frame")
    )
    output <- capture.output(result <- filter_clusters(x, rmsea_cutoff = .10,
                                                       p_cutoff = .05))
    expect_identical(output, c(
        "filter_clusters: 1 of 6 clusters retained",
        "  - 1 dropped for inadmissibility",
        "  - 1 dropped for RMSEA > 0.100 (rmsea)",
        "  - 1 dropped for p < 0.0500 (pvalue.swain)",
        "  - 2 dropped for missing p-values (pvalue.swain)"
    ))
    expect_identical(result$cluster, 1L)
    expect_identical(result$pvalue.swain.adj, .01)
    expect_identical(result, filter_clusters(x, rmsea_cutoff = .10, p_cutoff = .05,
                                             verbose = FALSE))
})

test_that("post-check marks clusters with Heywood cases as inadmissible", {
    result <- test_tiny_cluster_fit()
    heywood <- grepl("Post-check", result$admissibility_note, fixed = TRUE)
    expect_true(any(heywood))
    expect_true(all(!result$admissible[heywood]))
    expect_true(all(is.finite(result$chisq[heywood])))
})
