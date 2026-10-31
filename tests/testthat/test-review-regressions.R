review_data <- function() {
    set.seed(71)
    n <- 300L
    f <- rnorm(n)
    data.frame(
        cluster = rep(1:3, each = 100),
        y1 = f + rnorm(n), y2 = 0.8 * f + rnorm(n),
        y3 = 0.7 * f + rnorm(n), y4 = 0.9 * f + rnorm(n)
    )
}

review_model <- "f =~ y1 + y2 + y3 + y4"

test_that("nonconverged optimizations are excluded and retain NULL fit entries", {
    d <- review_data()
    ref <- lavaan::cfa(review_model, d)
    result <- cluster_fit(d, "cluster", ref, control = list(iter.max = 1),
                          return_lavaan = TRUE)
    expect_true(all(is.na(result$chisq)))
    expect_false(any(result$admissible))
    expect_true(all(grepl("did not converge", result$note)))
    expect_identical(names(cluster_lavaan_fits(result)), as.character(1:3))
    expect_true(all(vapply(cluster_lavaan_fits(result), is.null, logical(1))))
})

test_that("full constraints use fixed covariance df and the Wishart discrepancy", {
    d <- review_data()
    ref <- lavaan::cfa(review_model, d)
    result <- cluster_fit(d, "cluster", ref, constraint = "all", return_lavaan = TRUE)
    sigma <- lavaan::lavInspect(ref, "sigma.hat")
    expected <- vapply(1:3, function(j) {
        s <- stats::cov(d[d$cluster == j, paste0("y", 1:4)])
        99 * (as.numeric(determinant(sigma, logarithm = TRUE)$modulus) +
            sum(diag(solve(sigma, s))) -
            as.numeric(determinant(s, logarithm = TRUE)$modulus) - 4)
    }, numeric(1))
    expect_equal(result$chisq, expected, tolerance = 1e-8)
    expect_equal(result$df, rep(10, 3))
    expect_equal(pool_cluster_chisq(result)$df, 30 - 8)
    for (fit in cluster_lavaan_fits(result)) {
        expect_equal(unname(lavaan::lavInspect(fit, "sigma.hat")), unname(sigma))
    }
})

test_that("reference fits do not replace the data supplied in x", {
    d <- review_data()
    ref <- lavaan::cfa(review_model, d)
    x <- d[-c(1, 101), ]
    x$y1 <- x$y1 * 2
    x$y2[1] <- NA_real_
    result <- cluster_fit(x, "cluster", ref, return_lavaan = TRUE)
    expect_equal(result$n_j, c(98, 99, 100))
    for (j in 1:3) {
        actual <- lavaan::lavInspect(cluster_lavaan_fits(result)[[as.character(j)]], "data")
        expected <- as.matrix(stats::na.omit(x[x$cluster == j, paste0("y", 1:4)]))
        expect_equal(unname(actual), unname(expected), ignore_attr = TRUE)
    }
})

test_that("fit_function_args merge without duplicates and dots take precedence", {
    d <- review_data()
    result <- cluster_fit(d, "cluster", review_model,
        fit_function_args = list(likelihood = "normal", warn = FALSE),
        likelihood = "wishart", return_lavaan = TRUE)
    expect_identical(attr(result, "likelihood"), "wishart")
    expect_false(anyNA(result$chisq))
    expect_false(lavaan::lavInspect(cluster_lavaan_fits(result)[[1]], "options")$sample.cov.rescale)

    normal <- cluster_fit(d, "cluster", review_model,
        fit_function_args = list(likelihood = "normal", warn = FALSE))
    expect_identical(attr(normal, "likelihood"), "normal")
    expect_error(cluster_fit(d, "cluster", review_model,
                            fit_function_args = list(FALSE)), "unique, non-empty names")
})

test_that("NA fit_function_args names are rejected with the documented error", {
    d <- review_data()
    args <- list(likelihood = "normal")
    names(args)[1] <- NA
    expect_error(cluster_fit(d, "cluster", review_model, fit_function_args = args),
                 "unique, non-empty names")
})

test_that("missing cluster IDs are excluded before the reference fit", {
    d <- review_data()
    d$cluster[1] <- NA_integer_
    expect_warning(result <- cluster_fit(d, "cluster", review_model), "missing cluster IDs")
    expect_equal(result$n_j, c(99, 100, 100))
    expect_false(anyNA(result$cluster))
})

test_that("FIML sample sizes reflect cases retained with fixed exogenous variables", {
    d <- review_data()
    d$x <- seq_len(nrow(d)) / nrow(d)
    d$x[1] <- NA_real_
    model <- paste(review_model, "f ~ x", sep = "\n")
    result <- cluster_fit(d, "cluster", model, missing = "fiml", warn = FALSE,
                          return_lavaan = TRUE)
    expect_equal(result$n_j, c(99, 100, 100))
    expect_equal(result$n_j, unname(vapply(cluster_lavaan_fits(result),
        function(fit) lavaan::lavInspect(fit, "nobs"), numeric(1))))
    expect_false(lavaan::lavInspect(cluster_lavaan_fits(result)[[1]], "options")$baseline)
})

test_that("constrained fits require a converged reference", {
    d <- review_data()
    ref <- lavaan::cfa(review_model, d, control = list(iter.max = 1), warn = FALSE)
    expect_false(lavaan::lavInspect(ref, "converged"))
    expect_error(cluster_fit(d, "cluster", ref, constraint = "all"), "Reference model did not converge")
})

test_that("requested log-likelihood is enabled despite reference options", {
    d <- review_data()
    ref <- lavaan::cfa(review_model, d, loglik = FALSE)
    result <- cluster_fit(d, "cluster", ref, fit_measures = c("chisq", "aic", "logl"),
                          return_lavaan = TRUE)
    expect_true(all(is.finite(result$aic)))
    expect_true(all(is.finite(result$logl)))
    for (fit in cluster_lavaan_fits(result)) {
        expect_true(lavaan::lavInspect(fit, "options")$loglik)
    }
})

test_that("lavaan method preserves original cluster IDs", {
    d <- lavaan::Demo.twolevel[lavaan::Demo.twolevel$cluster <= 5, ]
    d$cluster <- paste0("site-", d$cluster * 10)
    m <- "level: 1\nf =~ y1 + y2 + y3 + y4\nlevel: 2\ny1 ~~ y2 + y3 + y4\ny2 ~~ y3 + y4\ny3 ~~ y4"
    ref <- lavaan::cfa(m, d, cluster = "cluster", se = "none", warn = FALSE)
    result <- cluster_fit(ref, return_lavaan = TRUE)
    expect_identical(result$cluster, paste0("site-", (1:5) * 10))
    expect_identical(names(cluster_lavaan_fits(result)), result$cluster)
})

test_that("reused equality-labeled parameters are counted once", {
    d <- review_data()
    ref <- lavaan::cfa("f =~ y1 + a*y2 + a*y3 + y4", d)
    metric <- cluster_fit(d, "cluster", ref, constraint = "loadings")
    all <- cluster_fit(d, "cluster", ref, constraint = "all")
    expect_equal(attr(metric, "n_constrained"), 2L)
    expect_equal(attr(all, "n_constrained"), 7L)
})

test_that("scaled pooling applies scaling only once in RMSEA", {
    x <- data.frame(n_j = c(50, 60), chisq.scaled = c(12, 14),
                    df.scaled = c(5, 5), chisq.scaling.factor = c(1.2, 1.3))
    result <- pool_cluster_chisq(x, use_swain = FALSE)
    # Absolute pooled RMSEA with J = 2: sqrt(2 * (26.08 - 10) / (10 * 108))
    expect_equal(result$rmsea, sqrt(2 * (26.08 - 10) / (10 * 108)))
    attr(x, "likelihood") <- "normal"
    expect_equal(pool_cluster_chisq(x, use_swain = FALSE)$rmsea,
                 sqrt(2 * (26.08 - 10) / (10 * 110)))
})

test_that("between-only variables do not enter within-level fits", {
    d <- lavaan::Demo.twolevel[lavaan::Demo.twolevel$cluster <= 10, ]
    d$z <- d$cluster / 10
    m <- "level: 1\nf =~ y1 + y2 + y3 + y4\nlevel: 2\ny1 ~~ y2 + y3 + y4\ny2 ~~ y3 + y4\ny3 ~~ y4\ny1 ~ z"
    ref <- lavaan::cfa(m, d, cluster = "cluster", se = "none", warn = FALSE)
    result <- cluster_fit(ref, return_lavaan = TRUE)
    expect_equal(attr(result, "P"), 4L)
    expect_equal(result$n_j, as.numeric(table(d$cluster)))
    for (fit in Filter(Negate(is.null), cluster_lavaan_fits(result))) {
        expect_setequal(lavaan::lavNames(fit, "ov"), paste0("y", 1:4))
    }
})

test_that("full FIML constraints retain reference covariance and local H1 means", {
    d <- review_data()
    d$y1[c(1, 101, 201)] <- NA_real_
    ref <- lavaan::cfa(review_model, d, missing = "fiml")
    result <- cluster_fit(d, "cluster", ref, constraint = "all", return_lavaan = TRUE)
    expect_equal(result$n_j, rep(100, 3))
    expect_equal(result$df, rep(10, 3))
    expect_false(anyNA(result$chisq))
    sigma <- lavaan::lavInspect(ref, "sigma.hat")
    for (j in 1:3) {
        fit <- cluster_lavaan_fits(result)[[j]]
        h1 <- lavaan::cfa(review_model, d[d$cluster == j, ], missing = "fiml",
                          likelihood = "wishart", se = "none")
        expect_equal(unname(lavaan::lavInspect(fit, "sigma.hat")), unname(sigma))
        expect_equal(lavaan::lavInspect(fit, "mean.ov"), lavaan::lavInspect(h1, "sampstat")$mean)
    }
})

test_that("pooling rejects unavailable scaling and excludes invalid factors", {
    x <- data.frame(chisq.scaled = c(12, 14, 16, 18), df.scaled = rep(5, 4))
    expect_error(pool_cluster_chisq(x), "requires 'chisq.scaling.factor'")
    x$chisq.scaling.factor <- c(1.2, NA, 0, Inf)
    pooled <- pool_cluster_chisq(x)
    expect_equal(pooled$n_clusters, 1L)
    expect_equal(pooled$chisq.scaled, 12)
    expect_equal(pooled$scaling.factor, 1.2)
})

test_that("pooling respects metadata when both families are present", {
    x <- data.frame(chisq = c(10, 12), df = c(5, 5),
                    chisq.scaled = c(8, 9), df.scaled = c(5, 5),
                    chisq.scaling.factor = c(1.2, 1.3))
    class(x) <- c("cluster_fit", "data.frame")
    attr(x, "chisq_family") <- list(chisq = "chisq", df = "df")
    expect_equal(pool_cluster_chisq(x, use_swain = FALSE)$chisq, 22)
    expect_equal(summary(x, chisq_col = "chisq", use_swain = FALSE)$chisq, 22)
})

test_that("saturated robust fits retain base statistics without a scaling factor", {
    d <- review_data()
    result <- cluster_fit(d, "cluster", "f =~ y1 + y2 + y3", estimator = "MLR")
    expect_equal(result$df.scaled, rep(0, 3))
    expect_true(all(result$admissible))
    pooled <- pool_cluster_chisq(result, use_swain = FALSE)
    expect_equal(pooled$chisq.scaled, 0)
    expect_true(is.na(pooled$p.value))
})

test_that("LRT corrects positive difference df when the larger model is saturated", {
    d <- review_data()
    restricted <- cluster_fit(d, "cluster", review_model, return_lavaan = TRUE)
    unrestricted <- cluster_fit(d, "cluster", paste(review_model, "y1 ~~ y2 + y3", sep = "\n"),
                                return_lavaan = TRUE)
    lrt <- cluster_lrt(restricted, unrestricted)
    expect_equal(lrt$df.diff, rep(2L, 3))
    expect_false(anyNA(lrt$chisq.diff.swain))
    expect_equal(lrt$chisq.diff, restricted$chisq, tolerance = 1e-7)
    expect_equal(summary(lrt, use_swain = FALSE), pool_cluster_chisq(lrt, use_swain = FALSE))
})

test_that("LRT uses stored df and rejects different datasets", {
    d <- review_data()
    restricted <- cluster_fit(d, "cluster", review_model, fit_measures = "srmr",
        swain_correction = FALSE, return_lavaan = TRUE)
    unrestricted <- cluster_fit(d, "cluster", paste(review_model, "y1 ~~ y2", sep = "\n"),
                                return_lavaan = TRUE)
    expect_equal(cluster_lrt(restricted, unrestricted)$df.diff, rep(1L, 3))
    d$y1[1] <- d$y1[1] + 1
    changed <- cluster_fit(d, "cluster", review_model, return_lavaan = TRUE)
    expect_error(cluster_lrt(changed, unrestricted), "different data")
})

test_that("pooled constrained LRT df matches the difference of omnibus df", {
    d <- review_data()
    ref <- lavaan::cfa(review_model, d)
    metric <- cluster_fit(d, "cluster", ref, constraint = "loadings", return_lavaan = TRUE)
    all <- cluster_fit(d, "cluster", ref, constraint = "all", return_lavaan = TRUE)
    lrt <- cluster_lrt(all, metric)
    pooled <- pool_cluster_chisq(lrt, use_swain = FALSE)
    expect_equal(pooled$df, pool_cluster_chisq(all, use_swain = FALSE)$df -
                     pool_cluster_chisq(metric, use_swain = FALSE)$df)
    expect_equal(attr(lrt, "n_constrained"), 5L)
})

test_that("filtering missing admissibility never creates synthetic NA rows", {
    x <- data.frame(cluster = 1:3, admissible = c(TRUE, NA, FALSE))
    class(x) <- c("cluster_fit", "data.frame")
    attr(x, "lavaan_fits") <- stats::setNames(rep(list(NULL), 3), as.character(1:3))
    result <- filter_clusters(x, verbose = FALSE)
    expect_identical(result$cluster, 1L)
    empty <- filter_clusters(x[-1, ], verbose = FALSE)
    expect_equal(nrow(empty), 0L)
    expect_identical(cluster_lavaan_fits(empty), structure(list(), names = character()))
})

test_that("invalid Swain and RMSEA inputs produce NA without numerical warnings", {
    expect_true(all(is.na(clustinvar:::.swain_correction_factor(c(11, Inf, 5),
                                                               c(100, 100, 1), 4))))
    expect_true(is.na(clustinvar:::.pooled_rmsea(12, 5, 0)))
    expect_true(is.na(clustinvar:::.swain_rmsea(12, 5, 100, c_hat = 0)))
    expect_true(clustinvar:::.needs_baseline_measures("baseline.chisq"))
})
