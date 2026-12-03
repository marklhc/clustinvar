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

test_that("raw-data fits identify clusters fully excluded by missing-data handling", {
    d <- review_data()
    d$cluster <- rep(c("first", "excluded", "last"), each = 100)
    d$y1[1L] <- NA_real_
    d$y1[d$cluster == "excluded"] <- NA_real_
    expect_warning(
        listwise <- cluster_fit(d, "cluster", review_model, missing = "listwise"),
        "excluded all usable observations.*excluded"
    )
    expect_identical(listwise$cluster, c("first", "last"))
    expect_identical(attr(listwise, "omitted_clusters"), "excluded")
    expect_equal(listwise$n_j, c(99, 100))
    pooled <- pool_cluster_chisq(listwise, use_swain = FALSE)
    expect_identical(attr(pooled, "included_clusters"), c("first", "last"))
    expect_equal(pooled$n_total, 199)

    # At lavaan's default ML settings, the explicit "default" alias is listwise.
    alias <- cluster_fit(d, "cluster", review_model, missing = "default", warn = FALSE)
    expect_identical(attr(alias, "omitted_clusters"), "excluded")

    ref <- lavaan::cfa(review_model, d, missing = "ml")
    d[d$cluster == "excluded", paste0("y", 1:4)] <- NA_real_
    expect_warning(
        fiml <- cluster_fit(d, "cluster", ref, missing = "ml", likelihood = "normal"),
        "excluded all usable observations.*excluded"
    )
    expect_identical(attr(fiml, "omitted_clusters"), "excluded")
    expect_equal(fiml$n_j, c(100, 100))
    expect_identical(attr(fiml[1L, ], "omitted_clusters"), "excluded")
    expect_equal(pool_cluster_chisq(fiml, use_swain = FALSE)$n_total, 200)
})

test_that("fitted references distinguish prior deletion from a known empty local cluster", {
    set.seed(19)
    d <- data.frame(id = rep(1:9, each = 12))
    signal <- rnorm(nrow(d)) + rnorm(9)[d$id]
    vars <- paste0("y", 1:3)
    d[vars] <- as.data.frame(matrix(rnorm(3 * nrow(d)), ncol = 3) + signal)
    variances <- "y1 ~~ y1\ny2 ~~ y2\ny3 ~~ y3"
    model <- paste("level: 1", variances, "level: 2", variances, sep = "\n")
    d$y1[d$id == 9] <- NA_real_
    listwise_ref <- lavaan::sem(model, d, cluster = "id", missing = "listwise")
    expect_warning(
        listwise <- cluster_fit(listwise_ref),
        "reference already excluded 12 observation.*cluster IDs.*unknown"
    )
    expect_equal(attr(listwise, "reference_prior_row_loss"), 12)
    expect_false(9 %in% listwise$cluster)

    fiml_ref <- lavaan::sem(model, d, cluster = "id", missing = "ml", warn = FALSE)
    local <- cluster_fit(fiml_ref, missing = "listwise", return_lavaan = TRUE,
                         warn = FALSE)
    j <- match(9, local$cluster)
    expect_false(is.na(j))
    expect_equal(local$n_j[j], 0)
    expect_false(local$admissible[j])
    expect_match(local$admissibility_note[j], "No usable observations")
    expect_true("9" %in% names(cluster_lavaan_fits(local)))
    expect_null(cluster_lavaan_fits(local)[["9"]])
    expect_equal(pool_cluster_chisq(local, use_swain = FALSE)$n_total, 96)

    d[d$id == 9, vars] <- NA_real_
    empty_ref <- lavaan::sem(model, d, cluster = "id", missing = "ml", warn = FALSE)
    empty <- cluster_fit(empty_ref, likelihood = "normal", warn = FALSE)
    expect_equal(attr(empty, "reference_prior_row_loss"), 12)
    expect_equal(empty$n_j[empty$cluster == 9], 0)
    expect_match(empty$admissibility_note[empty$cluster == 9], "No usable observations")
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

test_that("FIML reports a cluster lost to fixed-exogenous deletion", {
    d <- review_data()
    d$x <- seq_len(nrow(d)) / nrow(d)
    d$x[d$cluster == 3] <- NA_real_
    model <- paste(review_model, "f ~ x", sep = "\n")
    result <- cluster_fit(d, "cluster", model, missing = "ml", likelihood = "normal",
                          swain_correction = FALSE, warn = FALSE)
    expect_identical(attr(result, "omitted_clusters"), "3")
    expect_equal(result$n_j, c(100, 100))
    pooled <- pool_cluster_chisq(result, use_swain = FALSE)
    expect_identical(attr(pooled, "included_clusters"), c("1", "2"))
    expect_equal(pooled$n_total, 200)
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

test_that("ordinal reference refits preserve intercept identification and WLSMV tests", {
    d <- lavaan::HolzingerSwineford1939
    d$cluster <- rep(1:3, length.out = nrow(d))
    items <- paste0("x", 1:5)
    d[items] <- lapply(d[items], function(x) ordered(cut(x, 3)))
    model <- "f =~ x1 + x2 + x3 + x4 + x5"
    ref <- lavaan::cfa(model, d, ordered = items, estimator = "WLSMV")
    direct <- lavaan::cfa(model, subset(d, cluster == 1), ordered = items,
                         estimator = "WLSMV")
    measures <- c("chisq", "df", "chisq.scaled", "df.scaled")
    result <- cluster_fit(d, "cluster", ref, fit_measures = measures,
                          swain_correction = FALSE, return_lavaan = TRUE)
    expect_equal(unlist(result[result$cluster == 1, measures]),
                 c(lavaan::fitMeasures(direct, measures)), tolerance = 1e-7)
    ints <- subset(lavaan::parTable(cluster_lavaan_fits(result)[["1"]]),
                   op == "~1" & lhs %in% items)
    expect_equal(ints$free, rep(0L, length(items)))
    expect_equal(ints$est, rep(0, length(items)))
    expect_error(cluster_fit(d, "cluster", ref, constraint = "all"),
                 'constraint = "all".*not supported for ordinal')
})

review_fixed_covariance_syntax <- function(pe, include_variances = TRUE) {
    loadings <- subset(pe, op == "=~")
    covariances <- subset(pe, op == "~~")
    paste(c(paste(loadings$lhs[1], "=~",
                  paste(sprintf("%.17g*%s", loadings$est, loadings$rhs), collapse = " + ")),
            if (include_variances) sprintf("%s ~~ %.17g*%s",
                                           covariances$lhs, covariances$est, covariances$rhs)),
          collapse = "\n")
}

test_that("continuous reference refits preserve fixed and shared intercepts", {
    d <- lavaan::HolzingerSwineford1939
    d$cluster <- rep(1:3, length.out = nrow(d))
    cluster1 <- subset(d, cluster == 1)
    for (means in c("x1 ~ 0*1", "x1 + x2 ~ same*1")) {
        model <- paste("f =~ x1 + x2 + x3 + x4 + x5 + x6", means, sep = "\n")
        ref <- lavaan::cfa(model, d, ceq.simple = TRUE)
        pe <- lavaan::parameterEstimates(ref)
        for (constraint in c("none", "loadings", "all")) {
            local_syntax <- if (constraint == "none") model else paste(
                review_fixed_covariance_syntax(pe, include_variances = constraint == "all"),
                means, sep = "\n")
            direct <- lavaan::cfa(local_syntax, cluster1,
                likelihood = "wishart", ceq.simple = TRUE)
            result <- cluster_fit(d, "cluster", ref, constraint = constraint,
                                  swain_correction = FALSE, return_lavaan = TRUE)
            expect_equal(unlist(result[result$cluster == 1, c("chisq", "df")]),
                         c(lavaan::fitMeasures(direct, c("chisq", "df"))), tolerance = 1e-7)
            fit <- cluster_lavaan_fits(result)[["1"]]
            pt <- lavaan::parTable(fit)
            ints <- subset(pt, op == "~1" & lhs %in% c("x1", "x2"))
            if (means == "x1 ~ 0*1") {
                expect_equal(ints$free[ints$lhs == "x1"], 0L)
                expect_equal(ints$est[ints$lhs == "x1"], 0)
            } else {
                expect_gt(ints$free[1], 0L)
                expect_equal(ints$free[1], ints$free[2])
                expect_equal(ints$est[1], ints$est[2])
            }
            if (constraint != "none") {
                loadings <- subset(pt, op == "=~")
                expect_true(all(loadings$free == 0L))
                expect_equal(loadings$est, subset(pe, op == "=~")$est, tolerance = 1e-12)
            }
            if (constraint == "all") {
                expect_equal(lavaan::lavInspect(fit, "mean.ov"),
                             lavaan::lavInspect(direct, "mean.ov"), tolerance = 1e-6)
                expect_equal(lavaan::lavInspect(fit, "cov.ov"),
                             lavaan::lavInspect(ref, "cov.ov"), tolerance = 1e-12)
            }
        }
    }
})

test_that("automatically fixed continuous within-level intercepts become local means", {
    d <- lavaan::Demo.twolevel
    model <- "f =~ y1 + y2 + y3 + y4"
    mcfa <- paste("level: 1", model, "level: 2",
                  "y1 ~~ y2 + y3 + y4", "y2 ~~ y3 + y4", "y3 ~~ y4", sep = "\n")
    ref <- lavaan::cfa(mcfa, d, cluster = "cluster", se = "none")
    within <- subset(lavaan::parameterEstimates(ref), level == 1)
    d16 <- subset(d, cluster == 16)
    vars <- paste0("y", 1:4)
    for (constraint in c("none", "all")) {
        local_syntax <- if (constraint == "none") model else
            review_fixed_covariance_syntax(within)
        direct <- lavaan::cfa(local_syntax, d16, likelihood = "wishart", meanstructure = TRUE)
        result <- cluster_fit(d16, "cluster", ref, constraint = constraint,
                              swain_correction = FALSE, return_lavaan = TRUE)
        expect_equal(unlist(result[, c("chisq", "df")]),
                     c(lavaan::fitMeasures(direct, c("chisq", "df"))), tolerance = 1e-7)
        fit <- cluster_lavaan_fits(result)[["16"]]
        expect_equal(c(lavaan::lavInspect(fit, "mean.ov")), colMeans(d16[vars]))
    }
})

test_that("automatically fixed single-level intercepts are not within-level means", {
    d <- review_data()
    ref <- lavaan::cfa(review_model, d, meanstructure = TRUE, int.ov.free = FALSE)
    direct <- lavaan::cfa(review_model, subset(d, cluster == 1),
                         likelihood = "wishart", meanstructure = TRUE, int.ov.free = FALSE)
    result <- cluster_fit(d, "cluster", ref, swain_correction = FALSE,
                          return_lavaan = TRUE)
    expect_equal(result$chisq[1], unname(lavaan::fitMeasures(direct, "chisq")), tolerance = 1e-7)
    ints <- subset(lavaan::parTable(cluster_lavaan_fits(result)[["1"]]), op == "~1")
    expect_true(all(ints$user == 0L & ints$free == 0L & ints$est == 0))
})

test_that("fixing a pooled loading does not break its simple equality with an intercept", {
    d <- review_data()
    model <- "f =~ y1 + a*y2 + y3 + y4\ny2 ~ a*1"
    ref <- lavaan::cfa(model, d, ceq.simple = TRUE)
    result <- cluster_fit(d, "cluster", ref, constraint = "loadings",
                          return_lavaan = TRUE, swain_correction = FALSE)
    pe <- lavaan::parameterEstimates(ref)
    tied <- subset(pe, label == "a")$est[1]
    syntax <- paste(review_fixed_covariance_syntax(pe, include_variances = FALSE),
                    sprintf("y2 ~ %.17g*1", tied), sep = "\n")
    direct <- lavaan::cfa(syntax, subset(d, cluster == 1), likelihood = "wishart")
    expect_equal(unlist(result[result$cluster == 1, c("chisq", "df")]),
                 c(lavaan::fitMeasures(direct, c("chisq", "df"))), tolerance = 1e-7)
    fixed <- subset(lavaan::parTable(cluster_lavaan_fits(result)[["1"]]), label == "a")
    expect_equal(fixed$free, c(0L, 0L))
    expect_equal(fixed$est, rep(tied, 2))
    expect_error(cluster_fit(d, "cluster", ref, constraint = "all"),
                 "cannot separate restrictions linking local intercepts")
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

test_that("cluster_fit column projections retain pooled inference metadata", {
    frame <- data.frame(cluster = c("a", "b", "c"), n_j = c(80, 100, 120),
                        chisq = c(24, 20, 16), df = 5L, extra = FALSE)
    x <- structure(frame, class = c("cluster_fit", "data.frame"),
                   constraint = "loadings", n_constrained = 3L, likelihood = "normal")
    keep <- c("chisq", "df", "n_j")
    full <- pool_cluster_chisq(x, use_swain = FALSE)
    expect_equal(full$df, 12)
    expect_equal(full$p.value, pchisq(60, 12, lower.tail = FALSE))
    expect_equal(full$rmsea, sqrt(3 * (60 - 12) / (300 * 12)))
    for (y in list(x[keep], x[, keep])) {
        expect_s3_class(y, "cluster_fit")
        expect_identical(names(y), keep)
        expect_identical(attr(y, "likelihood"), "normal")
        expect_identical(attr(y, "n_constrained"), 3L)
        expect_identical(pool_cluster_chisq(y, use_swain = FALSE), full)
    }
    expect_identical(x[["chisq"]], x[, "chisq"])
    expect_identical(x[1L, "chisq"], frame[1L, "chisq"])
    expect_s3_class(x[, "chisq", drop = FALSE], "cluster_fit")
    expect_false(is.data.frame(x[1L, , drop = TRUE]))
})

test_that("cluster_fit row subsetting aligns trustworthy row metadata", {
    x <- structure(data.frame(cluster = c("a", "b", "c"), df = rep(5L, 3),
                              row.names = c("first", "second", "third")),
                   class = c("cluster_fit", "data.frame"), n_constrained = 3L,
                   lavaan_fits = list(c = "fit-c", a = NULL, b = "fit-b"),
                   provenance = list("prov-a", "prov-b", "prov-c"),
                   robust_test = list(a = "test-a", b = "test-b", c = "test-c"),
                   test_components = list("wrong-length"))
    # Permit base row-name partial matching and keep a named NULL entry.
    y <- x[c("thi", "fir"), , drop = FALSE]
    expect_identical(y$cluster, c("c", "a"))
    expect_identical(rownames(y), c("third", "first"))
    expect_identical(attr(y, "n_constrained"), 3L)
    expect_identical(cluster_lavaan_fits(y), list(c = "fit-c", a = NULL))
    expect_identical(attr(y, "provenance"), list("prov-c", "prov-a"))
    expect_identical(attr(y, "robust_test"), list(c = "test-c", a = "test-a"))
    expect_identical(attr(y, "test_components"), list())
    projected <- x["df"][c(3L, 1L), , drop = FALSE]
    expect_identical(cluster_lavaan_fits(projected), cluster_lavaan_fits(y))
    selected <- filter_clusters(y, clusters = "a", verbose = FALSE)
    expect_identical(attr(selected, "provenance"), list("prov-a"))
    expect_identical(attr(selected, "robust_test"), list(a = "test-a"))
    expect_identical(cluster_lavaan_fits(selected), list(a = NULL))
    attr(x, "test_components") <- list(b = "component-b", c = "component-c")
    expect_identical(attr(x[c(3, 1), ], "test_components"), list(c = "component-c"))
})

test_that("scaled pooling still sees shifted tests after column projection", {
    x <- structure(
        data.frame(cluster = "a", n_j = 100L, chisq.scaled = 12, df.scaled = 4L,
                   chisq.scaling.factor = 1.5),
        class = c("cluster_fit", "data.frame"),
        robust_test = list(a = list(test = "scaled.shifted"))
    )
    cols <- setdiff(names(x), "cluster")
    for (y in list(x[cols], x[, cols], x[cols][1L, ])) {
        expect_error(pool_cluster_chisq(y, use_swain = FALSE), "scaled-and-shifted")
    }
})

test_that("default pooling uses one constraint adjustment for all indices", {
    dat <- data.frame(cluster = c("a", "b"), n_j = c(80, 120),
                      chisq = c(15, 30), df = 5L,
                      baseline.chisq = c(100, 150), baseline.df = 12L)
    frame <- structure(dat, n_constrained = 3L, likelihood = "normal")
    y <- pool_cluster_chisq(frame, use_swain = FALSE, fit_indices = c("cfi", "tli"))
    expect_equal(y$df, 7)
    expect_equal(y$p.value, pchisq(45, 7, lower.tail = FALSE))
    expect_equal(y$rmsea, sqrt(2 * (45 - 7) / (200 * 7)))
    expect_equal(y$cfi, 1 - (45 - 7) / (250 - 24))
    expect_equal(y$tli, 1 - ((45 - 7) / 7) / ((250 - 24) / 24))

    frame$chisq.scaled <- c(10, 20)
    frame$df.scaled <- c(5L, 5L)
    frame$chisq.scaling.factor <- c(1, 2)
    scaled <- pool_cluster_chisq(frame, use_swain = FALSE, chisq_col = "chisq.scaled")
    expect_equal(scaled$scaling.factor, 1.5)
    expect_equal(scaled$chisq.scaled, 50 / 1.5)
    expect_equal(scaled$df, 7)
    expect_equal(scaled$p.value, pchisq(50 / 1.5, 7, lower.tail = FALSE))

    legacy <- structure(dat, class = c("cluster_fit", "data.frame"))
    expect_equal(pool_cluster_chisq(legacy, use_swain = FALSE)$df, 10)
    attr(legacy, "constraint") <- "loadings"
    expect_error(pool_cluster_chisq(legacy, use_swain = FALSE), "valid `n_constrained`")
    for (bad in list(NA_real_, Inf, -1L, 0.5, c(1, 2), matrix(1), "3")) {
        attr(legacy, "n_constrained") <- bad
        expect_error(pool_cluster_chisq(legacy, use_swain = FALSE), "valid `n_constrained`")
    }
})

test_that("filter validation is independent of verbosity and precedes masking", {
    x <- structure(data.frame(cluster = 1:3, admissible = c(TRUE, FALSE, TRUE),
                              rmsea = c(0.03, 0.08, 0.12), pvalue = c(0.8, 0.1, 0.01)),
                   class = c("cluster_fit", "data.frame"))
    for (verbose in c(TRUE, FALSE)) {
        for (arg in c("rmsea_cutoff", "p_cutoff")) {
            for (bad in list(NA_real_, NaN, Inf, c(0.05, 0.1), numeric(),
                             1 + 0i, "0.05", TRUE, matrix(0.05))) {
                args <- list(x = x, verbose = verbose)
                args[[arg]] <- bad
                expect_error(do.call(filter_clusters, args), paste0("`", arg, "`"))
            }
        }
        for (bad in list(NULL, NA, c(TRUE, FALSE), 1, "TRUE", matrix(TRUE))) {
            expect_error(filter_clusters(x, admissible = bad, verbose = verbose),
                         "`admissible` must be TRUE or FALSE")
        }
    }
    expect_identical(filter_clusters(x, rmsea_cutoff = 0.10, p_cutoff = 0.05,
                                     verbose = FALSE)$cluster, 1L)
    for (bad in list(NULL, NA, c(TRUE, FALSE), 1, "TRUE", matrix(TRUE))) {
        expect_error(filter_clusters(x, verbose = bad, clusters = "unknown"),
                     "`verbose` must be TRUE or FALSE")
    }
    # Legacy objects without the column, and extra positional args, still work.
    legacy <- x[c("cluster", "rmsea", "pvalue")]
    expect_identical(filter_clusters(legacy, TRUE, NULL, NULL, FALSE, "bogus")$cluster, 1:3)
    expect_identical(filter_clusters(legacy, verbose = FALSE, clusters = 2)$cluster, 2L)
})

test_that("cluster_fit rejects weights before raw fitters and reference refits", {
    d <- review_data()
    d$w <- seq_len(nrow(d)) + nrow(d)
    sentinel <- function(...) stop("sentinel fitter reached")
    message <- "Sampling weights are not supported.*unweighted reference"
    for (key in c("sampling.weights", "sampling_weights")) {
        weighted <- stats::setNames(list("w"), key)
        null <- stats::setNames(list(NULL), key)
        raw <- list(x = d, cluster = "cluster", model = review_model)
        expect_error(do.call(cluster_fit, c(raw, list(fit_function = sentinel), weighted)), message)
        expect_error(do.call(cluster_fit, c(raw, list(fit_function = sentinel,
                                               fit_function_args = weighted))), message)
        expect_error(do.call(cluster_fit, c(raw, list(fit_function = sentinel,
                                               fit_function_args = weighted), null)),
                     "sentinel fitter reached")
        unweighted <- do.call(cluster_fit, c(raw, list(fit_function_args = weighted), null))
        expect_false(anyNA(unweighted$chisq))
        ml_ref <- test_demo_reference(se = "none")
        expect_error(do.call(cluster_fit, c(list(x = ml_ref), weighted)), message)
        expect_error(do.call(cluster_fit, c(list(x = test_demo_data(), cluster = "cluster",
                                                model = ml_ref), weighted)), message)
    }
    expect_error(cluster_fit(d, "cluster", review_model, fit_function = sentinel,
                             fit_function_args = list(sampling_weights = "w"),
                             sampling.weights = NULL), message)

    weighted_ref <- lavaan::cfa(review_model, d, sampling.weights = "w")
    expect_true(length(weighted_ref@Data@sampling.weights) > 0L)
    expect_error(cluster_fit(weighted_ref, sampling.weights = NULL), message)
    expect_error(cluster_fit(d, "cluster", weighted_ref, sampling.weights = NULL), message)
    n_calls <- 0L
    custom <- function(...) {
        n_calls <<- n_calls + 1L
        weighted_ref
    }
    expect_error(cluster_fit(d, "cluster", review_model, fit_function = custom), message)
    expect_identical(n_calls, 1L)
})
