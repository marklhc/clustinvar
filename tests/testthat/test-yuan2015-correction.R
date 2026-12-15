test_that("the 2015 factor uses Wishart scaling and effective covariance dimension", {
    # The arithmetic helper permits out-of-range research evaluations.
    expect_equal(.yuan2015_correction_factor(2, 20, 4), (20 - 3.849) / 19)
    expect_equal(.yuan2015_correction_factor(3, 50, 4), (50 - 3.846) / 49)
    expect_true(all(is.na(.yuan2015_correction_factor(
        c(0, 11, 2, 2), c(50, 50, 3, Inf), 4))))
    expect_equal(.yuan2015_correction_factor(2.5, 50, 4), (50 - 3.8475) / 49)
    # Yuan, Tian & Yanagihara (2015), Table 8 model M1 (reported rounding).
    expect_equal(round(355.700 * .yuan2015_correction_factor(242, 145, 24), 3), 330.458)

    d <- lavaan::HolzingerSwineford1939
    d$x3[1] <- NA_real_
    model <- "f =~ x1 + a*x2 + a*x3 + x4"
    fit <- function(...) suppressWarnings(cluster_fit(d, "school", model, warn = FALSE, ...))
    out <- fit(small_sample_correction = "yuan2015", meanstructure = TRUE,
               return_lavaan = TRUE)
    alias <- fit(small_sample_correction = "yuan", meanstructure = TRUE)
    expect_identical(lapply(alias, identity), lapply(out, identity))
    expect_identical(attr(alias, "yuan2015_records"), attr(out, "yuan2015_records"))
    base <- fit(small_sample_correction = "none", meanstructure = TRUE)
    expect_equal(out$chisq, base$chisq)
    expect_identical(out$admissible, base$admissible)
    expect_equal(sum(out$n_j), nrow(d) - 1L)
    expect_equal(out$df, rep(3, nrow(out)))
    expect_equal(out$c.yuan2015, (out$n_j - 3.846) / (out$n_j - 1))
    # Independently reconstruct F_ML from the unbiased data covariance.
    discrepancy <- vapply(seq_len(nrow(out)), function(i) {
        z <- d[d$school == out$cluster[i], paste0("x", 1:4)]
        S <- stats::cov(stats::na.omit(z))
        Sigma <- lavaan::fitted.values(cluster_lavaan_fits(out)[[i]])$cov
        scaled <- solve(Sigma, S)
        sum(diag(scaled)) - as.numeric(determinant(scaled, logarithm = TRUE)$modulus) - 4
    }, numeric(1))
    expect_equal(out$chisq.yuan2015, (out$n_j - 3.846) * discrepancy)
    expect_equal(out$pvalue.yuan2015, stats::pchisq(out$chisq.yuan2015, 3, lower.tail = FALSE))
    expect_equal(out$pvalue.yuan2015.adj, stats::p.adjust(out$pvalue.yuan2015, "BH"))
    expect_equal(out$rmsea.yuan2015, sqrt(pmax(out$chisq.yuan2015 / 3 - 1, 0) / (out$n_j - 1)))
    expect_false(any(c("chisq.yuan2005", "chisq.swain") %in% names(out)))
    expect_equal(fit(small_sample_correction = "yuan2015",
                     fit_measures = "chisq.yuan2015")$chisq.yuan2015, out$chisq.yuan2015,
                 tolerance = 1e-5)
})

test_that("moment fits warn once and pooling includes below-guidance verified fits", {
    z <- lavaan::HolzingerSwineford1939[paste0("x", 1:4)]
    S <- stats::cov(z)
    model <- "f =~ x1 + x2 + x3 + x4"
    messages <- character()
    out <- withCallingHandlers(cluster_fit(
        model = model, sample.cov = list(low = S, at = S, above = S),
        sample.nobs = c(low = 49, at = 50, above = 75), small_sample_correction = "yuan2015"),
        warning = function(w) {
            messages <<- c(messages, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    expect_length(messages, 1)
    expect_match(messages, "3 cluster.*low, at, above")
    expect_equal(out$c.yuan2015, (out$n_j - 3.849) / (out$n_j - 1))
    expect_true(out$admissible[1])
    expect_match(out$note[1], "retained N is below")
    expect_match(out$note[2], "extrapolation")
    pool <- function(x = out, ...) pool_cluster_chisq(x, use_swain = FALSE,
        chisq_col = "chisq.yuan2015", ...)
    pooled <- pool()
    expect_identical(attr(pooled, "included_clusters"), c("low", "at", "above"))
    expect_equal(pooled$chisq.yuan2015, sum(out$chisq.yuan2015))
    expect_equal(pooled$p.value, stats::pchisq(pooled$chisq.yuan2015, 6, lower.tail = FALSE))
    expect_match(attr(pooled, "p_value_note"), "nominal")
    expect_equal(pooled$rmsea, sqrt(3 * max(pooled$chisq.yuan2015 - 6, 0) /
        (6 * (sum(out$n_j) - 3))))
    expect_equal(pool(out[3:2, c("df", "n_j", "chisq.yuan2015")])$chisq.yuan2015,
                 sum(out$chisq.yuan2015[3:2]))
    projected <- unserialize(serialize(out[c(3, 1, 2), c("df", "n_j", "chisq.yuan2015")], NULL))
    expect_identical(attr(pool(projected), "included_clusters"), c("above", "low", "at"))
    expect_null(attr(pool(projected), "yuan2015_omitted"))
    expect_equal(pool_cluster_chisq(out)$chisq, sum(out$chisq))
    expect_error(pool_cluster_chisq(out, chisq_col = "chisq.yuan2015"), "use_swain")
    expect_true(is.finite(pool(rmsea_ci = TRUE)$rmsea.ci.upper))
    expect_error(pool(as.data.frame(out)), "verified cluster_fit")
    old <- out
    attr(old, "yuan2015_records") <- stats::setNames(lapply(seq_len(nrow(out)), function(i) {
        c(chisq = out$chisq.yuan2015[i], df = out$df[i], n = out$n_j[i],
          raw = out$chisq[i], admissible = as.numeric(out$admissible[i]))
    }), out$cluster)
    expect_equal(pool(old)$chisq.yuan2015, pooled$chisq.yuan2015)
    changed <- out
    changed$n_j[2] <- 60
    expect_error(pool(changed), "match their verified")
    changed <- out
    changed$n_j <- as.character(changed$n_j)
    expect_error(pool(changed), "match their verified")
    changed <- out
    changed$chisq.yuan2015[2] <- NA_real_
    expect_error(pool(changed), "match their verified")
    changed <- out
    records <- attr(changed, "yuan2015_records")
    names(records)[1] <- "at"
    attr(changed, "yuan2015_records") <- records
    expect_error(pool(changed), "unique IDs")
    expect_error(pool(changed, clusters = c("at", "above")), "unique IDs")
    expect_error(pool(out[c(2, 2), ]), "unique IDs")
    expect_error(pool(out[c(1, 1, 2), ]), "unique IDs")

    filter <- function(x = out, ...) filter_clusters(x, p_cutoff = 0, verbose = FALSE, ...)
    expect_identical(filter()$cluster, out$cluster)
    expect_identical(filter()$pvalue.yuan2015.adj, out$pvalue.yuan2015.adj)
    expect_false("p_value_family" %in% names(formals(filter_clusters)))
    cutoff <- mean(c(out$pvalue[2], out$pvalue.yuan2015[2]))
    expect_lt(out$pvalue[2], cutoff)
    expect_identical(filter_clusters(out, clusters = "at", p_cutoff = cutoff,
                                      verbose = FALSE)$cluster, "at")

    rescaled <- cluster_fit(model = model, sample.cov = S, sample.nobs = 75,
        sample.cov.rescale = TRUE, small_sample_correction = "yuan2015")
    expect_match(rescaled$note, "unrescaled")
    expect_true(is.na(rescaled$chisq.yuan2015))
})

test_that("Yuan2015 shares Swain families without correcting restricted means", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    fit <- function(model = "f =~ x1 + x2 + x3 + x4", ...) {
        suppressWarnings(cluster_fit(d, "school", model, warn = FALSE,
            small_sample_correction = "yuan2015", ...))
    }
    normal <- fit(likelihood = "normal")
    complete <- fit(missing = "ml", likelihood = "normal")
    expect_equal(normal$chisq.yuan2015, complete$chisq.yuan2015, tolerance = 1e-5)
    expect_equal(normal$chisq.yuan2015, fit()$chisq.yuan2015, tolerance = 1e-5)
    pooled_complete <- pool_cluster_chisq(complete, chisq_col = "chisq.yuan2015",
                                          use_swain = FALSE, rmsea_ci = TRUE)
    expect_true(is.finite(pooled_complete$rmsea.ci.upper))
    for (est in c("MLR", "MLM", "MLMV", "MLMVS")) {
        scaled <- fit(estimator = est, fit_measures = c("chisq.scaled", "rmsea.scaled", "rmsea.robust"))
        expect_true(all(is.finite(scaled$chisq.scaled.yuan2015)))
        if (est == "MLMVS") expect_true(any(scaled$df.scaled != scaled$df))
        expect_equal(scaled$c.yuan2015,
            .yuan2015_correction_factor(scaled$df.scaled, scaled$n_j, 4))
        expect_equal(scaled$chisq.scaled.yuan2015, scaled$chisq.scaled * scaled$c.yuan2015)
        expect_equal(scaled$chisq.yuan2015, scaled$chisq *
            .yuan2015_correction_factor(scaled$df, scaled$n_j, 4))
        expect_equal(scaled$pvalue.scaled.yuan2015,
            stats::pchisq(scaled$chisq.scaled.yuan2015, scaled$df.scaled, lower.tail = FALSE))
        expect_equal(scaled$pvalue.scaled.yuan2015.adj, stats::p.adjust(scaled$pvalue.scaled.yuan2015, "BH"))
        expect_match(scaled$note, "heuristic", all = TRUE)
        if (est %in% c("MLMV", "MLMVS")) {
            expect_true(all(is.na(scaled$rmsea.robust.yuan2015)))
            expect_match(scaled$note, "rmsea.robust.yuan2015 unavailable", fixed = TRUE, all = TRUE)
            swain <- cluster_fit(d, "school", model, estimator = est, warn = FALSE,
                fit_measures = c("chisq.scaled", "rmsea.scaled", "rmsea.robust", "rmsea"))
            expect_equal(swain$rmsea.robust, scaled$rmsea.robust)
            expect_true(all(is.na(swain$rmsea.robust.swain)))
            expect_match(swain$note, "rmsea.robust.swain unavailable", fixed = TRUE, all = TRUE)
            expect_true(all(is.finite(swain$rmsea.scaled.swain) & is.finite(swain$rmsea.swain)))
        } else {
            expect_true(all(is.finite(scaled$rmsea.robust.yuan2015)))
        }
        expect_true(all(is.finite(scaled$rmsea.scaled.yuan2015)))
    }
    restricted <- fit(paste(model, "x1 ~ 0*1", sep = "\n"), meanstructure = TRUE)
    expect_true(all(is.na(restricted$chisq.yuan2015)))
    expect_match(restricted$note, "restrictions on the observed means", all = TRUE)
    saturated <- fit("f =~ x1 + x2 + x3")
    expect_true(all(is.na(saturated$chisq.yuan2015)))
    expect_match(saturated$note, "df = 0", all = TRUE)
    expect_true(all(is.finite(fit(constraint = "loadings")$chisq.yuan2015)))
    expect_equal(fit(fit_measures = "rmsea.yuan2015")$rmsea.yuan2015, fit()$rmsea.yuan2015)
})

test_that("invariance reports Yuan 2015 for fresh and stored configural fits", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    fit <- function(...) cluster_invariance(d, "school", model, ...)
    cfg <- fit(small_sample_correction = "yuan", return_lavaan = FALSE)$configural
    explicit <- fit(small_sample_correction = "yuan2015", return_lavaan = FALSE)$configural
    expect_identical(lapply(cfg, identity), lapply(explicit, identity))
    expect_identical(attr(cfg, "yuan2015_records"), attr(explicit, "yuan2015_records"))
    expect_true(all(is.finite(cfg$chisq.yuan2015)))
    expect_equal(cfg$chisq.yuan2015, cfg$chisq * cfg$c.yuan2015)
    expect_identical(cfg$pvalue.yuan2015.adj, stats::p.adjust(cfg$pvalue.yuan2015, "BH"))
    expect_identical(cluster_invariance(cfg, small_sample_correction = "yuan",
        adjust = NULL)$configural, cfg)
    attr(cfg, "yuan2015_records") <- NULL
    expect_error(cluster_invariance(cfg, small_sample_correction = "yuan"),
        "Yuan 2015 columns and records")

    vars <- paste0("x", 1:4)
    S <- stats::cov(d[vars])
    moments <- cluster_invariance(model = model, sample.cov = list(low = S, at = S),
        sample.nobs = c(low = 20, at = 50), small_sample_correction = "yuan")$configural
    expect_equal(moments$c.yuan2015, c((20 - 3.849) / 19, (50 - 3.849) / 49))
    expect_match(moments$note[1], "retained N is below")
})

test_that("the size gate uses twice the observed dimension when it exceeds 50", {
    p <- 26
    vars <- paste0("y", seq_len(p))
    S <- matrix(0.49, p, p, dimnames = list(vars, vars))
    diag(S) <- 1
    S[1, 2] <- S[2, 1] <- 0.51
    expect_warning(out <- cluster_fit(model = paste("f =~", paste(vars, collapse = " + ")),
        sample.cov = list(low = S, at = S), sample.nobs = c(low = 51, at = 52),
        small_sample_correction = "yuan2015"), "1 cluster.*IDs: low")
    expect_match(out$note[1], "retained N is below")
    expect_identical(out$note[2], "")
    expect_true(is.finite(out$chisq.yuan2015[1]))
    expect_equal(out$c.yuan2015[2], (52 - 2.381 - 0.367 * p) / 51)
})

test_that("raw, moment and fitted-reference paths agree for a local Heywood fit", {
    d <- lavaan::Demo.twolevel
    d$big <- ceiling(d$cluster / 10)
    vars <- paste0("y", 1:4)
    i <- d$big == 1L
    z <- as.matrix(d[i, vars])
    S <- tcrossprod(c(.95, .55, .55, .55)) + diag(c(-.1, .7, .7, .7))
    S[2, 3] <- S[3, 2] <- S[2, 3] + .02
    # Impose the deterministic covariance but preserve cluster means.
    d[i, vars] <- sweep(scale(z, scale = FALSE) %*% solve(chol(stats::cov(z)), chol(S)),
                        2L, colMeans(z), "+")
    within <- "fw =~ y1 + y2 + y3 + y4"
    model <- "level: 1
        fw =~ y1 + y2 + y3 + y4
        level: 2
        fb =~ y1 + y2 + y3 + y4"
    ref <- lavaan::cfa(model, d, cluster = "big", warn = FALSE)
    out <- cluster_fit(ref, small_sample_correction = "yuan2015", warn = FALSE)
    base <- cluster_fit(ref, small_sample_correction = "none", warn = FALSE)
    raw <- cluster_fit(d[d$big <= 2, ], "big", within, small_sample_correction = "yuan2015",
                       warn = FALSE)
    by_cluster <- split(d[d$big <= 2, vars], d$big[d$big <= 2])
    moment <- cluster_fit(model = within, sample.cov = lapply(by_cluster, stats::cov),
        sample.nobs = vapply(by_cluster, nrow, integer(1)), small_sample_correction = "yuan2015",
        warn = FALSE)
    expect_identical(attr(out, "constraint"), "none")
    expect_equal(out$df, rep(2, nrow(out)))
    expect_equal(out$c.yuan2015, (out$n_j - 3.849) / (out$n_j - 1))
    expect_equal(out$chisq, base$chisq)
    expect_identical(out$admissibility_note, base$admissibility_note)
    expect_identical(out$admissible, base$admissible)
    for (x in list(out[1:2, ], raw, moment)) {
        expect_identical(x$admissible, c(FALSE, TRUE))
        expect_equal(x$chisq, out$chisq[1:2], tolerance = 1e-6)
        expect_equal(x$chisq.yuan2015, out$chisq.yuan2015[1:2], tolerance = 1e-6)
        expect_true(is.finite(x$chisq.yuan2015[1]))
        expect_true(is.finite(x$pvalue.yuan2015[1]))
        expect_match(x$note[1], "inadmissible.*extrapolation")
        projected <- x[setdiff(names(x), c("cluster", "admissible"))]
        pooled <- pool_cluster_chisq(projected, chisq_col = "chisq.yuan2015",
                                     use_swain = FALSE)
        expect_identical(attr(pooled, "included_clusters"), c("1", "2"))
        expect_null(attr(pooled, "yuan2015_omitted"))
        expect_identical(attr(pooled, "yuan2015_inadmissible"), "1")
        expect_match(attr(pooled, "pooling_note"), "inadmissible.*extrapolation")
    }

    ref_ridge <- lavaan::cfa(model, d, cluster = "big", warn = FALSE,
                            ridge = TRUE, ridge.constant = .01)
    ridge_fits <- list(
        cluster_fit(ref_ridge, small_sample_correction = "yuan2015", warn = FALSE),
        cluster_fit(d[d$big == 2, ], "big", within, small_sample_correction = "yuan2015",
                    ridge = TRUE, ridge.constant = .01, warn = FALSE),
        cluster_fit(model = within, sample.cov = stats::cov(by_cluster[[2]]),
                    sample.nobs = nrow(by_cluster[[2]]), small_sample_correction = "yuan2015",
                    ridge = TRUE, ridge.constant = .01, warn = FALSE))
    for (x in ridge_fits) {
        expect_true(all(is.na(x$chisq.yuan2015)))
        expect_true(all(is.finite(x$chisq[x$admissible])))
        expect_match(x$note[x$admissible], "unmodified sample covariance.*ridge", all = TRUE)
    }
    ref_std <- lavaan::cfa(model, d, cluster = "big", warn = FALSE, std.ov = TRUE)
    standardized <- cluster_fit(ref_std, small_sample_correction = "yuan2015",
                                std.ov = FALSE, warn = FALSE)
    expect_true(all(is.na(standardized$chisq.yuan2015)))
    expect_match(standardized$note, "unstandardized retained reference data", all = TRUE)
})

test_that("Yuan 2015 includes verified inadmissible Demo.twolevel clusters", {
    ids <- c("1", "2", "5", "6", "9")
    d <- lavaan::Demo.twolevel[lavaan::Demo.twolevel$cluster %in% ids, ]
    model <- "f =~ y1 + y2 + y3 + y4"
    out <- suppressWarnings(cluster_fit(d, "cluster", model, warn = FALSE,
        small_sample_correction = "yuan"))
    expect_identical(as.character(out$cluster), ids)
    expect_identical(out$admissible, rep(FALSE, length(ids)))
    for (column in c("chisq.yuan2015", "pvalue.yuan2015", "c.yuan2015")) {
        expect_true(all(is.finite(out[[column]])))
    }
    expect_match(out$note, "inadmissible.*extrapolation", all = TRUE)

    pooled <- pool_cluster_chisq(out, chisq_col = "chisq.yuan2015", use_swain = FALSE)
    expect_equal(pooled$chisq.yuan2015, sum(out$chisq.yuan2015))
    expect_identical(attr(pooled, "included_clusters"), ids)
    expect_identical(attr(pooled, "yuan2015_inadmissible"), ids)
    expect_null(attr(pooled, "yuan2015_omitted"))
    expect_match(attr(pooled, "pooling_note"), "inadmissible.*extrapolation.*5 of 5 contributors")
    expect_output(print(pooled), "Pooling note:.*inadmissible.*extrapolation")

    expect_equal(nrow(filter_clusters(out, verbose = FALSE)), 0L)
    expect_identical(filter_clusters(out, admissible = FALSE, verbose = FALSE)$cluster,
                     out$cluster)
    i <- match("5", ids)
    expect_gt(out$pvalue.yuan2015[i], out$pvalue[i])
    cutoff <- mean(c(out$pvalue.yuan2015[i], out$pvalue[i]))
    expect_identical(filter_clusters(out, clusters = "5", admissible = FALSE,
        p_cutoff = cutoff, verbose = FALSE)$cluster, out$cluster[i])
    expect_equal(nrow(filter_clusters(out, clusters = "5", admissible = FALSE,
        p_cutoff = mean(c(out$pvalue.yuan2015[i], 1)), verbose = FALSE)), 0L)

    cfg <- suppressWarnings(cluster_invariance(d, "cluster", model,
        small_sample_correction = "yuan", return_lavaan = TRUE))$configural
    expect_identical(cfg$admissible, out$admissible)
    expect_equal(cfg$chisq.yuan2015, out$chisq.yuan2015)
    expect_equal(cfg$pvalue.yuan2015, out$pvalue.yuan2015)
    expect_error(cluster_metric(cfg, marker = "y1"), "not a converged admissible lavaan fit")
    expect_error(cluster_scalar(cfg, marker = "y1"), "not a converged admissible lavaan fit")
})

test_that("original FIML completeness governs Yuan 2015 intervals after row deletion", {
    d <- lavaan::HolzingerSwineford1939
    affected <- as.character(d$school[1])
    d[1, paste0("x", 1:4)] <- NA_real_
    fit <- suppressWarnings(cluster_fit(d, "school", "f =~ x1+x2+x3+x4",
        missing = "ml", likelihood = "normal", small_sample_correction = "yuan2015",
        warn = FALSE))
    modes <- .yuan2015_modes(fit)
    expect_identical(unname(modes[affected]), "incomplete_fiml_sensitivity")
    expect_identical(unname(modes[names(modes) != affected]), "complete_fiml")
    expect_equal(sum(fit$n_j), nrow(d) - 1)
    expect_true(all(is.finite(fit$chisq.yuan2015)))
    pool <- function(...) pool_cluster_chisq(fit, use_swain = FALSE,
        chisq_col = "chisq.yuan2015", rmsea_ci = TRUE, ...)
    pooled <- pool()
    expect_true(all(is.na(c(pooled$rmsea.ci.lower, pooled$rmsea.ci.upper))))
    expect_match(attr(pooled, "rmsea_ci_note"), "incomplete FIML")
    expect_true(is.finite(pool(clusters = setdiff(fit$cluster, affected))$rmsea.ci.upper))
})

test_that("Yuan corrections reject a custom fitter's likelihood mismatch", {
    d <- lavaan::HolzingerSwineford1939
    normal_fitter <- function(...) {
        args <- list(...)
        args$likelihood <- "normal"
        args$sample.cov.rescale <- TRUE
        do.call(lavaan::cfa, args)
    }
    for (correction in c("yuan2005", "yuan2015")) {
        fit <- function(...) suppressWarnings(cluster_fit(d, "school", "f =~ x1+x2+x3+x4",
            fit_function = normal_fitter, small_sample_correction = correction, warn = FALSE, ...))
        expect_error(fit(), "Likelihood mismatch.*wishart.*normal")
        correct <- fit(likelihood = "normal")
        expect_identical(attr(correct, "likelihood"), "normal")
        expected <- if (correction == "yuan2005") 1 - 17 / (6 * correct$n_j) else
            (correct$n_j - 3.849) / correct$n_j
        expect_equal(correct[[paste0("c.", correction)]], expected)
    }
})

test_that("the listwise N boundary uses retained cases, not input rows", {
    vars <- paste0("x", 1:4)
    S <- stats::cov(lavaan::HolzingerSwineford1939[vars])
    exact_cov <- function(n) {
        Q <- qr.Q(qr(stats::contr.helmert(n)))[, seq_along(vars)]
        z <- as.data.frame(sqrt(n - 1) * Q %*% chol(S))
        stats::setNames(z, vars)
    }
    d <- rbind(exact_cov(50), exact_cov(49), exact_cov(49)[1, ])
    d$id <- rep(c("at", "below"), each = 50)
    d$x1[100] <- NA_real_
    out <- cluster_fit(d, "id", "f =~ x1+x2+x3+x4", warn = FALSE,
                       small_sample_correction = "yuan2015")
    expect_equal(out$n_j, c(50, 49))
    expect_equal(out$c.yuan2015, c((50 - 3.849) / 49, (49 - 3.849) / 48))
    expect_match(out$note[2], "retained N is below")

    altered_fitter <- function(...) {
        args <- list(...)
        args$data$x1 <- 2 * args$data$x1
        do.call(lavaan::cfa, args)
    }
    altered <- cluster_fit(d[d$id == "at", ], "id", "f =~ x1+x2+x3+x4", warn = FALSE,
                           fit_function = altered_fitter, small_sample_correction = "yuan2015")
    expect_true(altered$admissible)
    expect_true(is.na(altered$chisq.yuan2015))
    expect_match(altered$note, "could not verify the unmodified retained sample covariance")
})

test_that("the positive-df rank gate is unit invariant but rejects unidentified models", {
    S <- stats::cov(lavaan::HolzingerSwineford1939[paste0("x", 1:4)])
    covs <- list(base = S, scaled = S * tcrossprod(c(1000, 1, 1, 1)))
    fit <- function(model) cluster_fit(model = model, sample.cov = covs,
        sample.nobs = c(base = 145, scaled = 145), small_sample_correction = "yuan2015",
        warn = FALSE)
    for (model in c("f =~ x1+x2+x3+x4",
                    "f =~ x1+x2+x3+x4; x2 ~~ a*x2; x3 ~~ b*x3; a == b")) {
        out <- fit(model)
        expect_true(all(is.finite(out$chisq.yuan2015)))
        expect_equal(out$chisq.yuan2015[1], out$chisq.yuan2015[2], tolerance = 1e-6)
        expect_equal(out$df[1], out$df[2])
    }
    unidentified <- fit("f =~ NA*x1+x2+x3+x4")
    expect_true(all(is.finite(unidentified$chisq) & unidentified$df > 0))
    expect_true(all(is.na(unidentified$chisq.yuan2015)))
    expect_match(unidentified$note, "degrees of freedom could not be verified", all = TRUE)
})
