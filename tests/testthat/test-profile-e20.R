profile_e20_data <- function() {
    withr::with_seed(10027, {
        d <- do.call(rbind, lapply(seq_along(c(137L, 202L, 520L)), function(g) {
            n <- c(137L, 202L, 520L)[g]
            eta <- rnorm(n, g / 2)
            err <- matrix((rchisq(6L * n, 8) - 8) / 4, n, 6)
            y <- outer(eta, c(1, .65, 1.3, .8, .9, .75) + (g - 1) * c(0, .1, 0, -.06, .04, 0))
            y <- sweep(y + .7 * err, 2, c(0, .3 * g, .3, -.4, .5, 0), "+")
            colnames(y) <- paste0("y", seq_len(6L))
            data.frame(cluster = letters[g], y)
        }))
        d$y3[c(2L, 150L, 500L)] <- NA_real_
        d
    })
}

profile_e20_raw <- function(d, marker, ratios, contrasts = NULL) {
    vars <- c(marker, sub("^ratio_", "", names(ratios)))
    loading <- paste(sprintf("%.17g*%s", c(1, ratios), vars), collapse = " + ")
    syntax <- c(paste("f =~", loading), "f ~~ NA*f")
    if (!is.null(contrasts)) {
        syntax <- c(syntax, sprintf("%s ~ %.17g*1", vars, c(0, contrasts)), "f ~ NA*1")
    }
    lavaan::cfa(paste(syntax, collapse = "\n"), data = d, estimator = "MLM",
                likelihood = "wishart", meanstructure = TRUE, auto.fix.first = FALSE)
}

# Independent matrix calculation from raw MLM output: use the duplication
# matrix, Kronecker information, and the oblique U Gamma product directly.
profile_e20_matrix_spectrum <- function(fit, gamma = lavaan::lavInspect(fit, "gamma")) {
    K <- solve(lavaan::lavInspect(fit, "implied")$cov)
    p <- nrow(K)
    lower <- lower.tri(K, diag = TRUE)
    dup <- vapply(seq_len(sum(lower)), function(j) {
        a <- matrix(0, p, p)
        a[which(lower)[j]] <- 1
        a[!lower] <- t(a)[!lower]
        as.vector(a)
    }, numeric(p^2))
    wc <- crossprod(dup, kronecker(K, K) %*% dup) / 2
    W <- matrix(0, p + nrow(wc), p + ncol(wc))
    W[seq_len(p), seq_len(p)] <- K
    W[-seq_len(p), -seq_len(p)] <- wc
    D <- lavaan::lavInspect(fit, "delta")
    U <- W - W %*% D %*% solve(crossprod(D, W %*% D), crossprod(D, W))
    roots <- eigen(U %*% gamma, only.values = TRUE)$values
    expect_lt(max(abs(Im(roots))), 1e-9)
    sort(Re(roots)[Re(roots) > 1e-8], decreasing = TRUE)
}

test_that("profile e20 matches same-case conditional MLM refits and joint restriction counts", {
    d <- profile_e20_data()
    m <- "f =~ y1 + y2 + y3 + y4 + y5 + y6"
    cfg <- cluster_invariance(d, "cluster", m, estimator = "MLM",
        likelihood = "wishart", small_sample_correction = "none")$configural
    metric <- cluster_metric(cfg, "y2", max_steps = 25, profile_e20 = TRUE, cfi_robust = TRUE)
    scalar <- cluster_scalar(cfg, "y2", max_steps = 25, profile_e20 = TRUE, cfi_robust = TRUE)
    expect_null(metric$lavaan_fits)
    expect_null(scalar$lavaan_fits)
    me <- metric$profile$fit_indices$e20
    se <- scalar$profile$fit_indices$e20
    expect_identical(me$status, "ok", info = paste(me$issues$reason, collapse = "; "))
    expect_identical(se$status, "ok", info = paste(se$issues$reason, collapse = "; "))
    expect_match(se$interpretation, "Experimental.*mean restrictions")
    expect_equal(me$per_cluster$n, c(136, 201, 519))
    expect_identical(nzchar(me$per_cluster$extrapolation), c(FALSE, FALSE, TRUE))
    expect_identical(se$per_cluster$cluster, me$per_cluster$cluster)
    expect_equal(se$per_cluster$n, se$reference$per_cluster$n)
    baseline <- vapply(cluster_lavaan_fits(cfg), function(fit) {
        lavaan::fitMeasures(fit, c("baseline.chisq", "baseline.df", "baseline.chisq.scaling.factor"))
    }, numeric(3))
    baseline_chisq <- sum(baseline[1, ])
    baseline_trace <- sum(baseline[2, ] * baseline[3, ])
    for (result in list(metric, scalar)) {
        profile <- result$profile
        indices <- profile$fit_indices
        e20 <- indices$e20
        rows <- e20$per_cluster
        joint <- indices$cfi$target
        expect_equal(rows$statistic, rows$factor * rows$base_statistic)
        raw <- rows$scaling_factor * rows$statistic
        expect_equal(sum(raw), sum(rows$factor * rows$scaling_factor * rows$base_statistic))
        expect_equal(e20$rmsea$target$chisq, sum(raw))
        expect_equal(e20$rmsea$target$trace, joint$trace)
        expect_equal(e20$rmsea$target$df, joint$df)
        expect_equal(e20$rmsea$target$effective_n, sum(rows$n - 1))
        expect_identical(e20$rmsea$target$clusters, result$cluster)
        expect_equal(e20$cfi$target, e20$rmsea$target)
        expect_identical(e20$cfi$baseline$status, "ok")
        expect_equal(e20$cfi$baseline$chisq, baseline_chisq, tolerance = 1e-6)
        expect_equal(e20$cfi$baseline$trace, baseline_trace, tolerance = 1e-6)
        expect_equal(e20$cfi$baseline$df, sum(baseline[2, ]))
        delta <- sum(raw) - joint$trace
        base_delta <- baseline_chisq - baseline_trace
        expect_gt(delta, 0)
        expect_identical(e20$rmsea$status, "ok")
        expect_identical(e20$cfi$status, "ok")
        expect_equal(e20$rmsea_robust, sqrt(nrow(rows) * delta / (sum(rows$n - 1) * joint$df)))
        expect_equal(e20$cfi_robust, 1 - max(delta, 0) / max(delta, base_delta, 0))
        # Guard against using Normal n weighting, the uncorrected target,
        # or the conditional trace/df (which ignore shared parameters).
        expect_gt(abs(sum(raw) - sum(raw * rows$n / (rows$n - 1))), 1e-3)
        expect_gt(abs(sum(raw) - joint$chisq), 1e-3)
        expect_gt(abs(joint$trace - sum(rows$t1)), 1e-3)
        expect_lt(joint$df, sum(rows$df))
    }
    ratios <- metric$profile$likelihood_ratio_scaled$endpoint$ratios
    coordinates <- scalar$profile$robust_endpoints$scalar$coordinates
    reference_ratios <- scalar$profile$robust_endpoints$metric$ratios
    raw_ids <- sort(unique(d$cluster))
    raw_targets <- matrix(NA_real_, 2L, length(raw_ids),
                          dimnames = list(c("metric", "scalar"), raw_ids))
    for (id in raw_ids) {
        sub <- d[d$cluster == id, , drop = FALSE]
        raw_m <- profile_e20_raw(sub, "y2", ratios)
        raw_s <- profile_e20_raw(sub, "y2", coordinates[seq_len(5L)], coordinates[6:10])
        raw_ref <- profile_e20_raw(sub, "y2", reference_ratios)
        refits <- list(metric = list(raw_m, me), scalar = list(raw_s, se),
                       reference = list(raw_ref, se$reference))
        for (level in names(refits)) {
            pair <- refits[[level]]
            fit <- pair[[1L]]
            row <- pair[[2L]]$per_cluster[pair[[2L]]$per_cluster$cluster == id, ]
            roots <- profile_e20_matrix_spectrum(fit)
            sb <- lavaan::lavInspect(fit, "test")$satorra.bentler
            expect_equal(row$t1, sb$trace.UGamma, tolerance = 2e-6)
            expect_equal(row$t1, sum(roots), tolerance = 2e-6)
            expect_equal(row$t2, sum(roots^2), tolerance = 2e-6)
            expect_equal(row$df, sb$df)
            x <- scale(lavaan::lavInspect(fit, "data"), scale = FALSE)
            n <- nrow(x)
            predictors <- clustinvar:::.yuan2017_mardia(x %*% solve(chol(crossprod(x) / n)))
            expected <- clustinvar:::.yuan2017_e20(n, ncol(x), sb$df, length(roots),
                sum(roots), sum(roots^2), predictors[["skew"]], predictors[["kurt"]],
                sb$stat, roots)
            expect_equal(row$factor, expected$factor, tolerance = 1e-7)
            expect_equal(row$statistic, expected$statistic, tolerance = 2e-6)
            if (level != "reference") {
                raw_targets[level, id] <- expected$factor * lavaan::lavInspect(fit, "test")$standard$stat
            }
        }
        # With free observed means the mean part of U vanishes: stacking
        # the full moments recovers the covariance-only spectrum.
        x <- scale(lavaan::lavInspect(raw_m, "data"), scale = FALSE)
        sigma <- lavaan::lavInspect(raw_m, "implied")$cov
        delta <- lavaan::lavInspect(raw_m, "delta")
        df <- lavaan::lavInspect(raw_m, "test")$standard$df
        full <- clustinvar:::.yuan2017_spectrum(x, delta, sigma,
            lower.tri(sigma, diag = TRUE), nrow(x), df, mean_structure = TRUE)
        expect_equal(full$eigenvalues, profile_e20_matrix_spectrum(raw_m), tolerance = 1e-8)
        expect_equal(full$t2, me$per_cluster$t2[me$per_cluster$cluster == id], tolerance = 2e-6)
        gm <- lavaan::lavInspect(raw_s, "gamma")
        gm[1:6, -(1:6)] <- gm[-(1:6), 1:6] <- 0
        omit_cross <- profile_e20_matrix_spectrum(raw_s, gm)
        expect_gt(abs(sum(omit_cross^2) - se$per_cluster$t2[se$per_cluster$cluster == id]), 1e-6)
    }
    # Use independently optimized multigroup MLM fits for the joint trace
    # and df. Raw target contributions above come only from the conditional
    # raw-data refits at the reported endpoint, not from the profile records.
    complete <- d[stats::complete.cases(d), ]
    n <- table(complete$cluster)
    joint_model <- "f =~ y2 + y1 + y3 + y4 + y5 + y6"
    for (level in c("metric", "scalar")) {
        equal <- if (level == "metric") "loadings" else c("loadings", "intercepts")
        joint <- lavaan::cfa(joint_model, data = complete, group = "cluster",
            group.equal = equal, estimator = "MLM", likelihood = "wishart",
            meanstructure = TRUE, ceq.simple = FALSE)
        sb <- lavaan::lavInspect(joint, "test")$satorra.bentler
        baseline_fit <- lavaan::fitMeasures(joint,
            c("baseline.chisq", "baseline.df", "baseline.chisq.scaling.factor"))
        baseline_excess <- unname(baseline_fit["baseline.chisq"] -
            baseline_fit["baseline.df"] * baseline_fit["baseline.chisq.scaling.factor"])
        target_excess <- sum(raw_targets[level, ]) - sb$trace.UGamma
        expected_rmsea <- sqrt(length(n) * max(target_excess, 0) / (sum(n - 1) * sb$df))
        expected_cfi <- 1 - max(target_excess, 0) / max(target_excess, baseline_excess, 0)
        e20 <- if (level == "metric") me else se
        expect_gt(baseline_excess, 0)
        expect_gt(target_excess, 0)
        expect_equal(e20$rmsea_robust, expected_rmsea, tolerance = 1e-6)
        expect_equal(e20$cfi_robust, expected_cfi, tolerance = 1e-6)
    }
    for (pair in list(list(me, metric$profile$e20_comparisons$vs_configural),
                      list(se, scalar$profile$e20_comparisons$vs_metric))) {
        endpoint <- pair[[1L]]
        cmp <- pair[[2L]]
        expect_identical(cmp$status, "ok")
        expect_identical(cmp$method, "e20 chi-square difference (nominal)")
        target <- sum(endpoint$per_cluster$statistic)
        reference <- sum(endpoint$reference$per_cluster$statistic)
        expect_equal(cmp$target_statistic, target)
        expect_equal(cmp$reference_statistic, reference)
        expect_equal(cmp$statistic, target - reference)
        expect_equal(cmp$df, (6 - 1) * (nrow(cfg) - 1))
        expect_false(cmp$df == endpoint$conditional_df - endpoint$reference$conditional_df)
        expect_equal(cmp$nominal_p_value, pchisq(target - reference, cmp$df, lower.tail = FALSE))
    }

    # Compare the metric reference to the standalone configural calculation,
    # with deliberately different row orders to verify matching by ID.
    standalone <- cluster_invariance(d, "cluster", m, estimator = "MLM",
        likelihood = "wishart", small_sample_correction = "yuan2017")$configural
    reordered <- cluster_metric(cfg[c(3, 1, 2), ], "y2", max_steps = 25, profile_e20 = TRUE)
    rows <- reordered$profile$fit_indices$e20$reference$per_cluster
    expect_identical(rows$cluster, c("c", "a", "b"))
    by_id <- match(rows$cluster, standalone$cluster)
    expect_equal(rows$factor, standalone$c.yuan2017[by_id])
    expect_equal(rows$statistic, standalone$chisq.scaled.yuan2017[by_id])
    expect_equal(reordered$profile$e20_comparisons$vs_configural$reference_statistic,
                 sum(standalone$chisq.scaled.yuan2017))

    for (pair in list(list(cluster_metric, metric), list(cluster_scalar, scalar))) {
        fn <- pair[[1L]]
        on <- pair[[2L]]
        off <- fn(cfg, "y2", max_steps = 25, cfi_robust = TRUE)
        explicit_off <- fn(cfg, "y2", max_steps = 25, cfi_robust = TRUE, profile_e20 = FALSE)
        expect_null(off$profile$fit_indices[["e20"]])
        expect_null(explicit_off$profile$e20_comparisons)
        for (slot in c("likelihood_ratio", "likelihood_ratio_scaled", "likelihood_ratio_scaled_vs_metric")) {
            expect_equal(on$profile[[slot]], off$profile[[slot]])
            expect_equal(explicit_off$profile[[slot]], off$profile[[slot]])
        }
        expect_equal(on$profile$fit_indices[names(off$profile$fit_indices)], off$profile$fit_indices)
        expect_equal(on$md, off$md)
        other_marker <- fn(cfg, "y1", max_steps = 25, profile_e20 = TRUE, cfi_robust = TRUE)
        expect_equal(other_marker$profile$fit_indices$e20$per_cluster$factor,
                     on$profile$fit_indices$e20$per_cluster$factor, tolerance = 2e-6)
        expect_equal(other_marker$profile$fit_indices$e20$statistic,
                     on$profile$fit_indices$e20$statistic, tolerance = 3e-5)
        expect_equal(other_marker$profile$fit_indices$e20$rmsea$target,
                     on$profile$fit_indices$e20$rmsea$target, tolerance = 3e-5)
        expect_equal(other_marker$profile$fit_indices$e20$rmsea_robust,
                     on$profile$fit_indices$e20$rmsea_robust, tolerance = 3e-5)
        expect_equal(other_marker$profile$fit_indices$e20$cfi_robust,
                     on$profile$fit_indices$e20$cfi_robust, tolerance = 3e-5)
    }
    wrapped <- cluster_invariance(d, "cluster", m, c("loadings", "intercepts"),
        marker = "y2", estimator = "MLM", likelihood = "wishart", return_lavaan = FALSE,
        clusters = c("a", "c"), profile_e20 = TRUE, max_steps = 25, cfi_robust = TRUE)
    expect_null(attr(wrapped$configural, "lavaan_fits", exact = TRUE))
    expect_null(wrapped$result$lavaan_fits)
    expect_identical(wrapped$result$profile$fit_indices$e20$per_cluster$cluster, c("a", "c"))
    expect_identical(wrapped$result$profile$fit_indices$e20$cfi$status, "ok")
    expect_equal(wrapped$result$profile$e20_comparisons,
        cluster_scalar(cfg, "y2", clusters = c("a", "c"), max_steps = 25,
                       profile_e20 = TRUE)$profile$e20_comparisons)
    ordinary <- cluster_invariance(d, "cluster", m, small_sample_correction = "none")
    reuse <- function(e20) cluster_invariance(ordinary$configural, cluster.equal = "loadings",
        marker = "y2", max_steps = 25, return_lavaan = FALSE, profile_e20 = e20)
    ordinary_on <- reuse(TRUE)
    expect_identical(ordinary_on$result$profile$e20_comparisons$vs_configural$status, "unavailable")
    expect_equal(anova(ordinary, ordinary_on), anova(ordinary, reuse(FALSE)))
})

test_that("profile e20 identifies a bad stored Gamma without blaming the cohort", {
    d <- profile_e20_data()
    m <- "f =~ y1 + y2 + y3 + y4 + y5 + y6"
    fit <- function(data, ...) {
        cluster_fit(data, "cluster", m, estimator = "MLM", likelihood = "wishart",
            meanstructure = TRUE, store.vcov = TRUE, return_lavaan = TRUE,
            swain_correction = FALSE, ...)
    }
    cfg <- fit(d)
    fits <- attr(cfg, "lavaan_fits")
    gamma <- lavaan::lavInspect(fits[["b"]], "gamma")
    changed <- fit(d[d$cluster == "b", ], nacov = gamma)
    fits[["b"]] <- attr(changed, "lavaan_fits")[["b"]]
    attr(cfg, "lavaan_fits") <- fits
    for (fn in list(cluster_metric, cluster_scalar)) {
        off <- fn(cfg, "y2", max_steps = 25)
        on <- fn(cfg, "y2", max_steps = 25, profile_e20 = TRUE)
        expect_identical(on$cluster, c("a", "b", "c"))
        expect_equal(on$md, off$md)
        for (slot in c("likelihood_ratio", "likelihood_ratio_scaled", "likelihood_ratio_scaled_vs_metric")) {
            expect_equal(on$profile[[slot]], off$profile[[slot]])
        }
        expect_true(is.finite(on$profile$likelihood_ratio$statistic))
        expect_identical(on$profile$likelihood_ratio_scaled$status, "unavailable")
        e20 <- on$profile$fit_indices$e20
        cmp <- on$profile$e20_comparisons[[1L]]
        expect_identical(e20$per_cluster$cluster, on$cluster)
        expect_identical(e20$reference$per_cluster$cluster, on$cluster)
        expect_identical(cmp$status, "unavailable")
        expect_true(is.na(cmp$statistic))
        expect_match(cmp$reason, "Joint profile e20 computation blocked")
        expect_identical(e20$issues, cmp$issues)
        expect_identical(cmp$issues$cluster, "b")
        expect_identical(cmp$issues$endpoint, "configural")
        expect_match(cmp$issues$reason, "retained Gamma.*nacov")
        expect_true(all(e20$per_cluster$reason == ""))
    }
})

test_that("profile e20 rejects retained fits that disagree with the configural table", {
    d <- profile_e20_data()
    m <- "f =~ y1 + y2 + y3 + y4 + y5 + y6"
    cfg <- cluster_invariance(d, "cluster", m, estimator = "MLM",
        likelihood = "wishart")$configural
    b <- d[d$cluster == "b", ]
    same_n <- b
    same_n$y6 <- b$y6 + 0.25 * b$y1
    for (replacement in list(utils::tail(b, 150L), same_n)) {
        changed <- lavaan::cfa(m, data = replacement, estimator = "MLM",
            likelihood = "wishart", meanstructure = TRUE, store.vcov = TRUE)
        stale <- cfg
        fits <- cluster_lavaan_fits(stale)
        fits[["b"]] <- changed
        attr(stale, "lavaan_fits") <- fits
        field <- if (nrow(replacement) == nrow(b)) "chisq" else "n_j"
        reuse <- function(e20) cluster_invariance(stale, cluster.equal = "loadings",
            marker = "y2", max_steps = 25, profile_e20 = e20, cfi_robust = TRUE)
        on <- reuse(TRUE)
        off <- reuse(FALSE)
        expect_identical(on$configural$n_j, cfg$n_j)
        expect_equal(on$configural_test, off$configural_test)
        for (slot in c("likelihood_ratio", "likelihood_ratio_scaled")) {
            expect_equal(on$result$profile[[slot]], off$result$profile[[slot]])
        }
        cmp <- on$result$profile$e20_comparisons$vs_configural
        e20 <- on$result$profile$fit_indices$e20
        expect_identical(cmp$status, "unavailable")
        expect_identical(cmp$issues$cluster, "b")
        expect_identical(cmp$issues$endpoint, "configural")
        expect_match(cmp$issues$reason, field)
        expect_identical(e20$per_cluster$cluster, cfg$cluster)
        expect_identical(e20$rmsea$status, "unavailable")
        expect_identical(e20$cfi$status, "unavailable")
        scalar <- cluster_scalar(stale, "y2", max_steps = 25, profile_e20 = TRUE)
        expect_identical(scalar$profile$e20_comparisons$vs_metric$issues, cmp$issues)
    }
})

test_that("profile e20 computes case-only predictors once per cluster", {
    d <- profile_e20_data()
    cfg <- cluster_invariance(d, "cluster", "f =~ y1 + y2 + y3 + y4 + y5 + y6",
        estimator = "MLM", likelihood = "wishart")$configural
    mardia <- clustinvar:::.yuan2017_mardia
    calls <- 0L
    local_mocked_bindings(.yuan2017_mardia = function(...) {
        calls <<- calls + 1L
        mardia(...)
    })
    for (fit in list(cluster_metric, cluster_scalar)) {
        calls <- 0L
        fit(cfg, "y2", max_steps = 25)
        expect_identical(calls, 0L)
        result <- fit(cfg, "y2", max_steps = 25, profile_e20 = TRUE)
        expect_identical(result$profile$e20_comparisons[[1L]]$status, "ok")
        expect_identical(calls, nrow(cfg))
    }
})

test_that("absolute profile e20 isolates baseline and target failures", {
    d <- profile_e20_data()
    cfg <- cluster_invariance(d, "cluster", "f =~ y1 + y2 + y3 + y4 + y5 + y6",
        estimator = "MLM", likelihood = "wishart")$configural
    independence <- clustinvar:::.profile_mlm_independence
    conditional <- clustinvar:::.profile_mlm_conditional_e20
    baseline_calls <- 0L
    fail_baseline <- FALSE
    fail_target <- NULL
    local_mocked_bindings(
        .profile_mlm_independence = function(...) {
            baseline_calls <<- baseline_calls + 1L
            if (fail_baseline) stop("simulated independence baseline failure")
            independence(...)
        },
        .profile_mlm_conditional_e20 = function(fit, cases, block, level, mardia) {
            if (identical(level, fail_target) && nrow(cases) == 201L) {
                stop("simulated target e20 failure")
            }
            conditional(fit, cases, block, level, mardia)
        }
    )
    for (level in c("metric", "scalar")) {
        fn <- if (level == "metric") cluster_metric else cluster_scalar
        profile <- function(...) fn(cfg, "y2", max_steps = 25, profile_e20 = TRUE, ...)$profile
        baseline_calls <- 0L
        without_cfi <- profile()
        expect_identical(baseline_calls, 0L)
        expect_null(without_cfi$fit_indices$e20[["cfi"]])
        expect_false("cfi_robust" %in% names(without_cfi$fit_indices$e20))
        swain <- profile(cfi_robust_swain = TRUE)
        expect_identical(baseline_calls, 1L)
        expect_identical(swain$fit_indices$cfi_swain$status, "ok")
        expect_null(swain$fit_indices$e20[["cfi"]])
        baseline_calls <- 0L
        both <- profile(cfi_robust = TRUE, cfi_robust_swain = TRUE)
        expect_identical(baseline_calls, 1L)
        expect_equal(without_cfi$fit_indices$e20$rmsea_robust, both$fit_indices$e20$rmsea_robust)
        expect_equal(without_cfi$e20_comparisons, both$e20_comparisons)

        fail_baseline <- TRUE
        no_base <- profile(cfi_robust = TRUE)
        fail_baseline <- FALSE
        e20 <- no_base$fit_indices$e20
        expect_identical(e20$cfi$status, "unavailable")
        expect_identical(e20$cfi$baseline$status, "unavailable")
        expect_match(e20$cfi$reason, "simulated independence baseline failure")
        expect_false("cfi_robust" %in% names(e20))
        expect_equal(e20$rmsea, both$fit_indices$e20$rmsea)
        expect_equal(no_base$fit_indices$rmsea_robust, both$fit_indices$rmsea_robust)
        expect_equal(no_base$likelihood_ratio, both$likelihood_ratio)
        expect_equal(no_base$likelihood_ratio_scaled, both$likelihood_ratio_scaled)
        expect_equal(no_base$e20_comparisons, both$e20_comparisons)

        fail_target <- level
        no_target <- profile(cfi_robust = TRUE)
        e20 <- no_target$fit_indices$e20
        expect_identical(e20$per_cluster$cluster, c("a", "b", "c"))
        expect_identical(e20$issues$cluster, "b")
        expect_identical(e20$issues$endpoint, level)
        expect_identical(e20$rmsea$status, "unavailable")
        expect_identical(e20$cfi$status, "unavailable")
        expect_match(e20$rmsea$reason, "target e20 correction is unavailable")
        expect_false(any(c("rmsea_robust", "cfi_robust") %in% names(e20)))
        expect_identical(e20$cfi$baseline$status, "ok")
        expect_equal(no_target$fit_indices$cfi, both$fit_indices$cfi)
        expect_equal(no_target$fit_indices$rmsea_robust, both$fit_indices$rmsea_robust)
        expect_equal(no_target$likelihood_ratio_scaled, both$likelihood_ratio_scaled)
        expect_identical(no_target$e20_comparisons[[1L]]$status, "unavailable")
        fail_target <- NULL
    }
})

test_that("absolute e20 indices clip both target-excess cases with a weak baseline", {
    d <- profile_e20_data()
    cfg <- cluster_invariance(d, "cluster", "f =~ y1 + y2 + y3 + y4 + y5 + y6",
        estimator = "MLM", likelihood = "wishart")$configural
    independence <- clustinvar:::.profile_mlm_independence
    conditional <- clustinvar:::.profile_mlm_conditional_e20
    shrink_target <- FALSE
    local_mocked_bindings(
        .profile_mlm_independence = function(...) {
            baseline <- independence(...)
            baseline$chisq <- baseline$trace / 2
            baseline
        },
        .profile_mlm_conditional_e20 = function(...) {
            info <- conditional(...)
            if (shrink_target) {
                info$factor <- 0.01
                info$statistic <- info$factor * info$base_statistic
            }
            info
        }
    )
    for (fn in list(cluster_metric, cluster_scalar)) {
        for (shrink in c(TRUE, FALSE)) {
            shrink_target <- shrink
            e20 <- fn(cfg, "y2", max_steps = 25, profile_e20 = TRUE,
                      cfi_robust = TRUE)$profile$fit_indices$e20
            expect_identical(e20$rmsea$status, "ok")
            expect_identical(e20$cfi$status, "ok")
            expect_true(e20$cfi$weak_baseline)
            expect_lte(e20$cfi$baseline_excess, 0)
            if (shrink) {
                expect_lte(e20$cfi$target_excess, 0)
                expect_equal(e20$rmsea_robust, 0)
                expect_equal(e20$cfi_robust, 1)
            } else {
                expect_gt(e20$cfi$target_excess, 0)
                expect_gt(e20$rmsea_robust, 0)
                expect_equal(e20$cfi_robust, 0)
            }
        }
    }
})

test_that("profile e20 comparisons keep negative differences and fail closed", {
    summarize <- clustinvar:::.profile_e20_summary
    compare <- clustinvar:::.profile_e20_compare
    metric <- summarize(c("a", "b"), "metric", function(id) list(n = 50, statistic = 3), 10)
    scalar <- summarize(c("a", "b"), "scalar", function(id) list(n = 50, statistic = 2), 12)
    cmp <- compare(scalar, metric, 2)
    expect_equal(cmp$statistic, -2)
    expect_true(is.na(cmp$nominal_p_value))
    expect_identical(cmp$status, "ok")
    unavailable <- summarize(c("a", "b"), "metric", function(id) {
        if (id == "b") stop("residual spectrum failed")
        list(n = 50, statistic = 3)
    }, 10)
    cmp <- compare(scalar, unavailable, 2)
    expect_identical(cmp$status, "unavailable")
    expect_true(is.na(cmp$reference_statistic))
    expect_true(is.na(cmp$statistic))
    expect_equal(cmp$issues$cluster, "b")
    expect_equal(cmp$issues$endpoint, "metric")
    expect_match(cmp$issues$reason, "residual spectrum")
    mismatch <- metric
    mismatch$per_cluster$n[2] <- 49
    expect_match(compare(scalar, mismatch, 2)$issues$reason, "same retained cohort")
    mismatch$per_cluster$cluster[2] <- "c"
    expect_setequal(compare(scalar, mismatch, 2)$issues$cluster, c("b", "c"))

    # A real configural endpoint can have no positive-df e20 even though
    # the conditional metric endpoint does, and the usual SB test remains.
    d <- profile_e20_data()
    cfg <- cluster_invariance(d, "cluster", "f =~ y1 + y2 + y3", estimator = "MLM",
        likelihood = "wishart")$configural
    metric <- cluster_metric(cfg, "y2", profile_e20 = TRUE, max_steps = 25)$profile
    expect_identical(metric$likelihood_ratio_scaled$status, "ok")
    expect_identical(metric$fit_indices$e20$rmsea$status, "ok")
    expect_null(metric$fit_indices$e20[["cfi_robust"]])
    expect_null(metric$fit_indices$e20[["cfi"]])
    cmp <- metric$e20_comparisons$vs_configural
    expect_identical(cmp$status, "unavailable")
    expect_identical(cmp$issues$cluster, as.character(cfg$cluster))
    expect_true(all(cmp$issues$endpoint == "configural"))
    expect_true(all(grepl("positive-df", cmp$issues$reason)))
    expect_error(cluster_metric(cfg, "y2", method = "md", profile_e20 = TRUE), "requires.*profile")
})
