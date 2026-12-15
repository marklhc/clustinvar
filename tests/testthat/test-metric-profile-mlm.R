mlm_profile_data <- function() {
    withr::with_seed(1124, {
        n <- c(120, 193, 310)
        d <- do.call(rbind, lapply(seq_along(n), function(j) {
            e <- matrix(stats::rchisq(n[j] * 4, 6) - 6, n[j], 4) / sqrt(12)
            f <- stats::rnorm(n[j])
            data.frame(cluster = letters[j], y1 = f + e[, 1],
                y2 = (.8 + .10 * j) * f + e[, 2] + j,
                y3 = (1.25 - .08 * j) * f + e[, 3] + 2, y4 = .75 * f + e[, 4] - j)
        }))
        d$y3[c(2, 130, 512)] <- NA_real_
        d
    })
}

expect_scaled_unavailable <- function(fit_indices, scaled) {
    expect_identical(fit_indices[c("status", "reason")], scaled)
    expect_identical(fit_indices$vs_configural, scaled)
}

test_that("MLM metric profiles match a joint multigroup SB test", {
    d <- mlm_profile_data()
    # The input model's marker differs from the profile marker. Preserve the
    # free residual covariance and intercepts in both joint comparison fits.
    m <- "f =~ y1 + y2 + y3 + y4\ny1 ~~ y4"
    ans <- cluster_invariance(d, "cluster", m, cluster.equal = "loadings",
        marker = "y2", estimator = "MLM", likelihood = "wishart", swain_correction = TRUE)
    cfg <- ans$configural
    prof <- ans$result
    d <- d[stats::complete.cases(d), , drop = FALSE]
    joint_m <- "f =~ y2 + y1 + y3 + y4\ny1 ~~ y4"
    jcfg <- lavaan::cfa(joint_m, d, group = "cluster", estimator = "MLM",
        likelihood = "wishart", meanstructure = TRUE)
    jmetric <- lavaan::cfa(joint_m, d, group = "cluster", estimator = "MLM",
        likelihood = "wishart", meanstructure = TRUE, group.equal = "loadings")
    lrt <- lavaan::lavTestLRT(jcfg, jmetric, method = "satorra.bentler.2001",
        test = "satorra.bentler", check_nested = FALSE)
    expect_equal(unname(cfg$n_j), c(119, 192, 309))
    expect_true("chisq.scaled.swain" %in% names(cfg))
    expect_identical(prof$profile$status, "score_converged")
    md <- cluster_metric(cfg, "y2", method = "md")
    expect_equal(prof$md, md$md)
    expect_null(md$profile$fit_indices)
    expect_match(prof$common$profile_uncertainty_source, "model-based")
    lr <- prof$profile$likelihood_ratio
    sb <- prof$profile$likelihood_ratio_scaled
    expect_identical(sb$status, "ok", info = sb$reason)
    expect_identical(sb$method, "satorra.bentler.2001")
    # Independently optimized endpoints can differ in their last few digits.
    # The same-estimate trace comparison below uses a much tighter tolerance.
    expect_equal(sb$statistic, lrt[2, "Chisq diff"], tolerance = 1e-5)
    expect_equal(sb$df, lrt[2, "Df diff"])
    expect_equal(sb$p_value, lrt[2, "Pr(>Chisq)"], tolerance = 1e-5)
    expect_equal(sb$scaling_factor, attr(lrt, "scale")[2], tolerance = 1e-5)
    expect_equal(sb$log_p_value, log(sb$p_value))
    expect_false(isTRUE(all.equal(sb$statistic,
        unname(lavaan::fitMeasures(jmetric, "chisq.scaled") -
            lavaan::fitMeasures(jcfg, "chisq.scaled")))))
    expect_equal(lr$statistic, diff(lrt[["Chisq"]]), tolerance = 1e-5)
    expect_equal(lr$nominal_p_value, stats::pchisq(lr$statistic, lr$df, lower.tail = FALSE))
    expect_null(lr$p_value)
    expect_output(print(prof), "nominal unscaled p")
    expect_output(print(prof), "Joint Satorra-Bentler scaled LR")

    # Independent formula from the endpoint fit measures: df times the
    # endpoint's scaling factor is its robust trace.
    fm <- function(fit) lavaan::fitMeasures(fit, c("chisq", "df", "chisq.scaling.factor"))
    metric <- fm(jmetric)
    configural <- fm(jcfg)
    n <- nrow(d)
    j <- length(unique(d$cluster))
    metric_excess <- metric["chisq"] - metric["df"] * metric["chisq.scaling.factor"]
    cfg_excess <- configural["chisq"] - configural["df"] * configural["chisq.scaling.factor"]
    absolute <- sqrt(j * max(metric_excess, 0) / ((n - j) * metric["df"]))
    increment <- sqrt(j * max(metric_excess - cfg_excess, 0) /
        ((n - j) * (metric["df"] - configural["df"])))
    indices <- prof$profile$fit_indices
    expect_identical(indices$status, "ok", info = indices$reason)
    expect_gt(absolute, 0)
    expect_gt(increment, 0)
    expect_equal(indices$rmsea_robust, unname(absolute), tolerance = 1e-5)
    expect_equal(indices$rmsea_diff_robust, unname(increment), tolerance = 1e-5)
    expect_identical(indices$vs_configural$status, "ok")
    expect_equal(indices$vs_configural$rmsea_diff_robust, unname(increment), tolerance = 1e-5)
    expect_equal(indices$rmsea_robust, unname(lavaan::fitMeasures(jmetric, "rmsea.robust")),
                 tolerance = 1e-5)
    expect_equal(indices$rmsea_diff_robust, lrt[2, "RMSEA"] * sqrt(n / (n - j)),
                 tolerance = 1e-5)
    expect_false(isTRUE(all.equal(indices$rmsea_robust,
        unname(lavaan::fitMeasures(jmetric, "rmsea.scaled")))))
    expect_null(indices[["swain"]]) # configural Swain was enabled
    expect_null(indices[["cfi"]])
    expect_null(indices[["cfi_swain"]])

    direct <- cluster_metric(cfg, "y2")
    expect_equal(direct$profile$likelihood_ratio_scaled, sb)
    expect_equal(direct$profile$fit_indices, indices)
    expect_equal(direct$common$final, prof$common$final)
    expect_null(direct$lavaan_fits)
    expect_equal(direct$profile$likelihood_ratio, lr)

    # Keep the configural switch off while asking the wrapper for the metric
    # heuristic. Check against the standalone multigroup fits above.
    adjusted <- cluster_invariance(mlm_profile_data(), "cluster", m,
        cluster.equal = "loadings", marker = "y2", estimator = "MLM",
        likelihood = "wishart", swain_correction = FALSE, metric_rmsea_swain = TRUE,
        cfi_robust_swain = TRUE)
    expect_false("chisq.scaled.swain" %in% names(adjusted$configural))
    adj <- adjusted$result
    swain <- adj$profile$fit_indices$swain
    effective_n <- j / sum(1 / (cfg$n_j - 1))
    local_df <- unname(metric["df"]) / j
    q_root <- (sqrt(1 + 8 * (10 - local_df)) - 1) / 2
    poly <- function(x) 2 * x^3 + 3 * x^2 - x
    factor <- 1 - (poly(4) - poly(q_root)) / (12 * local_df * effective_n)
    trace <- metric["df"] * metric["chisq.scaling.factor"]
    expected <- sqrt(j * max(factor * metric["chisq"] - trace, 0) / ((n - j) * metric["df"]))
    expect_identical(swain$status, "ok", info = swain$reason)
    expect_gt(expected, 0)
    expect_lt(expected, absolute)
    expect_equal(swain$rmsea_robust, unname(expected), tolerance = 1e-5)
    expect_equal(swain$correction_factor, factor, tolerance = 1e-7)
    expect_equal(swain$effective_n, effective_n)
    expect_equal(swain$df_local, local_df)
    cfi <- adj$profile$fit_indices$cfi
    cfi_swain <- adj$profile$fit_indices$cfi_swain
    baseline <- lavaan::fitMeasures(jmetric,
        c("baseline.chisq", "baseline.df", "baseline.chisq.scaling.factor"))
    baseline_trace <- unname(baseline["baseline.df"] * baseline["baseline.chisq.scaling.factor"])
    expect_identical(cfi$status, "ok", info = cfi$reason)
    expect_equal(cfi$baseline$chisq, unname(baseline["baseline.chisq"]), tolerance = 1e-9)
    expect_equal(cfi$baseline$df, unname(baseline["baseline.df"]))
    expect_equal(cfi$baseline$trace, baseline_trace, tolerance = 1e-9)
    expect_equal(cfi$target$trace, unname(trace), tolerance = 1e-5)
    expect_identical(cfi$baseline$method, "analytic.independence")
    expect_false(cfi$weak_baseline)
    expect_equal(cfi$cfi_robust, unname(lavaan::fitMeasures(jmetric, "cfi.robust")), tolerance = 1e-5)
    expect_identical(cfi_swain$status, "ok", info = cfi_swain$reason)
    swain_excess <- unname(factor * metric["chisq"] - trace)
    baseline_excess <- unname(baseline["baseline.chisq"] - baseline_trace)
    expect_equal(cfi_swain$cfi_robust, 1 - max(swain_excess, 0) /
        max(swain_excess, baseline_excess, 0), tolerance = 1e-5)
    expect_gt(cfi_swain$cfi_robust, cfi$cfi_robust)
    expect_identical(cfi_swain$baseline, cfi$baseline)
    expect_identical(cfi_swain$target, cfi$target)
    expect_identical(cfi_swain$correction_factor, swain$correction_factor)
    expect_equal(adj$profile$fit_indices[names(indices)], indices)
    expect_output(print(adj), "Robust CFI =")
    expect_output(print(adj), "Swain-adjusted robust CFI =")
    expect_equal(adj$profile$likelihood_ratio_scaled, sb)
    expect_equal(adj$profile$likelihood_ratio, lr)
    expect_equal(adj$md, prof$md)
    expect_error(cluster_invariance(d, "cluster", m, cluster.equal = "loadings",
        marker = "y2", estimator = "MLM"), "Wishart likelihood")
})

test_that("MLM metric profile withholds the scaled result when not verifiable", {
    cfg <- cluster_invariance(mlm_profile_data(), "cluster", "f =~ y1 + y2 + y3 + y4",
        estimator = "MLM", likelihood = "wishart")$configural
    early <- cluster_metric(cfg, "y2", max_steps = 0L)
    expect_null(early$profile$likelihood_ratio)
    expect_identical(early$profile$likelihood_ratio_scaled$status, "unavailable")
    expect_match(early$profile$likelihood_ratio_scaled$reason, "score-converged")
    expect_scaled_unavailable(early$profile$fit_indices, early$profile$likelihood_ratio_scaled)

    relaxed <- cluster_metric(cfg, "y2", max_steps = 0L,
        control = list(score_tolerance = 1e3, nuisance_tolerance = 1e3))
    expect_identical(relaxed$profile$status, "score_converged")
    expect_true(is.finite(relaxed$profile$likelihood_ratio$nominal_p_value))
    expect_identical(relaxed$profile$likelihood_ratio_scaled$status, "unavailable")
    expect_match(relaxed$profile$likelihood_ratio_scaled$reason,
                 "default score and nuisance tolerances")

    sensitivity <- cluster_metric(cfg, "y2", admissibility = "allow")
    expect_true(is.finite(sensitivity$profile$likelihood_ratio_unrestricted$nominal_p_value))
    expect_identical(sensitivity$profile$likelihood_ratio_scaled$status, "unavailable")
    expect_match(sensitivity$profile$likelihood_ratio_scaled$reason, "sensitivity")
    expect_scaled_unavailable(sensitivity$profile$fit_indices, sensitivity$profile$likelihood_ratio_scaled)
    sensitivity_swain <- cluster_metric(cfg, "y2", admissibility = "allow",
        metric_rmsea_swain = TRUE)
    expect_identical(sensitivity_swain$profile$fit_indices$swain,
                     sensitivity$profile$likelihood_ratio_scaled)
    expect_equal(sensitivity_swain$profile$likelihood_ratio_unrestricted,
                 sensitivity$profile$likelihood_ratio_unrestricted)
    sensitivity_cfi <- cluster_metric(cfg, "y2", admissibility = "allow", cfi_robust = TRUE)
    expect_scaled_unavailable(sensitivity_cfi$profile$fit_indices,
                              sensitivity_cfi$profile$likelihood_ratio_scaled)
    expect_identical(sensitivity_cfi$profile$fit_indices$cfi$status, "unavailable")
    expect_match(sensitivity_cfi$profile$fit_indices$cfi$reason, "sensitivity")

    fits <- attr(cfg, "lavaan_fits")
    fits[[1]]@Data@X[[1]][, ] <- NA_real_
    attr(cfg, "lavaan_fits") <- fits
    no_raw <- cluster_metric(cfg, "y2")
    expect_true(is.finite(no_raw$profile$likelihood_ratio$nominal_p_value))
    expect_identical(no_raw$profile$likelihood_ratio_scaled$status, "unavailable")
    expect_match(no_raw$profile$likelihood_ratio_scaled$reason, "complete-case observations unavailable")
    expect_scaled_unavailable(no_raw$profile$fit_indices, no_raw$profile$likelihood_ratio_scaled)
})

test_that("distributed MLM inference does not substitute empirical Gamma for custom nacov", {
    d <- mlm_profile_data()
    fit <- function(...) {
        cluster_fit(d, "cluster", "f =~ y1 + y2 + y3 + y4",
            constraint = "none", estimator = "MLM", likelihood = "wishart",
            meanstructure = FALSE, store.vcov = TRUE, return_lavaan = TRUE,
            swain_correction = FALSE, warn = FALSE, ...)
    }
    empirical <- cluster_metric(fit(), "y2")
    custom_cfg <- fit(nacov = 8 * diag(10))
    custom <- cluster_metric(custom_cfg, "y2")
    expect_identical(empirical$profile$likelihood_ratio_scaled$status, "ok",
                     info = empirical$profile$likelihood_ratio_scaled$reason)
    expect_equal(custom$profile$likelihood_ratio$statistic,
                 empirical$profile$likelihood_ratio$statistic, tolerance = 1e-5)
    expect_true(is.finite(custom$profile$likelihood_ratio$nominal_p_value))
    expect_identical(custom$profile$likelihood_ratio_scaled$status, "unavailable")
    expect_match(custom$profile$likelihood_ratio_scaled$reason, "retained Gamma.*nacov")
    expect_scaled_unavailable(custom$profile$fit_indices, custom$profile$likelihood_ratio_scaled)
    custom_swain <- cluster_metric(custom_cfg, "y2", metric_rmsea_swain = TRUE)
    expect_identical(custom_swain$profile$fit_indices$swain,
                     custom$profile$likelihood_ratio_scaled)
})

test_that("distributed MLM Gamma verification detects relative changes in small moments", {
    d <- mlm_profile_data()
    vars <- paste0("y", 1:4)
    d[vars] <- lapply(d[vars], function(x) .006 * x)
    fit <- function(data, ...) {
        cluster_fit(data, "cluster", "f =~ y1 + y2 + y3 + y4",
            estimator = "MLM", likelihood = "wishart", meanstructure = FALSE,
            store.vcov = TRUE, return_lavaan = TRUE, swain_correction = FALSE,
            warn = FALSE, ...)
    }
    cfg <- fit(d)
    empirical <- cluster_metric(cfg, "y1")$profile
    expect_identical(empirical$likelihood_ratio_scaled$status, "ok",
                     info = empirical$likelihood_ratio_scaled$reason)
    fits <- attr(cfg, "lavaan_fits")
    gamma <- lavaan::lavInspect(fits[[1L]], "gamma")
    i <- which.min(diag(gamma))
    gamma[i, i] <- 1.5 * gamma[i, i]
    changed <- fit(d[d$cluster == cfg$cluster[1L], ], nacov = gamma)
    fits[[1L]] <- attr(changed, "lavaan_fits")[[1L]]
    attr(cfg, "lavaan_fits") <- fits
    custom <- cluster_metric(cfg, "y1")$profile
    expect_equal(custom$likelihood_ratio, empirical$likelihood_ratio, tolerance = 1e-6)
    expect_identical(custom$likelihood_ratio_scaled$status, "unavailable")
    expect_match(custom$likelihood_ratio_scaled$reason, "retained Gamma.*nacov")
})

test_that("nondefault MLM test information leaves only the nominal metric LR", {
    d <- mlm_profile_data()
    cfg <- cluster_fit(d, "cluster", "f =~ y1 + y2 + y3 + y4",
        estimator = "MLM", likelihood = "wishart", h1.information = "unstructured",
        store.vcov = TRUE, return_lavaan = TRUE, swain_correction = FALSE, warn = FALSE)
    profile <- cluster_metric(cfg, "y2")$profile
    expect_true(is.finite(profile$likelihood_ratio$nominal_p_value))
    sb <- profile$likelihood_ratio_scaled
    expect_identical(sb$status, "unavailable")
    expect_match(sb$reason, "default structured expected MLM test options.*h1.information")
    expect_scaled_unavailable(profile$fit_indices, sb)
})

test_that("metric MLM inference including Swain uses no multigroup refit or LRT call", {
    cfg <- cluster_invariance(mlm_profile_data(), "cluster", "f =~ y1 + y2 + y3 + y4",
        estimator = "MLM", likelihood = "wishart")$configural
    cfa <- lavaan::cfa
    local_mocked_bindings(cfa = function(..., group = NULL) {
        if (!is.null(group)) stop("Unexpected multigroup refit")
        cfa(...)
    }, lavTestLRT = function(...) stop("Unexpected lavaan LRT call"), .package = "lavaan")
    prof <- cluster_metric(cfg, "y2", metric_rmsea_swain = TRUE)$profile
    expect_identical(prof$likelihood_ratio_scaled$status, "ok")
    expect_identical(prof$fit_indices$swain$status, "ok")
})

test_that("metric MLM scaling fails closed on invalid scales and the perfect-fit override", {
    cfg <- list(chisq = 3, df = 2, trace = 4)
    met <- list(chisq = 9, df = 4, trace = 3)
    expect_error(.metric_mlm_sb(cfg, met, 2, c(30, 90)),
                 "Invalid joint Satorra-Bentler test or scaling factor")
    cfg$chisq <- 0
    met$trace <- 6
    expect_error(.metric_mlm_sb(cfg, met, 2, c(30, 90)), "perfect-fit override")
    cfg$chisq <- 3
    expect_error(.metric_mlm_sb(cfg, met, 3, c(30, 90)),
                 "Invalid joint Satorra-Bentler test or scaling factor")
})

test_that("the distributed trace matches lavaan at identical n-weighted estimates", {
    d <- mlm_profile_data()
    # Unequal sizes, case deletion, a changed marker, nuisance residual
    # covariance, and a large common translation of that marker.
    d <- transform(d, y2 = y2 + 80)
    m <- "f =~ y1 + y2 + y3 + y4\ny1 ~~ y4"
    cfg <- cluster_invariance(d, "cluster", m, estimator = "MLM",
        likelihood = "wishart")$configural
    run <- .metric_run_profile
    polished <- NULL
    local_mocked_bindings(.metric_run_profile = function(..., n_weighted = FALSE) {
        ans <- run(..., n_weighted = n_weighted)
        if (n_weighted) polished <<- ans
        ans
    })
    prof <- cluster_metric(cfg, "y2", return_lavaan = TRUE)
    sb <- prof$profile$likelihood_ratio_scaled
    expect_identical(sb$status, "ok", info = sb$reason)
    expect_gt(sb$endpoint$accepted_updates, 0L)
    expect_false(isTRUE(all.equal(sb$endpoint$ratios, prof$common$final, tolerance = 1e-5)))
    expect_lt(sb$endpoint$score_decrement, 1e-8)
    expect_equal(prof$profile$final_chisq, sum(vapply(prof$lavaan_fits, function(fit) {
        unname(lavaan::fitMeasures(fit, "chisq"))
    }, numeric(1))))

    j_m <- "f =~ y2 + y1 + y3 + y4\ny1 ~~ y4"
    args <- list(model = j_m, data = d, group = "cluster", group.equal = "loadings",
                 estimator = "MLM", likelihood = "wishart", meanstructure = TRUE,
                 ceq.simple = FALSE)
    j <- do.call(lavaan::cfa, args)
    pt <- lavaan::parTable(j)
    conditional <- lapply(polished$fits, lavaan::parTable)
    key <- function(pt) paste(pt$lhs, pt$op, pt$rhs)
    # Lavaan orders the residual covariance consistently in this model.
    free <- pt[pt$free > 0L, ]
    start <- vapply(seq_len(nrow(free)), function(i) {
        local <- conditional[[free$group[i]]]
        local$est[match(key(free[i, ]), key(local))]
    }, numeric(1))
    fixed <- do.call(lavaan::cfa, c(args, list(do.fit = FALSE, optim.force.converged = TRUE,
        start = start, test = c("standard", "satorra.bentler"), se = "none")))
    expect_equal(unname(lavaan::coef(fixed)), start, tolerance = 1e-12)
    tests <- lavaan::lavInspect(fixed, "test")
    expect_equal(sb$joint_metric_chisq, tests$standard$stat, tolerance = 1e-10)
    expect_equal(sb$metric_trace, tests$satorra.bentler$trace.UGamma, tolerance = 1e-10)
    expect_equal(sb$configural_trace, sum(vapply(attr(cfg, "lavaan_fits"), function(fit) {
        lavaan::lavInspect(fit, "test")$satorra.bentler$trace.UGamma
    }, numeric(1))), tolerance = 1e-10)
})

test_that("unequal schools benefit from a separate n-weighted robust endpoint", {
    withr::local_seed(453)
    n <- c(36L, 64L, 190L, 610L)
    d <- do.call(rbind, lapply(seq_along(n), function(j) {
        f <- stats::rnorm(n[j])
        e <- matrix((stats::rchisq(4 * n[j], 12) - 12) / sqrt(24) * .45, n[j])
        data.frame(school = letters[j], y1 = f + e[, 1], y2 = (.6 + j / 6) * f + e[, 2] + j / 2,
                   y3 = 1.1 * f + e[, 3], y4 = .9 * f + e[, 4])
    }))
    m <- "f =~ y1 + y2 + y3 + y4"
    p <- cluster_invariance(d, "school", m, cluster.equal = "loadings", marker = "y1",
        estimator = "MLM", likelihood = "wishart", cfi_robust = TRUE)$result$profile
    sb <- p$likelihood_ratio_scaled
    expect_identical(sb$status, "ok", info = sb$reason)
    expect_gt(sb$endpoint$initial_score_decrement, 1e-4)
    expect_lt(sb$endpoint$score_decrement, 1e-8)
    joint <- function(equal) lavaan::cfa(m, d, group = "school", estimator = "MLM",
        likelihood = "wishart", meanstructure = TRUE, group.equal = equal)
    lrt <- lavaan::lavTestLRT(joint(character()), joint("loadings"),
        method = "satorra.bentler.2001", test = "satorra.bentler", check_nested = FALSE)
    expect_equal(sb$statistic, lrt[2, "Chisq diff"], tolerance = 1e-5)
    expect_equal(sb$df, lrt[2, "Df diff"])
    expect_equal(sb$scaling_factor, attr(lrt, "scale")[2], tolerance = 1e-5)
    expected_delta <- diff(lrt$Chisq)
    # At these sizes, the legacy Wishart discrepancy optimized with n-1
    # weights differs visibly from lavaan's reported Wishart discrepancy.
    expect_gt(expected_delta - p$likelihood_ratio$statistic, .001)
    expect_equal(sb$joint_metric_chisq - sb$joint_configural_chisq, expected_delta,
                 tolerance = 1e-5)
    # The CFI target must be the n-weighted robust endpoint, not the
    # nominal n-1 discrepancy used by the reported LR.
    cfi <- p$fit_indices$cfi
    metric_fit <- joint("loadings")
    expect_identical(cfi$status, "ok", info = cfi$reason)
    expect_equal(cfi$target$chisq, unname(lavaan::fitMeasures(metric_fit, "chisq")),
                 tolerance = 1e-5)
    expect_equal(cfi$target$trace,
                 unname(lavaan::lavInspect(metric_fit, "test")$satorra.bentler$trace.UGamma),
                 tolerance = 1e-5)
    expect_identical(cfi$target$df, as.numeric(lavaan::fitMeasures(metric_fit, "df")))
    nominal_metric <- sb$joint_configural_chisq + p$likelihood_ratio$statistic
    expect_gt(abs(cfi$target$chisq - nominal_metric), .001)
})

test_that("saturated MLM configural endpoints work without a mean structure", {
    d <- lavaan::HolzingerSwineford1939
    cfg <- cluster_fit(d, "school", "f =~ x1 + x2 + x3",
        constraint = "none", estimator = "MLM", likelihood = "wishart",
        meanstructure = FALSE, std.lv = TRUE, store.vcov = TRUE,
        return_lavaan = TRUE, swain_correction = FALSE, warn = FALSE)
    expect_true(all(cfg$df.scaled == 0))
    prof <- cluster_metric(cfg, "x2")
    sb <- prof$profile$likelihood_ratio_scaled
    expect_identical(sb$status, "ok", info = sb$reason)
    expect_equal(sb$joint_configural_chisq, 0, tolerance = 1e-8)
    jcfg <- lavaan::cfa("f =~ x2 + x1 + x3", d, group = "school",
        estimator = "MLM", likelihood = "wishart", meanstructure = FALSE)
    jmetric <- lavaan::cfa("f =~ x2 + x1 + x3", d, group = "school",
        estimator = "MLM", likelihood = "wishart", meanstructure = FALSE,
        group.equal = "loadings")
    sb_expected <- lavaan::lavTestLRT(jcfg, jmetric, method = "satorra.bentler.2001",
        test = "satorra.bentler", check_nested = FALSE)
    expect_equal(sb$statistic, sb_expected[2, "Chisq diff"], tolerance = 1e-7)
    expect_equal(sb$df, 2)
    sb_metric <- lavaan::lavInspect(jmetric, "test")$satorra.bentler
    expect_lt(sb_metric$scaled.test.stat, sb_metric$trace.UGamma)
    expect_identical(prof$profile$fit_indices,
        list(status = "ok", rmsea_robust = 0, rmsea_diff_robust = 0,
             vs_configural = list(status = "ok", rmsea_diff_robust = 0)))
    with_swain <- cluster_metric(cfg, "x2", metric_rmsea_swain = TRUE)
    expect_identical(with_swain$profile$fit_indices$swain$status, "ok")
    expect_identical(with_swain$profile$fit_indices$swain$rmsea_robust, 0)
})

test_that("joint MLM fit indices clamp each unscaled excess separately", {
    # Exact zero metric excess; RMSEA-D must subtract the negative
    # configural excess, not its clamped value.
    cfg <- list(chisq = 1, trace = 4, df = 3)
    met <- list(chisq = 8, trace = 8, df = 5)
    indices <- .metric_mlm_fit_indices(cfg, met, c(16, 20))
    expect_identical(indices$status, "ok")
    expect_identical(indices$rmsea_robust, 0)
    expect_equal(indices$rmsea_diff_robust, sqrt(2 * 3 / (34 * 2)))
})

test_that("experimental metric Swain accepts fractional local df and no mean structure", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    cfg <- cluster_fit(d, "school", model, constraint = "none", estimator = "MLM",
        likelihood = "wishart", meanstructure = FALSE, store.vcov = TRUE,
        return_lavaan = TRUE, swain_correction = FALSE, warn = FALSE)
    prof <- cluster_metric(cfg, "x2", metric_rmsea_swain = TRUE, max_steps = 25)
    swain <- prof$profile$fit_indices$swain
    expect_identical(swain$status, "ok", info = swain$reason)
    expect_equal(swain$df_local, 7 / 2)
    jm <- lavaan::cfa("f =~ x2 + x1 + x3 + x4", d, group = "school", estimator = "MLM",
        likelihood = "wishart", meanstructure = FALSE, group.equal = "loadings")
    sb <- lavaan::lavInspect(jm, "test")$satorra.bentler
    n <- lavaan::lavInspect(jm, "nobs")
    q <- (sqrt(1 + 8 * (10 - 7 / 2)) - 1) / 2
    f <- 1 - (172 - q * (2 * q^2 + 3 * q - 1)) * mean(1 / (n - 1)) / (12 * (7 / 2))
    expect_equal(swain$correction_factor, f)
    expect_equal(swain$rmsea_robust, sqrt(2 * max(f * sb$scaled.test.stat - sb$trace.UGamma, 0) /
        (sum(n - 1) * 7)), tolerance = 1e-5)
})

test_that("experimental metric Swain verifies group-specific free means and fails separately", {
    d <- lavaan::HolzingerSwineford1939
    vars <- paste0("x", 1:4)
    model <- "f =~ x1 + x2 + x3 + x4"
    fit <- lavaan::cfa(model, d, group = "school", meanstructure = TRUE,
        group.equal = c("loadings", "intercepts"))
    expect_false(.metric_mlm_swain_free_means(fit, vars, 2))

    d <- mlm_profile_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(d, "cluster", model, estimator = "MLM",
        likelihood = "wishart")$configural
    base <- cluster_metric(cfg, "y2")
    base_cfi <- cluster_metric(cfg, "y2", cfi_robust = TRUE)
    local_mocked_bindings(.metric_mlm_swain_free_means = function(...) FALSE)
    withheld <- cluster_metric(cfg, "y2", metric_rmsea_swain = TRUE, cfi_robust_swain = TRUE)
    indices <- withheld$profile$fit_indices
    expect_identical(indices$swain$status, "unavailable")
    expect_match(indices$swain$reason, "unrestricted observed means")
    expect_null(indices$swain$rmsea_robust)
    expect_identical(indices$cfi$status, "ok")
    expect_equal(indices$cfi$cfi_robust, base_cfi$profile$fit_indices$cfi$cfi_robust,
                 tolerance = 1e-12)
    expect_identical(indices$cfi_swain$status, "unavailable")
    expect_match(indices$cfi_swain$reason, "unrestricted observed means")
    expect_equal(indices[names(base$profile$fit_indices)], base$profile$fit_indices)
    expect_equal(withheld$profile$likelihood_ratio_scaled, base$profile$likelihood_ratio_scaled)
    expect_equal(withheld$profile$likelihood_ratio, base$profile$likelihood_ratio)

    expect_error(cluster_metric(cfg, "y2", method = "md", metric_rmsea_swain = TRUE),
                 "metric_rmsea_swain.*profile")
    expect_error(cluster_invariance(cfg, cluster.equal = c("loadings", "intercepts"),
        marker = "y2", metric_rmsea_swain = TRUE), "metric_rmsea_swain.*metric model")
    ordinary <- cluster_invariance(d, "cluster", model, cluster.equal = "loadings",
        marker = "y2", swain_correction = FALSE, metric_rmsea_swain = TRUE,
        cfi_robust_swain = TRUE)$result
    expect_true(is.finite(ordinary$profile$likelihood_ratio$p_value))
    expect_identical(ordinary$profile$fit_indices$swain$status, "unavailable")
    expect_match(ordinary$profile$fit_indices$swain$reason, "MLM Wishart")
    expect_identical(ordinary$profile$fit_indices$cfi$status, "unavailable")
    expect_match(ordinary$profile$fit_indices$cfi$reason, "MLM Wishart")
    expect_identical(ordinary$profile$fit_indices$cfi_swain$status, "unavailable")
    expect_output(print(ordinary), "Robust CFI unavailable")
})
