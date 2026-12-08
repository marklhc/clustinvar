mlm_profile_data <- function() {
    set.seed(1124)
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
    expect_equal(sb$statistic, lrt[2, "Chisq diff"], tolerance = 1e-7)
    expect_equal(sb$df, lrt[2, "Df diff"])
    expect_equal(sb$p_value, lrt[2, "Pr(>Chisq)"], tolerance = 1e-7)
    expect_equal(sb$scaling_factor, attr(lrt, "scale")[2], tolerance = 1e-7)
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
    expect_equal(indices$rmsea_robust, unname(absolute), tolerance = 1e-7)
    expect_equal(indices$rmsea_diff_robust, unname(increment), tolerance = 1e-7)
    expect_equal(indices$rmsea_robust, unname(lavaan::fitMeasures(jmetric, "rmsea.robust")),
                 tolerance = 1e-7)
    expect_equal(indices$rmsea_diff_robust, lrt[2, "RMSEA"] * sqrt(n / (n - j)),
                 tolerance = 1e-7)
    expect_false(isTRUE(all.equal(indices$rmsea_robust,
        unname(lavaan::fitMeasures(jmetric, "rmsea.scaled")))))
    expect_null(indices[["swain"]]) # configural Swain was enabled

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
        likelihood = "wishart", swain_correction = FALSE, metric_rmsea_swain = TRUE)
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
    expect_equal(swain$rmsea_robust, unname(expected), tolerance = 1e-7)
    expect_equal(swain$correction_factor, factor, tolerance = 1e-7)
    expect_equal(swain$effective_n, effective_n)
    expect_equal(swain$df_local, local_df)
    expect_equal(adj$profile$fit_indices[names(indices)], indices)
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
    expect_identical(early$profile$fit_indices, early$profile$likelihood_ratio_scaled)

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
    expect_identical(sensitivity$profile$fit_indices, sensitivity$profile$likelihood_ratio_scaled)
    sensitivity_swain <- cluster_metric(cfg, "y2", admissibility = "allow",
        metric_rmsea_swain = TRUE)
    expect_identical(sensitivity_swain$profile$fit_indices$swain,
                     sensitivity$profile$likelihood_ratio_scaled)
    expect_equal(sensitivity_swain$profile$likelihood_ratio_unrestricted,
                 sensitivity$profile$likelihood_ratio_unrestricted)

    fits <- attr(cfg, "lavaan_fits")
    fits[[1]]@Data@X[[1]][, ] <- NA_real_
    attr(cfg, "lavaan_fits") <- fits
    no_raw <- cluster_metric(cfg, "y2")
    expect_true(is.finite(no_raw$profile$likelihood_ratio$nominal_p_value))
    expect_identical(no_raw$profile$likelihood_ratio_scaled$status, "unavailable")
    expect_match(no_raw$profile$likelihood_ratio_scaled$reason, "complete-case observations unavailable")
    expect_identical(no_raw$profile$fit_indices, no_raw$profile$likelihood_ratio_scaled)
})

test_that("joint MLM refits do not substitute empirical Gamma for custom nacov", {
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
    expect_identical(custom$profile$fit_indices, custom$profile$likelihood_ratio_scaled)
    custom_swain <- cluster_metric(custom_cfg, "y2", metric_rmsea_swain = TRUE)
    expect_identical(custom_swain$profile$fit_indices$swain, custom$profile$fit_indices)
})

test_that("joint MLM scaling never silently falls back to an unscaled test", {
    cfg <- cluster_invariance(mlm_profile_data(), "cluster", "f =~ y1 + y2 + y3 + y4",
        estimator = "MLM", likelihood = "wishart")$configural
    lrt <- lavaan::lavTestLRT
    for (problem in c("unscaled", "invalid scale")) {
        local({
            local_mocked_bindings(lavTestLRT = function(...) {
                ans <- lrt(...)
                if (problem == "unscaled") attr(ans, "scaled") <- FALSE
                else attr(ans, "scale")[2L] <- -1
                ans
            }, .package = "lavaan")
            prof <- cluster_metric(cfg, "y2")
            expect_true(is.finite(prof$profile$likelihood_ratio$nominal_p_value))
            sb <- prof$profile$likelihood_ratio_scaled
            expect_identical(sb$status, "unavailable")
            expect_match(sb$reason, "Invalid joint Satorra-Bentler test or scaling factor")
            expect_identical(prof$profile$fit_indices, sb)
        })
    }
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
        list(status = "ok", rmsea_robust = 0, rmsea_diff_robust = 0))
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
        (sum(n - 1) * 7)), tolerance = 1e-7)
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
    local_mocked_bindings(.metric_mlm_swain_free_means = function(...) FALSE)
    withheld <- cluster_metric(cfg, "y2", metric_rmsea_swain = TRUE)
    indices <- withheld$profile$fit_indices
    expect_identical(indices$swain$status, "unavailable")
    expect_match(indices$swain$reason, "unrestricted observed means")
    expect_null(indices$swain$rmsea_robust)
    expect_equal(indices[names(base$profile$fit_indices)], base$profile$fit_indices)
    expect_equal(withheld$profile$likelihood_ratio_scaled, base$profile$likelihood_ratio_scaled)
    expect_equal(withheld$profile$likelihood_ratio, base$profile$likelihood_ratio)

    expect_error(cluster_metric(cfg, "y2", method = "md", metric_rmsea_swain = TRUE),
                 "metric_rmsea_swain.*profile")
    expect_error(cluster_invariance(cfg, cluster.equal = c("loadings", "intercepts"),
        marker = "y2", metric_rmsea_swain = TRUE), "metric_rmsea_swain.*metric model")
    ordinary <- cluster_invariance(d, "cluster", model, cluster.equal = "loadings",
        marker = "y2", swain_correction = FALSE, metric_rmsea_swain = TRUE)$result
    expect_true(is.finite(ordinary$profile$likelihood_ratio$p_value))
    expect_identical(ordinary$profile$fit_indices$swain$status, "unavailable")
    expect_match(ordinary$profile$fit_indices$swain$reason, "MLM Wishart")
})
