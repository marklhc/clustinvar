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
    expect_equal(prof$md, cluster_metric(cfg, "y2", method = "md")$md)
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

    direct <- cluster_metric(cfg, "y2")
    expect_equal(direct$profile$likelihood_ratio_scaled, sb)
    expect_equal(direct$common$final, prof$common$final)
    expect_null(direct$lavaan_fits)
    expect_equal(direct$profile$likelihood_ratio, lr)
    expect_error(cluster_scalar(cfg, "y2"), 'method = "md"')
    expect_error(cluster_invariance(d, "cluster", m, cluster.equal = c("loadings", "intercepts"),
        marker = "y2", estimator = "MLM", likelihood = "wishart"), 'method = "md"')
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

    sensitivity <- cluster_metric(cfg, "y2", admissibility = "allow")
    expect_true(is.finite(sensitivity$profile$likelihood_ratio_unrestricted$nominal_p_value))
    expect_identical(sensitivity$profile$likelihood_ratio_scaled$status, "unavailable")
    expect_match(sensitivity$profile$likelihood_ratio_scaled$reason, "sensitivity")

    fits <- attr(cfg, "lavaan_fits")
    fits[[1]]@Data@X[[1]][, ] <- NA_real_
    attr(cfg, "lavaan_fits") <- fits
    no_raw <- cluster_metric(cfg, "y2")
    expect_true(is.finite(no_raw$profile$likelihood_ratio$nominal_p_value))
    expect_identical(no_raw$profile$likelihood_ratio_scaled$status, "unavailable")
    expect_match(no_raw$profile$likelihood_ratio_scaled$reason, "complete-case observations unavailable")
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
})
