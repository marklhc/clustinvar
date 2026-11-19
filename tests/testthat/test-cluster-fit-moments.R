test_that("moment input reproduces raw-data configural fits", {
    set.seed(310)
    dat <- do.call(rbind, lapply(1:3, function(j) {
        f <- rnorm(180, mean = j / 2)
        data.frame(group = j, y1 = f + rnorm(180, sd = .6),
                   y2 = .8 * f + rnorm(180, sd = .7),
                   y3 = 1.1 * f + rnorm(180, sd = .5),
                   y4 = .7 * f + rnorm(180, sd = .7))
    }))
    groups <- split(dat[paste0("y", 1:4)], dat$group)
    moments <- lapply(groups, function(x) list(covariance = cov(x),
                                               mean = colMeans(x), n = nrow(x)))
    model <- "f =~ y1 + y2 + y3 + y4"
    fit_moments <- function(x, model_syntax = model, return_lavaan = TRUE, ...) {
        cluster_fit(model = model_syntax,
            sample.cov = lapply(x, `[[`, "covariance"),
            sample.mean = lapply(x, `[[`, "mean"),
            sample.nobs = stats::setNames(vapply(x, `[[`, numeric(1), "n"), names(x)),
            return_lavaan = return_lavaan, swain_correction = FALSE, adjust = NULL, ...)
    }
    raw <- cluster_fit(dat, cluster = "group", model = model,
        constraint = "none", meanstructure = TRUE, se = "standard",
        information = "expected", store.vcov = TRUE, return_lavaan = TRUE,
        swain_correction = FALSE, adjust = NULL)
    moment_fit <- fit_moments(moments)
    expect_s3_class(moment_fit, "cluster_fit")
    expect_equal(moment_fit$chisq, raw$chisq, tolerance = 1e-5)
    expect_true(all(moment_fit$admissible))
    expect_equal(cluster_metric(moment_fit, "y1", method = "md")$md$Q,
                 cluster_metric(raw, "y1", method = "md")$md$Q, tolerance = 1e-5)
    expect_equal(cluster_scalar(moment_fit, "y1", method = "md")$md$Q,
                 cluster_scalar(raw, "y1", method = "md")$md$Q, tolerance = 1e-5)
    expect_true(all(vapply(attr(moment_fit, "provenance"), function(z) {
        identical(z$estimator, "ML") && identical(z$estimator.effective, "ML") &&
            identical(z$test, "standard") && identical(z$likelihood, "wishart")
    }, logical(1))))
    pooled_ci <- pool_cluster_chisq(moment_fit, use_swain = FALSE, rmsea_ci = TRUE)
    expect_true(is.finite(pooled_ci$rmsea.ci.lower))
    expect_true(is.finite(pooled_ci$rmsea.ci.upper))
    swain_fit <- cluster_fit(model = model,
        sample.cov = lapply(moments, `[[`, "covariance"),
        sample.mean = lapply(moments, `[[`, "mean"),
        sample.nobs = vapply(moments, `[[`, numeric(1), "n"),
        return_lavaan = FALSE)
    expect_true(all(c("chisq.swain", "pvalue.swain", "pvalue.swain.adj", "rmsea.swain") %in%
                    names(swain_fit)))
    expect_equal(swain_fit$pvalue.swain,
        pchisq(swain_fit$chisq.swain, swain_fit$df, lower.tail = FALSE), tolerance = 1e-12)
    permuted <- lapply(moments, function(z) {
        vars <- rev(colnames(z$covariance))
        list(covariance = z$covariance[vars, vars], mean = z$mean[vars], n = z$n)
    })
    expect_equal(fit_moments(permuted)$chisq,
                 moment_fit$chisq, tolerance = 1e-8)
    metric_profile <- cluster_metric(moment_fit, "y1", max_steps = 10)
    scalar_profile <- cluster_scalar(moment_fit, "y1", max_steps = 10)
    expect_identical(metric_profile$profile$status, "score_converged")
    expect_identical(scalar_profile$profile$status, "score_converged")
    joint_metric <- lavaan::cfa(model, data = dat, group = "group",
        group.equal = "loadings", meanstructure = TRUE, likelihood = "wishart")
    joint_scalar <- lavaan::cfa(model, data = dat, group = "group",
        group.equal = c("loadings", "intercepts"), meanstructure = TRUE,
        likelihood = "wishart")
    joint_configural <- lavaan::cfa(model, data = dat, group = "group",
        meanstructure = TRUE, likelihood = "wishart")
    configural_chisq <- unname(lavaan::fitMeasures(joint_configural, "chisq"))
    expect_equal(metric_profile$profile$likelihood_ratio$statistic,
        unname(lavaan::fitMeasures(joint_metric, "chisq")) - configural_chisq,
        tolerance = 1e-4)
    expect_equal(scalar_profile$profile$likelihood_ratio$statistic,
        unname(lavaan::fitMeasures(joint_scalar, "chisq")) - configural_chisq,
        tolerance = 1e-4)
    lrt_unrestricted <- fit_moments(moments,
        model_syntax = paste(model, "y1 ~~ y2", sep = "\n"))
    covariance_lrt <- cluster_lrt(moment_fit, lrt_unrestricted,
                                   swain_correction = FALSE, adjust = NULL)
    expect_true(all(is.finite(covariance_lrt$chisq.diff)))
    altered_moments <- moments
    altered_moments[[1]]$mean[1] <- altered_moments[[1]]$mean[1] + .1
    altered_fit <- fit_moments(altered_moments)
    expect_error(cluster_lrt(moment_fit, altered_fit), "different data or sample moments")
    no_means <- lapply(moments, function(z) z[c("covariance", "n")])
    cfg_covonly <- cluster_fit(model = model,
        sample.cov = lapply(no_means, `[[`, "covariance"),
        sample.nobs = stats::setNames(vapply(no_means, `[[`, numeric(1), "n"), names(no_means)),
        return_lavaan = TRUE)
    expect_s3_class(cluster_metric(cfg_covonly, "y1", method = "md"), "cluster_metric")
    expect_error(cluster_scalar(cfg_covonly, "y1", method = "md"), "mean structure")
    mixed <- moments; mixed[[1]]$mean <- NULL
    expect_error(fit_moments(mixed), "all clusters or none")
    invalid <- moments; invalid[[1]]$covariance[1, 2] <- NA_real_
    expect_error(fit_moments(invalid), "positive-definite")
    expect_error(fit_moments(moments, likelihood = "normal"), "cannot override")
    expect_error(fit_moments(moments, test = "none"), "cannot override")
    expect_error(fit_moments(moments, test = "satorra.bentler"), "cannot override")
    expect_error(suppressWarnings(cluster_fit(model =
        "f =~ trstprl + trstlgl + trstplc + trstplt + trstprt",
        sample.cov = lapply(ess4_trust_moments[1:2], `[[`, "covariance"),
        sample.mean = lapply(ess4_trust_moments[1:2], `[[`, "mean"),
        sample.nobs = vapply(ess4_trust_moments[1:2], `[[`, numeric(1), "n"),
        control = list(iter.max = 1))), "Cluster 'BE' fit did not converge")

    single <- cluster_fit(model = model, sample.cov = moments[[1]]$covariance,
                          sample.mean = moments[[1]]$mean, sample.nobs = moments[[1]]$n)
    expect_equal(nrow(single), 1L)
    expect_equal(single$chisq, moment_fit$chisq[1], tolerance = 1e-10)
    reordered <- cluster_fit(model = model,
        sample.cov = lapply(moments, `[[`, "covariance"),
        sample.mean = stats::setNames(lapply(rev(moments), `[[`, "mean"), rev(names(moments))),
        sample.nobs = stats::setNames(vapply(rev(moments), `[[`, numeric(1), "n"), rev(names(moments))))
    expect_equal(reordered$chisq, moment_fit$chisq, tolerance = 1e-10)
    option_fit <- cluster_fit(model = model,
        sample.cov = lapply(moments, `[[`, "covariance"),
        sample.mean = lapply(moments, `[[`, "mean"),
        sample.nobs = vapply(moments, `[[`, numeric(1), "n"),
        constraint = "none", fit_measures = "rmsea", swain_correction = FALSE,
        adjust = NULL, return_lavaan = FALSE)
    expect_true("rmsea" %in% names(option_fit))
    expect_false("chisq.swain" %in% names(option_fit))
    expect_null(attr(option_fit, "lavaan_fits"))
    baseline_fit <- cluster_fit(model = model,
        sample.cov = lapply(moments, `[[`, "covariance"),
        sample.mean = lapply(moments, `[[`, "mean"),
        sample.nobs = vapply(moments, `[[`, numeric(1), "n"),
        fit_measures = c("cfi", "tli"), swain_correction = FALSE, adjust = NULL)
    expect_true(all(c("baseline.chisq", "baseline.df") %in% names(baseline_fit)))
    pooled_indices <- pool_cluster_chisq(baseline_fit, use_swain = FALSE,
                                         fit_indices = c("cfi", "tli"))
    expect_true(is.finite(pooled_indices$cfi))
    expect_error(cluster_fit(model = model,
        sample.cov = lapply(moments, `[[`, "covariance"),
        sample.mean = lapply(moments, `[[`, "mean"),
        sample.nobs = vapply(moments, `[[`, numeric(1), "n"),
        fit_measures = "cfi", baseline = FALSE), "require baseline fitting")
    unavailable <- cluster_fit(model = model,
        sample.cov = lapply(moments, `[[`, "covariance"),
        sample.mean = lapply(moments, `[[`, "mean"),
        sample.nobs = vapply(moments, `[[`, numeric(1), "n"),
        fit_measures = "chisq.scaled", swain_correction = FALSE, adjust = NULL)
    expect_true("chisq.scaled" %in% names(unavailable))
    expect_true(all(is.na(unavailable$chisq.scaled)))
    rescaled <- cluster_fit(model = model, sample.cov = moments[[1]]$covariance,
        sample.mean = moments[[1]]$mean, sample.nobs = moments[[1]]$n,
        sample.cov.rescale = TRUE, return_lavaan = TRUE)
    rescaled_sampstat <- lavaan::lavInspect(attr(rescaled, "lavaan_fits")[[1]], "sampstat")
    expect_equal(unname(rescaled_sampstat$cov),
        unname(moments[[1]]$covariance * (moments[[1]]$n - 1) / moments[[1]]$n),
        tolerance = 1e-10)

    # Reprofiling uses lavaan's effective sample covariance from the input
    # fit, even though conditional moment refits disable further rescaling.
    rescaled_configural <- fit_moments(moments, sample.cov.rescale = TRUE)
    rescaled_metric <- cluster_metric(rescaled_configural, "y1", max_steps = 10)
    rescaled_scalar <- cluster_scalar(rescaled_configural, "y1", max_steps = 10)
    expect_true(all(rescaled_metric$diagnostics$cluster_profile$discrepancy_error < 1e-5))
    expect_true(all(rescaled_scalar$diagnostics$cluster_profile$discrepancy_error < 1e-5))
    sample_covariances <- lapply(moments, `[[`, "covariance")
    sample_means <- lapply(moments, `[[`, "mean")
    sample_sizes <- vapply(moments, `[[`, numeric(1), "n")
    joint_moments_fit <- function(equal = character()) lavaan::cfa(
        model, sample.cov = sample_covariances, sample.mean = sample_means,
        sample.nobs = sample_sizes, sample.cov.rescale = TRUE,
        meanstructure = TRUE, likelihood = "wishart", group.equal = equal)
    joint_rescaled_configural <- joint_moments_fit()
    joint_rescaled_metric <- joint_moments_fit("loadings")
    joint_rescaled_scalar <- joint_moments_fit(c("loadings", "intercepts"))
    expect_equal(rescaled_metric$profile$final_chisq,
        unname(lavaan::fitMeasures(joint_rescaled_metric, "chisq")), tolerance = 1e-4)
    expect_equal(rescaled_scalar$profile$final_chisq,
        unname(lavaan::fitMeasures(joint_rescaled_scalar, "chisq")), tolerance = 1e-4)
    expect_equal(rescaled_metric$profile$likelihood_ratio$statistic,
        unname(lavaan::fitMeasures(joint_rescaled_metric, "chisq")) -
            unname(lavaan::fitMeasures(joint_rescaled_configural, "chisq")),
        tolerance = 1e-4)
    expect_equal(rescaled_scalar$profile$likelihood_ratio$statistic,
        unname(lavaan::fitMeasures(joint_rescaled_scalar, "chisq")) -
            unname(lavaan::fitMeasures(joint_rescaled_configural, "chisq")),
        tolerance = 1e-4)

    # An unused fourth covariance variable must not affect modeled P or the
    # sample-size check; df=0 alone also does not make a valid fit inadmissible.
    set.seed(10)
    f <- rnorm(300)
    extra_dat <- data.frame(y1 = f + rnorm(300), y2 = .8 * f + rnorm(300),
                            y3 = 1.1 * f + rnorm(300), y4 = rnorm(300))
    extra_cov <- cov(extra_dat)
    saturated <- cluster_fit(model = "f =~ y1+y2+y3",
        sample.cov = extra_cov[1:3, 1:3], sample.mean = colMeans(extra_dat[1:3]),
        sample.nobs = nrow(extra_dat))
    expect_equal(attr(saturated, "P"), 3L)
    expect_equal(saturated$df, 0)
    expect_true(is.na(saturated$pvalue))
    expect_true(saturated$admissible)
    expect_identical(saturated$admissibility_note, "")
    extra_cov_input <- cluster_fit(model = "f =~ y1+y2+y3",
        sample.cov = extra_cov, sample.mean = colMeans(extra_dat),
        sample.nobs = 4)
    expect_equal(attr(extra_cov_input, "P"), 3L)
    expect_error(cluster_fit(model = model, sample.cov = moments[[1]]$covariance,
        sample.nobs = moments[[1]]$n, constraint = "loadings"),
        "supports only")
    expect_null(attr(cluster_fit(model = model, sample.cov = moments[[1]]$covariance,
        sample.nobs = moments[[1]]$n, return_lavaan = FALSE), "lavaan_fits"))
})
