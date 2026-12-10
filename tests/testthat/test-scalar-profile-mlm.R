scalar_mlm_data <- function() {
    withr::with_seed(20261116, {
        d <- do.call(rbind, lapply(1:3, function(j) {
            n <- c(120, 180, 240)[j]
            eta <- rnorm(n, c(-.8, .3, 1.2)[j], c(.9, 1.1, .8)[j])
            y <- outer(eta, c(1, .8, 1.2, .7)) + matrix(rnorm(n * 4, sd = .7), n, 4)
            y <- sweep(y, 2, c(0, .4, -.3, .2), "+")
            if (j == 3) y[, 2] <- y[, 2] + .25
            colnames(y) <- paste0("y", 1:4)
            data.frame(cluster = as.character(j), y)
        }))
        d$y3[c(2, 125, 500)] <- NA_real_
        d
    })
}

test_that("MLM scalar certification is invariant to centering the marker", {
    d <- lavaan::HolzingerSwineford1939
    fit <- function(data) {
        cluster_invariance(data, "school", "f =~ x1 + x2 + x3",
            cluster.equal = c("loadings", "intercepts"), marker = "x2",
            estimator = "MLM", likelihood = "wishart", max_steps = 25)$result$profile
    }
    original <- fit(d)
    shifted <- fit(transform(d, x2 = x2 - mean(x2)))
    for (slot in c("likelihood_ratio_scaled", "likelihood_ratio_scaled_vs_metric", "fit_indices")) {
        expect_identical(original[[slot]]$status, "ok", info = original[[slot]]$reason)
        # Independent lavaan refits differ slightly, especially in the small p-values.
        expect_equal(original[[slot]], shifted[[slot]], tolerance = 5e-5)
    }
})

test_that("a large common marker translation preserves the scalar profile and raw outputs", {
    d <- scalar_mlm_data()
    shift <- 10000
    fit <- function(data) {
        cluster_invariance(data, "cluster", "f =~ y1 + y2 + y3 + y4",
            cluster.equal = c("loadings", "intercepts"), marker = "y2",
            estimator = "MLM", likelihood = "wishart", return_lavaan = TRUE,
            scalar_rmsea_swain = TRUE, cfi_robust_swain = TRUE, max_steps = 25)$result
    }
    a <- fit(d)
    b <- fit(transform(d, y2 = y2 + shift))
    expect_identical(b$profile$status, "score_converged")
    expect_equal(b$md$Q, a$md$Q, tolerance = 1e-6)
    for (slot in c("likelihood_ratio_scaled", "likelihood_ratio_scaled_vs_metric", "fit_indices")) {
        expect_identical(b$profile[[slot]]$status, "ok", info = b$profile[[slot]]$reason)
        expect_equal(b$profile[[slot]], a$profile[[slot]], tolerance = 1e-5)
    }
    delta <- diag(6L)
    delta[4:6, 1:3] <- -shift * diag(3L)
    inv_delta <- diag(6L)
    inv_delta[4:6, 1:3] <- shift * diag(3L)
    shifted <- function(x) stats::setNames(drop(delta %*% x), names(x))
    expect_equal(b$common$md, shifted(a$common$md), tolerance = 1e-6)
    expect_equal(b$common$final, shifted(a$common$final), tolerance = 1e-6)
    expect_equal(b$common$profile_covariance, delta %*% a$common$profile_covariance %*% t(delta),
                 tolerance = 1e-5)
    expect_equal(b$profile$expected_profile_information,
                 crossprod(inv_delta, a$profile$expected_profile_information %*% inv_delta),
                 tolerance = 1e-5)
    expect_equal(as.numeric(tail(b$trace[names(b$common$final)], 1L)), unname(b$common$final))
    expect_equal(tail(b$trace$max_absolute_score, 1L), max(abs(b$profile$score)))
    expect_equal(b$profile$robust_endpoints$scalar$coordinates,
                 shifted(a$profile$robust_endpoints$scalar$coordinates), tolerance = 1e-6)
    for (id in b$cluster) {
        implied <- function(z) lavaan::lavInspect(z$lavaan_fits[[id]], "implied")$mean
        target <- implied(a)
        target["y2"] <- target["y2"] + shift
        expect_equal(implied(b), target, tolerance = 1e-6)
        expect_equal(lavaan::lavInspect(b$lavaan_fits[[id]], "est")$nu["y2", 1L], 0)
    }
})

test_that("exact fits allow robust absolute indices and only valid SB references", {
    withr::local_seed(1204)
    n <- c(71L, 119L)
    a <- c(1, .8, 1.15)
    b <- c(2, -.2, .3)
    d <- do.call(rbind, lapply(seq_along(n), function(g) {
        orthogonal <- qr.Q(qr(cbind(1, matrix(stats::rnorm(3 * n[g]), n[g]))))[, -1L]
        cov <- (.8 + .3 * g) * tcrossprod(a) + diag(c(.6, .7, 1) + .1 * g)
        x <- sweep(sqrt(n[g] - 1) * orthogonal %*% chol(cov), 2L, b + g * a, "+")
        colnames(x) <- paste0("y", 1:3)
        data.frame(school = g, x)
    }))
    cfg <- cluster_invariance(d, "school", "f =~ y1 + y2 + y3",
        estimator = "MLM", likelihood = "wishart")$configural
    metric <- cluster_metric(cfg, "y1", metric_rmsea_swain = TRUE)$profile
    scalar <- cluster_scalar(cfg, "y1", scalar_rmsea_swain = TRUE)$profile
    for (p in list(metric, scalar)) {
        expect_identical(p$likelihood_ratio_scaled$status, "ok", info = p$likelihood_ratio_scaled$reason)
        expect_equal(p$likelihood_ratio_scaled$statistic, 0, tolerance = 1e-8)
        expect_identical(p$fit_indices$status, "ok")
        expect_identical(p$fit_indices$rmsea_robust, 0)
        expect_identical(p$fit_indices$swain$status, "ok")
        expect_identical(p$fit_indices$swain$rmsea_robust, 0)
    }
    expect_identical(scalar$likelihood_ratio_scaled_vs_metric$status, "unavailable")
    expect_match(scalar$likelihood_ratio_scaled_vs_metric$reason, "positive-df metric.*perfect-fit override")
    expect_identical(scalar$fit_indices$vs_configural$rmsea_diff_robust, 0)
    expect_identical(metric$fit_indices$rmsea_diff_robust, 0)
})

test_that("robust endpoint cancellation uses the Wishart sample-size tolerance", {
    blocks <- list(list(trace = 3, information = matrix(1), meat = matrix(1), df = 2))
    summaries <- list(list(moments = list(n = 1e7)))
    polished <- list(summary = list(final_chisq = -1e-7))
    expect_identical(.profile_mlm_endpoint_stats(blocks, summaries, polished, 1L)$chisq, 0)
    polished$summary$final_chisq <- -1e-6
    expect_error(.profile_mlm_endpoint_stats(blocks, summaries, polished, 1L),
                 "Invalid robust endpoint discrepancy")
})

test_that("MLM scalar certification preserves rank under unequal changes of units", {
    d <- scalar_mlm_data()
    fit <- function(data) {
        cluster_invariance(data, "cluster", "f =~ y1 + y2 + y3 + y4",
            cluster.equal = c("loadings", "intercepts"), marker = "y2",
            estimator = "MLM", likelihood = "wishart",
            cfi_robust_swain = TRUE, max_steps = 25)$result$profile
    }
    original <- fit(d)
    vars <- paste0("y", 1:4)
    d[vars] <- Map(`*`, d[vars], c(.01, 2, .5, 3))
    rescaled <- fit(d)
    for (slot in c("likelihood_ratio_scaled", "likelihood_ratio_scaled_vs_metric", "fit_indices")) {
        expect_identical(rescaled[[slot]]$status, "ok", info = rescaled[[slot]]$reason)
        expect_equal(rescaled[[slot]], original[[slot]], tolerance = 1e-5)
    }
    expect_true(is.finite(rescaled$fit_indices$cfi$cfi_robust))
    expect_true(is.finite(rescaled$fit_indices$cfi_swain$cfi_robust))
})

test_that("scalar MLM profiles reproduce independent joint fits and both nested comparisons", {
    raw <- scalar_mlm_data()
    # Shuffled cluster blocks and a fourth unselected cluster must not
    # participate in the inference or the Wishart normalization.
    raw <- rbind(raw[raw$cluster == "3", ], raw[raw$cluster != "3", ],
                 transform(raw[1:30, ], cluster = "unused"))
    model <- "f =~ y1 + y2 + y3 + y4"
    ans <- cluster_invariance(raw, "cluster", model, cluster.equal = c("loadings", "intercepts"),
        marker = "y2", estimator = "MLM", likelihood = "wishart", clusters = c("3", "1", "2"),
        swain_correction = TRUE, max_steps = 25)
    prof <- ans$result
    expect_equal(ans$configural$n_j, c(119, 179, 239))
    expect_true("chisq.scaled.swain" %in% names(ans$configural))
    expect_identical(prof$profile$status, "score_converged")
    md <- cluster_scalar(ans$configural, "y2", method = "md")
    expect_equal(prof$md, md$md)
    expect_match(prof$md$covariance_source, "^robust")
    expect_gt(max(abs(prof$diagnostics$loading_summaries[[1]]$covariance[1:3, 4:6])), 1e-6)
    lr <- prof$profile$likelihood_ratio
    expect_null(lr$p_value)
    expect_equal(lr$nominal_p_value, stats::pchisq(lr$statistic, 12, lower.tail = FALSE))
    expect_match(prof$common$profile_uncertainty_source, "model-based")
    expect_output(print(prof), "nominal unscaled p")

    d <- raw[raw$cluster != "unused" & stats::complete.cases(raw), ]
    groups <- c("3", "1", "2") # alternate latent-mean reference group
    fit <- function(equal, marker) {
        vars <- c(marker, setdiff(paste0("y", 1:4), marker))
        lavaan::cfa(paste("f =~", paste(vars, collapse = " + ")), d, group = "cluster",
            group.label = groups, estimator = "MLM", likelihood = "wishart",
            meanstructure = TRUE, group.equal = equal, ceq.simple = FALSE)
    }
    jc <- fit(character(), "y2")
    jm <- fit("loadings", "y2")
    js <- fit(c("loadings", "intercepts"), "y2")
    sta <- function(fit) lavaan::fitMeasures(fit, c("chisq", "df", "chisq.scaling.factor"))
    abs_s <- sta(js)
    j <- length(groups)
    n <- nrow(d)
    excess <- function(x) x["chisq"] - x["df"] * x["chisq.scaling.factor"]
    idx <- prof$profile$fit_indices
    # A different identification anchor can change the last optimizer digits.
    expect_equal(idx$rmsea_robust, unname(lavaan::fitMeasures(js, "rmsea.robust")), tolerance = 1e-5)
    expect_equal(idx$rmsea_robust,
        sqrt(j * max(excess(abs_s), 0) / ((n - j) * unname(abs_s["df"]))), tolerance = 1e-5)
    expect_null(idx[["swain"]])
    expect_null(idx[["cfi"]])
    expect_null(idx[["cfi_swain"]])
    for (level in c("configural", "metric")) {
        ref <- if (level == "metric") jm else jc
        scaled <- if (level == "metric") prof$profile$likelihood_ratio_scaled_vs_metric else
            prof$profile$likelihood_ratio_scaled
        expected <- lavaan::lavTestLRT(ref, js, method = "satorra.bentler.2001",
            test = "satorra.bentler", check_nested = FALSE)
        expect_identical(scaled$status, "ok", info = scaled$reason)
        expect_identical(scaled$reference, level)
        expect_identical(scaled$target, "scalar")
        expect_equal(scaled$df, expected[2, "Df diff"])
        expect_equal(scaled$statistic, expected[2, "Chisq diff"], tolerance = 1e-5)
        expect_equal(scaled$p_value, expected[2, "Pr(>Chisq)"], tolerance = 1e-5)
        expect_equal(scaled$scaling_factor, attr(expected, "scale")[2], tolerance = 1e-5)
        expected_rmsea <- sqrt(j * max(excess(abs_s) - excess(sta(ref)), 0) / ((n - j) * scaled$df))
        expect_equal(idx[[paste0("vs_", level)]]$rmsea_diff_robust, expected_rmsea, tolerance = 1e-5)
        expect_equal(expected_rmsea, expected[2, "RMSEA"] * sqrt(n / (n - j)), tolerance = 1e-7)
    }
    expect_equal(lr$statistic, unname(abs_s["chisq"] - sta(jc)["chisq"]), tolerance = 1e-5)
    adjusted <- cluster_invariance(raw, "cluster", model, cluster.equal = c("loadings", "intercepts"),
        marker = "y2", estimator = "MLM", likelihood = "wishart", clusters = c("3", "1", "2"),
        swain_correction = FALSE, scalar_rmsea_swain = TRUE, cfi_robust_swain = TRUE,
        max_steps = 25)
    expect_false("chisq.scaled.swain" %in% names(adjusted$configural))
    expect_output(print(adjusted$result), "Robust CFI =")
    expect_output(print(adjusted$result), "Swain-adjusted robust CFI =")
    swain <- adjusted$result$profile$fit_indices$swain
    expect_identical(swain$status, "ok", info = swain$reason)
    n_j <- as.numeric(table(d$cluster))
    eff <- j / sum(1 / (n_j - 1))
    df <- unname(abs_s["df"])
    df_local <- df / j
    h <- (sqrt(1 + 8 * (10 - df_local)) - 1) / 2
    poly <- function(x) 2 * x^3 + 3 * x^2 - x
    factor <- 1 - (poly(4) - poly(h)) / (12 * df_local * eff)
    expected_swain <- sqrt(j * max(factor * abs_s["chisq"] -
        df * abs_s["chisq.scaling.factor"], 0) / ((n - j) * df))
    expect_equal(swain$df_local, df_local)
    expect_equal(swain$effective_n, eff)
    expect_equal(swain$correction_factor, factor)
    expect_equal(swain$rmsea_robust, expected_swain, tolerance = 1e-5)
    expect_gt(swain$rmsea_robust, 0)
    expect_lt(swain$rmsea_robust, idx$rmsea_robust)
    cfi <- adjusted$result$profile$fit_indices$cfi
    cfi_swain <- adjusted$result$profile$fit_indices$cfi_swain
    baseline <- lavaan::fitMeasures(js,
        c("baseline.chisq", "baseline.df", "baseline.chisq.scaling.factor"))
    baseline_trace <- unname(baseline["baseline.df"] * baseline["baseline.chisq.scaling.factor"])
    expect_identical(cfi$status, "ok", info = cfi$reason)
    expect_equal(cfi$baseline$chisq, unname(baseline["baseline.chisq"]), tolerance = 1e-9)
    expect_equal(cfi$baseline$df, unname(baseline["baseline.df"]))
    expect_equal(cfi$baseline$trace, baseline_trace, tolerance = 1e-9)
    expect_false(cfi$weak_baseline)
    expect_identical(cfi$baseline$discrepancy_weights, "n-1")
    expect_identical(cfi$baseline$gamma_source, "retained.empirical")
    expect_identical(cfi$baseline$method, "analytic.independence")
    expect_equal(cfi$target$chisq, unname(abs_s["chisq"]), tolerance = 1e-5)
    expect_equal(cfi$target$df, unname(abs_s["df"]))
    expect_equal(cfi$target$trace, unname(abs_s["df"] * abs_s["chisq.scaling.factor"]),
                 tolerance = 1e-5)
    expect_equal(cfi$cfi_robust, unname(lavaan::fitMeasures(js, "cfi.robust")), tolerance = 1e-5)
    expect_gte(cfi$cfi_robust, 0)
    expect_lte(cfi$cfi_robust, 1)
    expect_identical(cfi_swain$status, "ok", info = cfi_swain$reason)
    expect_gte(cfi_swain$cfi_robust, 0)
    expect_lte(cfi_swain$cfi_robust, 1)
    swain_excess <- unname(factor * abs_s["chisq"] - df * abs_s["chisq.scaling.factor"])
    baseline_excess <- unname(baseline["baseline.chisq"] - baseline_trace)
    expect_equal(cfi_swain$cfi_robust, 1 - max(swain_excess, 0) /
        max(swain_excess, baseline_excess, 0), tolerance = 1e-5)
    expect_gt(cfi_swain$cfi_robust, cfi$cfi_robust)
    expect_identical(cfi_swain$baseline, cfi$baseline)
    expect_identical(cfi_swain$target, cfi$target)
    expect_identical(cfi_swain$correction_factor, swain$correction_factor)
    only_cfi <- cluster_metric(adjusted$configural, "y2", cfi_robust = TRUE)$profile$fit_indices
    expect_equal(only_cfi$cfi$baseline, cfi$baseline, tolerance = 1e-12)
    expect_equal(only_cfi$cfi$cfi_robust, unname(lavaan::fitMeasures(jm, "cfi.robust")), tolerance = 1e-5)
    expect_null(only_cfi[["cfi_swain"]])
    expect_null(only_cfi[["swain"]])
    direct_swain <- cluster_scalar(ans$configural, "y2", scalar_rmsea_swain = TRUE, max_steps = 25)
    expect_equal(direct_swain$profile$fit_indices$swain, swain, tolerance = 1e-5)
    expect_equal(direct_swain$profile$fit_indices[names(idx)], idx)
    expect_equal(direct_swain$profile$likelihood_ratio_scaled, prof$profile$likelihood_ratio_scaled)
    expect_equal(direct_swain$profile$likelihood_ratio_scaled_vs_metric,
                 prof$profile$likelihood_ratio_scaled_vs_metric)
    expect_equal(direct_swain$profile$likelihood_ratio, lr)
    expect_equal(direct_swain$md, prof$md)
    expect_equal(lavaan::lavInspect(js, "est")[[1]]$alpha[1, 1], 0)
    expect_gt(abs(lavaan::lavInspect(js, "est")[[1]]$nu["y2", 1]), .1)
    info <- lavaan::lavInspect(js, "information.expected")
    eq <- lavaan::lavInspect(js, "constraints")$ceq.jac
    expect_lt(min(eigen(info, symmetric = TRUE, only.values = TRUE)$values), 1e-10)
    basis <- qr.Q(qr(t(eq)), complete = TRUE)[, -(seq_len(nrow(eq))), drop = FALSE]
    expect_gt(min(eigen(crossprod(basis, info %*% basis),
                       symmetric = TRUE, only.values = TRUE)$values), 1e-5)

    alt <- cluster_scalar(ans$configural, "y1", max_steps = 25)
    expect_null(alt$lavaan_fits)
    expect_equal(alt$profile$fit_indices, idx, tolerance = 1e-5)
    expect_equal(alt$profile$likelihood_ratio_scaled$statistic,
                 prof$profile$likelihood_ratio_scaled$statistic, tolerance = 1e-5)
    expect_equal(alt$profile$likelihood_ratio_scaled_vs_metric$statistic,
                 prof$profile$likelihood_ratio_scaled_vs_metric$statistic, tolerance = 1e-5)
})

test_that("distributed scalar MLM failures stay local to the affected comparison", {
    cfg <- cluster_invariance(scalar_mlm_data(), "cluster", "f =~ y1 + y2 + y3 + y4",
        estimator = "MLM", likelihood = "wishart")$configural
    base <- cluster_scalar(cfg, "y2", max_steps = 25)$profile
    swain <- cluster_scalar(cfg, "y2", max_steps = 25, scalar_rmsea_swain = TRUE)$profile$fit_indices$swain
    expect_identical(swain$status, "ok", info = swain$reason)
    expect_identical(base$likelihood_ratio_scaled_vs_metric$status, "ok",
                     info = base$likelihood_ratio_scaled_vs_metric$reason)
    early <- cluster_scalar(cfg, "y2", max_steps = 0)$profile
    expect_null(early$likelihood_ratio)
    expect_identical(early$fit_indices$status, "unavailable")
    loose <- cluster_scalar(cfg, "y2", max_steps = 0,
        control = list(score_tolerance = 1e3, nuisance_tolerance = 1e3))$profile
    expect_true(is.finite(loose$likelihood_ratio$nominal_p_value))
    expect_match(loose$fit_indices$reason, "default score and nuisance tolerances")

    metric_endpoint <- .metric_mlm_endpoint
    local({
        local_mocked_bindings(.metric_mlm_endpoint = function(...) stop("simulated metric endpoint failure"))
        partial <- cluster_scalar(cfg, "y2", max_steps = 25, scalar_rmsea_swain = TRUE)$profile
        expect_equal(partial$likelihood_ratio, base$likelihood_ratio)
        expect_equal(partial$likelihood_ratio_scaled, base$likelihood_ratio_scaled)
        expect_equal(partial$fit_indices$rmsea_robust, base$fit_indices$rmsea_robust)
        expect_identical(partial$likelihood_ratio_scaled_vs_metric$status, "unavailable")
        expect_match(partial$fit_indices$vs_metric$reason, "metric endpoint failure")
        expect_null(partial$fit_indices$vs_metric$rmsea_diff_robust)
        expect_equal(partial$fit_indices$swain, swain)
    })
    local({
        local_mocked_bindings(.metric_mlm_endpoint = function(...) {
            result <- metric_endpoint(...)
            result$stats$chisq <- 1e4
            result
        })
        partial <- cluster_scalar(cfg, "y2", max_steps = 25)$profile
        expect_equal(partial$likelihood_ratio_scaled, base$likelihood_ratio_scaled)
        expect_match(partial$likelihood_ratio_scaled_vs_metric$reason, "invalid discrepancy difference")
    })
    local({
        local_mocked_bindings(.profile_mlm_configural_endpoint = function(...) stop("simulated configural trace failure"))
        partial <- cluster_scalar(cfg, "y2", max_steps = 25, scalar_rmsea_swain = TRUE)$profile
        expect_equal(partial$likelihood_ratio_scaled_vs_metric, base$likelihood_ratio_scaled_vs_metric)
        expect_equal(partial$fit_indices$rmsea_robust, base$fit_indices$rmsea_robust)
        expect_identical(partial$likelihood_ratio_scaled$status, "unavailable")
        expect_match(partial$fit_indices$vs_configural$reason, "configural trace failure")
        expect_equal(partial$fit_indices$swain, swain)
    })
    fits <- attr(cfg, "lavaan_fits")
    fits[[1]]@Data@X[[1]][, ] <- NA_real_
    attr(cfg, "lavaan_fits") <- fits
    no_raw <- cluster_scalar(cfg, "y2", max_steps = 25)$profile
    expect_equal(no_raw$likelihood_ratio, base$likelihood_ratio)
    expect_identical(no_raw$fit_indices$status, "unavailable")
    expect_match(no_raw$fit_indices$reason, "complete-case observations unavailable")
})

test_that("optional profile CFI does not fit models and isolates baseline failures", {
    cfg <- cluster_invariance(scalar_mlm_data(), "cluster", "f =~ y1 + y2 + y3 + y4",
        estimator = "MLM", likelihood = "wishart")$configural
    fitters <- list(metric = cluster_metric, scalar = cluster_scalar)
    profiles <- vector("list", length(fitters))
    lavaan_fit <- lavaan::lavaan
    independence <- .profile_mlm_independence
    fit_calls <- 0L
    independence_calls <- 0L
    local_mocked_bindings(lavaan = function(...) {
        fit_calls <<- fit_calls + 1L
        lavaan_fit(...)
    }, .package = "lavaan")
    local_mocked_bindings(.profile_mlm_independence = function(...) {
        independence_calls <<- independence_calls + 1L
        independence(...)
    })
    trim <- function(profile) {
        profile$fit_indices <- profile$fit_indices[
            setdiff(names(profile$fit_indices), c("cfi", "cfi_swain"))]
        profile$call <- NULL
        profile[grepl("elapsed", names(profile))] <- NULL
        profile
    }
    for (i in seq_along(fitters)) {
        fit <- fitters[[i]]
        count <- function(...) {
            fit_calls <<- 0L
            independence_calls <<- 0L
            result <- fit(cfg, "y2", max_steps = 25, ...)$profile
            list(profile = result, fit_calls = fit_calls,
                 independence_calls = independence_calls)
        }
        base <- count()
        adjusted <- count(cfi_robust_swain = TRUE)
        expect_gt(base$fit_calls, 0L)
        expect_identical(base$independence_calls, 0L)
        expect_identical(adjusted$independence_calls, 1L)
        expect_identical(adjusted$fit_calls, base$fit_calls)
        expect_identical(adjusted$profile$fit_indices$cfi$status, "ok")
        expect_identical(adjusted$profile$fit_indices$cfi_swain$status, "ok")
        expect_null(adjusted$profile$fit_indices[["swain"]])
        indices <- adjusted$profile$fit_indices
        expect_equal(indices[names(base$profile$fit_indices)], base$profile$fit_indices)
        expect_equal(adjusted$profile$likelihood_ratio_scaled, base$profile$likelihood_ratio_scaled)
        # Apart from the requested CFI entries, the profile must be unchanged.
        expect_equal(trim(adjusted$profile), trim(base$profile))
        profiles[[i]] <- adjusted$profile
    }
    local_mocked_bindings(.profile_mlm_independence = function(...) stop("simulated baseline failure"))
    for (i in seq_along(fitters)) {
        abs_swain <- setNames(list(TRUE), paste0(names(fitters)[i], "_rmsea_swain"))
        profile <- do.call(fitters[[i]], c(list(cfg, "y2", max_steps = 25,
            cfi_robust_swain = TRUE), abs_swain))$profile
        base <- profiles[[i]]
        expect_equal(profile$likelihood_ratio, base$likelihood_ratio)
        expect_equal(profile$likelihood_ratio_scaled, base$likelihood_ratio_scaled)
        expect_equal(profile$likelihood_ratio_scaled_vs_metric, base$likelihood_ratio_scaled_vs_metric)
        indices <- profile$fit_indices
        expect_equal(indices$rmsea_robust, base$fit_indices$rmsea_robust)
        expect_identical(indices$swain$status, "ok")
        expect_identical(indices$cfi$status, "unavailable")
        expect_match(indices$cfi$reason, "simulated baseline failure")
        expect_identical(indices$cfi_swain, indices$cfi)
    }
})

test_that("robust CFI clips a weak independence baseline without suppressing the result", {
    s <- list(indicators = c("a", "b"), moments = list(covariance = diag(c(2, 3)), n = 18))
    baseline <- .profile_mlm_independence(list(a = s, b = s), list(diag(3), diag(3)))
    expect_equal(baseline$trace, 2 / 6)
    expect_equal(baseline$chisq, 0)
    expect_equal(baseline$df, 2)
    perfect <- .profile_mlm_cfi(list(chisq = .5, trace = 1, df = 1), baseline)
    poor <- .profile_mlm_cfi(list(chisq = 1.5, trace = 1, df = 1), baseline)
    expect_identical(perfect$status, "ok")
    expect_true(perfect$weak_baseline)
    expect_identical(perfect$denominator, 0)
    expect_identical(perfect$cfi_robust, 1)
    expect_true(poor$weak_baseline)
    expect_identical(poor$cfi_robust, 0)
    # If the target scale is exactly one, still subtract the other
    # endpoint's verified trace rather than falling back to ordinary CFI.
    strong <- modifyList(baseline, list(chisq = 5))
    expect_equal(.profile_mlm_cfi(list(chisq = 2, trace = 1, df = 1), strong)$cfi_robust,
                 1 - 1 / (5 - 2 / 6))
    # A positive baseline excess smaller than the target excess must clip to
    # zero without being reported as a weak baseline.
    near <- modifyList(baseline, list(chisq = 1.1))
    clipped <- .profile_mlm_cfi(list(chisq = 3, trace = 1, df = 1), near)
    expect_identical(clipped$status, "ok")
    expect_false(clipped$weak_baseline)
    expect_gt(clipped$baseline_excess, 0)
    expect_identical(clipped$cfi_robust, 0)
})

test_that("the independence baseline rejects invalid moments", {
    moments <- function(covariance, n = 18) {
        list(indicators = c("a", "b"), moments = list(covariance = covariance, n = n))
    }
    gamma <- diag(3)
    expect_error(.profile_mlm_independence(list(a = moments(diag(c(2, 0)))), list(gamma)),
                 "Invalid Wishart moments for the independence baseline in cluster 'a'")
    singular <- moments(matrix(c(1, 2, 2, 1), 2))
    expect_error(.profile_mlm_independence(list(a = singular), list(gamma)),
                 "Non-positive-definite independence baseline sample correlation in cluster 'a'")
    expect_error(.profile_mlm_independence(list(a = moments(diag(c(2, 3)))), list(diag(4))),
                 "Invalid covariance Gamma dimensions for the independence baseline in cluster 'a'")
    negative <- diag(3)
    negative[2, 2] <- -1
    expect_error(.profile_mlm_independence(list(a = moments(diag(c(2, 3)))), list(negative)),
                 "Invalid independence baseline trace contributions in cluster 'a'")
})

test_that("print methods report requested CFI entries", {
    indices <- list(
        cfi = list(status = "ok", cfi_robust = .91, weak_baseline = TRUE),
        cfi_swain = list(status = "ok", cfi_robust = .95, weak_baseline = FALSE)
    )
    out <- capture.output(.profile_print_cfi(indices))
    expect_true(any(grepl("Robust CFI = 0.91", out)))
    expect_true(any(grepl("Weak baseline", out)))
    expect_true(any(grepl("Swain-adjusted robust CFI = 0.95", out)))
    expect_length(capture.output(.profile_print_cfi(list())), 0)

    unavailable <- list(cfi = list(status = "unavailable", reason = "simulated baseline failure"))
    out <- capture.output(.profile_print_cfi(unavailable))
    expect_true(any(grepl("Robust CFI unavailable: simulated baseline failure", out)))
    expect_false(any(grepl("Swain", out)))
})

test_that("absolute robust indices survive a failed difference scale", {
    cfg <- cluster_invariance(scalar_mlm_data(), "cluster", "f =~ y1 + y2 + y3 + y4",
        estimator = "MLM", likelihood = "wishart")$configural
    base <- list(
        metric = cluster_metric(cfg, "y2", max_steps = 25, cfi_robust_swain = TRUE)$profile,
        scalar = cluster_scalar(cfg, "y2", max_steps = 25, cfi_robust_swain = TRUE)$profile
    )
    sb <- .profile_mlm_sb
    local_mocked_bindings(.profile_mlm_sb = function(...) stop("simulated difference scale failure"))
    for (level in names(base)) {
        fit <- if (level == "metric") cluster_metric else cluster_scalar
        profile <- fit(cfg, "y2", max_steps = 25, cfi_robust_swain = TRUE)$profile
        expect_identical(profile$likelihood_ratio_scaled$status, "unavailable")
        expect_identical(profile$fit_indices$vs_configural$status, "unavailable")
        expect_match(profile$fit_indices$vs_configural$reason, "simulated difference scale failure")
        expect_null(profile$fit_indices$vs_configural$rmsea_diff_robust)
        expect_identical(profile$fit_indices$status, "ok")
        expect_equal(profile$fit_indices$rmsea_robust,
                     base[[level]]$fit_indices$rmsea_robust)
        expect_identical(profile$fit_indices$cfi$status, "ok")
        expect_equal(profile$fit_indices$cfi, base[[level]]$fit_indices$cfi,
                     tolerance = 1e-12)
        expect_equal(profile$fit_indices$cfi_swain, base[[level]]$fit_indices$cfi_swain,
                     tolerance = 1e-12)
        if (level == "scalar") {
            expect_identical(profile$likelihood_ratio_scaled_vs_metric$status, "unavailable")
            expect_identical(profile$fit_indices$vs_metric$status, "unavailable")
            expect_match(profile$fit_indices$vs_metric$reason,
                         "simulated difference scale failure")
        }
    }
    # A failure confined to one reference must leave the other comparison.
    local_mocked_bindings(.profile_mlm_sb = function(reference, target, expected_df, n, level) {
        if (identical(level, "metric")) stop("simulated metric difference scale failure")
        sb(reference, target, expected_df, n, level)
    })
    partial <- cluster_scalar(cfg, "y2", max_steps = 25)$profile
    expect_identical(partial$likelihood_ratio_scaled$status, "ok")
    expect_identical(partial$likelihood_ratio_scaled_vs_metric$status, "unavailable")
    expect_match(partial$likelihood_ratio_scaled_vs_metric$reason,
                 "simulated metric difference scale failure")
    expect_identical(partial$fit_indices$vs_configural$status, "ok")
    expect_identical(partial$fit_indices$vs_metric$status, "unavailable")
    expect_equal(partial$fit_indices$rmsea_robust,
                 base$scalar$fit_indices$rmsea_robust)
    expect_error(cluster_metric(cfg, "y2", method = "md", cfi_robust = TRUE), "Robust CFI requests")
    expect_error(cluster_scalar(cfg, "y2", cfi_robust = NA), "cfi_robust")
    expect_error(cluster_scalar(cfg, "y2", cfi_robust_swain = 1), "cfi_robust_swain")
    expect_error(cluster_scalar(cfg, "y2", cfi_robust_swain = c(TRUE, FALSE)),
                 "cfi_robust_swain")
    expect_error(cluster_invariance(cfg, cluster.equal = c("loadings", "intercepts"),
        marker = "y2", cfi_robust_swain = NA), "cfi_robust_swain")
    expect_error(cluster_invariance(cfg, cfi_robust_swain = TRUE), "Robust CFI requests")
})

test_that("distributed scalar MLM preserves free residual covariance terms", {
    d <- scalar_mlm_data()
    model <- "f =~ y2 + y1 + y3 + y4\ny1 ~~ y4"
    ans <- cluster_invariance(d, "cluster", model, cluster.equal = c("loadings", "intercepts"),
        marker = "y2", estimator = "MLM", likelihood = "wishart", max_steps = 25)
    fit <- function(equal) lavaan::cfa(model, d, group = "cluster", meanstructure = TRUE,
        group.equal = equal, estimator = "MLM", likelihood = "wishart", ceq.simple = FALSE)
    ref <- fit("loadings")
    scalar <- fit(c("loadings", "intercepts"))
    joint <- lavaan::lavTestLRT(ref, scalar, method = "satorra.bentler.2001",
        test = "satorra.bentler", check_nested = FALSE)
    comparison <- ans$result$profile$likelihood_ratio_scaled_vs_metric
    expect_identical(comparison$status, "ok", info = comparison$reason)
    expect_equal(comparison$statistic, joint[2, "Chisq diff"], tolerance = 1e-5)
    expect_equal(absolute <- ans$result$profile$fit_indices$rmsea_robust,
                 unname(lavaan::fitMeasures(scalar, "rmsea.robust")), tolerance = 1e-5)
    expect_gt(absolute, 0)
})

test_that("scalar inference including Swain makes no joint lavaan calls", {
    cfa <- lavaan::cfa
    local_mocked_bindings(cfa = function(..., group = NULL) {
        if (!is.null(group)) stop("Unexpected multigroup fit")
        cfa(...)
    }, lavTestLRT = function(...) stop("Unexpected lavaan LRT call"), .package = "lavaan")
    z <- cluster_invariance(scalar_mlm_data(), "cluster", "f =~ y1 + y2 + y3 + y4",
        cluster.equal = c("loadings", "intercepts"), marker = "y2",
        estimator = "MLM", likelihood = "wishart", scalar_rmsea_swain = TRUE, max_steps = 25)
    p <- z$result$profile
    expect_identical(p$likelihood_ratio_scaled$status, "ok")
    expect_identical(p$likelihood_ratio_scaled_vs_metric$status, "ok")
    expect_identical(p$fit_indices$swain$status, "ok")
})

test_that("scalar distributed trace includes Gamma's cross-block at identical estimates", {
    withr::local_seed(2208)
    vars <- c("y2", "y1", "y3", "y4")
    n <- c(86L, 173L, 490L)
    d <- do.call(rbind, lapply(seq_along(n), function(g) {
        f <- (stats::rchisq(n[g], 5) - 5) / sqrt(10) + g
        e <- matrix((stats::rchisq(n[g] * 4, 4) - 4) / sqrt(8) * .60, n[g])
        a <- c(1, .85 + .025 * g, .73, 1.13)
        y <- sweep(outer(f, a) + e, 2, c(20, 0, .3, .6 + .35 * (g == 2)), "+")
        colnames(y) <- vars
        data.frame(school = as.character(g), y)
    }))
    m <- "f =~ y2 + y1 + y3 + y4"
    cfg <- cluster_invariance(d, "school", m, estimator = "MLM",
        likelihood = "wishart")$configural
    run <- .scalar_run_profile
    polished <- NULL
    local_mocked_bindings(.scalar_run_profile = function(..., n_weighted = FALSE) {
        ans <- run(..., n_weighted = n_weighted)
        if (n_weighted) polished <<- ans
        ans
    })
    z <- cluster_scalar(cfg, "y2", max_steps = 25)
    sb <- z$profile$likelihood_ratio_scaled
    expect_identical(sb$status, "ok", info = sb$reason)
    expect_identical(z$profile$likelihood_ratio_scaled_vs_metric$status, "ok")
    expect_lt(polished$summary$score_decrement, 1e-8)
    expect_gt(polished$summary$accepted_updates, 0L)
    args <- list(model = m, data = d, group = "school", group.label = c("3", "1", "2"),
        estimator = "MLM", likelihood = "wishart", meanstructure = TRUE, ceq.simple = FALSE,
        group.equal = c("loadings", "intercepts"))
    joint <- do.call(lavaan::cfa, args)
    free <- lavaan::parTable(joint)
    for (equal in list(character(), "loadings")) {
        ref_args <- args
        ref_args$group.equal <- equal
        ref <- do.call(lavaan::cfa, ref_args)
        comparison <- lavaan::lavTestLRT(ref, joint, method = "satorra.bentler.2001",
            test = "satorra.bentler", check_nested = FALSE)
        scaled <- if (length(equal)) z$profile$likelihood_ratio_scaled_vs_metric else sb
        expect_equal(scaled$statistic, comparison[2L, "Chisq diff"], tolerance = 2e-5)
        expect_equal(scaled$scaling_factor, attr(comparison, "scale")[2L], tolerance = 2e-5)
    }
    free <- free[free$free > 0L, ]
    locals <- lapply(polished$fits[args$group.label], lavaan::parTable)
    get_par <- function(pt, lhs, op, rhs) pt$est[pt$lhs == lhs & pt$op == op & pt$rhs == rhs]
    alpha0 <- get_par(locals[[1L]], "f", "~1", "")
    start <- vapply(seq_len(nrow(free)), function(i) {
        g <- free$group[i]
        lhs <- free$lhs[i]; op <- free$op[i]; rhs <- free$rhs[i]
        pt <- locals[[g]]
        if (op == "~1" && lhs == "f") return(get_par(pt, lhs, op, rhs) - alpha0)
        if (op == "~1") return(get_par(pt, lhs, op, rhs) + alpha0 * get_par(pt, "f", "=~", lhs))
        get_par(pt, lhs, op, rhs)
    }, numeric(1))
    fixed <- do.call(lavaan::cfa, c(args, list(do.fit = FALSE, optim.force.converged = TRUE,
        start = start, test = c("standard", "satorra.bentler"), se = "none")))
    expect_equal(unname(lavaan::coef(fixed)), start, tolerance = 1e-12)
    tests <- lavaan::lavInspect(fixed, "test")
    expect_equal(sb$joint_scalar_chisq, tests$standard$stat, tolerance = 1e-10)
    expect_equal(sb$scalar_trace, tests$satorra.bentler$trace.UGamma, tolerance = 1e-10)
    summaries <- z$diagnostics$loading_summaries
    gammas <- Map(.profile_mlm_case_gamma, attr(cfg, "lavaan_fits")[names(summaries)],
                  summaries, names(summaries))
    without_cross <- lapply(gammas, function(g) {
        mean <- seq_along(vars)
        g[mean, -mean] <- g[-mean, mean] <- 0
        g
    })
    omit_blocks <- Map(function(fit, s, gamma) {
        .scalar_mlm_trace_block(fit, s, polished$coordinates, gamma)
    }, polished$fits, summaries, without_cross)
    omit <- .profile_mlm_endpoint_stats(omit_blocks, summaries, polished, 2 * (length(vars) - 1))
    expect_gt(abs(omit$trace - sb$scalar_trace), .01)
})

test_that("MLM scalar profiles start from medians without dropping schools or reporting MD", {
    cfg <- cluster_invariance(scalar_mlm_data(), "cluster", "f =~ y1 + y2 + y3 + y4",
        estimator = "MLM", likelihood = "wishart")$configural
    # Remove covariance rank without changing the raw observations, moments,
    # or Gamma used for the robust endpoint.
    fits <- attr(cfg, "lavaan_fits")
    fits[[1L]]@vcov$vcov[,] <- 0
    attr(cfg, "lavaan_fits") <- fits
    expect_error(cluster_scalar(cfg, "y2", method = "md"), "covariance.*positive definite")
    z <- cluster_scalar(cfg, "y2", max_steps = 25)
    expect_equal(z$cluster, cfg$cluster)
    expect_identical(z$md$status, "unavailable")
    expect_match(z$md$note, "covariance.*positive definite")
    expect_null(z$md$Q)
    expect_null(z$common$md)
    expect_match(z$common$source, "median configural")
    expect_identical(z$profile$likelihood_ratio_scaled$status, "ok")
    expect_identical(z$profile$likelihood_ratio_scaled_vs_metric$status, "ok")
    expect_output(print(z), "Scalar MD unavailable")
})

test_that("mixed retained SE settings allow only the scalar MLM profile fallback", {
    d <- scalar_mlm_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(d, "cluster", model, estimator = "MLM",
        likelihood = "wishart")$configural
    no_se <- cluster_fit(d[d$cluster == cfg$cluster[1L], ], "cluster", model,
        constraint = "none", estimator = "MLM", likelihood = "wishart", meanstructure = TRUE,
        se = "none", information = "expected", warn = FALSE, swain_correction = FALSE,
        return_lavaan = TRUE)
    fits <- attr(cfg, "lavaan_fits")
    fits[[1L]] <- attr(no_se, "lavaan_fits")[[1L]]
    attr(cfg, "lavaan_fits") <- fits
    expect_error(cluster_scalar(cfg, "y2", method = "md"), "robust MD requires")
    z <- cluster_scalar(cfg, "y2", max_steps = 25)
    expect_identical(z$cluster, cfg$cluster)
    expect_identical(z$md$status, "unavailable")
    expect_match(z$md$note, "robust MD requires")
    expect_match(z$common$source, "median configural")
    expect_identical(z$profile$likelihood_ratio_scaled$status, "ok")
    expect_identical(z$profile$likelihood_ratio_scaled_vs_metric$status, "ok")
})

test_that("scalar MLM does not substitute empirical Gamma for custom nacov", {
    cfg <- cluster_fit(scalar_mlm_data(), "cluster", "f =~ y1 + y2 + y3 + y4",
        constraint = "none", estimator = "MLM", likelihood = "wishart",
        meanstructure = TRUE, nacov = 8 * diag(14), store.vcov = TRUE,
        se = "robust.sem", information = "expected",
        return_lavaan = TRUE, swain_correction = FALSE, warn = FALSE)
    prof <- cluster_scalar(cfg, "y2", max_steps = 25, scalar_rmsea_swain = TRUE)$profile
    expect_true(is.finite(prof$likelihood_ratio$nominal_p_value))
    expect_identical(prof$likelihood_ratio_scaled$status, "unavailable")
    expect_identical(prof$likelihood_ratio_scaled_vs_metric$status, "unavailable")
    expect_match(prof$fit_indices$reason, "retained Gamma.*nacov")
    expect_identical(prof$fit_indices$swain$status, "unavailable")
    expect_match(prof$fit_indices$swain$reason, "retained Gamma.*nacov")
    expect_null(prof$fit_indices$swain$rmsea_robust)
})

test_that("scalar Swain rejects wrong requests and isolates invalid factors", {
    d <- scalar_mlm_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(d, "cluster", model, estimator = "MLM", likelihood = "wishart")$configural
    expect_error(cluster_scalar(cfg, "y2", method = "md", scalar_rmsea_swain = TRUE),
                 "scalar_rmsea_swain.*profile")
    expect_error(cluster_invariance(cfg, cluster.equal = "loadings", marker = "y2",
        scalar_rmsea_swain = TRUE), "scalar_rmsea_swain.*scalar model")
    expect_error(cluster_invariance(cfg, cluster.equal = c("loadings", "intercepts"),
        marker = "y2", method = "md", scalar_rmsea_swain = TRUE), "scalar_rmsea_swain.*profile")
    ordinary <- cluster_invariance(d, "cluster", model, cluster.equal = c("loadings", "intercepts"),
        marker = "y2", swain_correction = FALSE, scalar_rmsea_swain = TRUE,
        cfi_robust_swain = TRUE)$result$profile
    expect_true(is.finite(ordinary$likelihood_ratio$p_value))
    expect_identical(ordinary$fit_indices$swain$status, "unavailable")
    expect_match(ordinary$fit_indices$swain$reason, "MLM Wishart")
    expect_identical(ordinary$fit_indices$cfi$status, "unavailable")
    expect_match(ordinary$fit_indices$cfi$reason, "MLM Wishart")
    expect_identical(ordinary$fit_indices$cfi_swain$status, "unavailable")

    base <- cluster_scalar(cfg, "y2", max_steps = 25)$profile
    base_cfi <- cluster_scalar(cfg, "y2", max_steps = 25, cfi_robust = TRUE)$profile
    local_mocked_bindings(.swain_correction_factor = function(...) NA_real_,
                          .package = "clustinvar")
    bad <- cluster_scalar(cfg, "y2", max_steps = 25, scalar_rmsea_swain = TRUE,
                          cfi_robust_swain = TRUE)$profile
    expect_identical(bad$fit_indices$swain$status, "unavailable")
    expect_match(bad$fit_indices$swain$reason, "Invalid experimental Swain factor")
    expect_identical(bad$fit_indices$cfi$status, "ok")
    expect_equal(bad$fit_indices$cfi$cfi_robust,
                 base_cfi$fit_indices$cfi$cfi_robust, tolerance = 1e-12)
    expect_identical(bad$fit_indices$cfi_swain$status, "unavailable")
    expect_match(bad$fit_indices$cfi_swain$reason, "Invalid experimental Swain factor")
    expect_equal(bad$fit_indices[names(base$fit_indices)], base$fit_indices)
    expect_equal(bad$likelihood_ratio_scaled, base$likelihood_ratio_scaled)
    expect_equal(bad$likelihood_ratio_scaled_vs_metric, base$likelihood_ratio_scaled_vs_metric)
})
