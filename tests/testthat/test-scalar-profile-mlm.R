scalar_mlm_data <- function() {
    set.seed(20261116)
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
}

test_that("scalar MLM profiles reproduce independent joint fits and both nested comparisons", {
    d <- scalar_mlm_data()
    # Shuffled cluster blocks and a fourth unselected cluster must not
    # participate in the inference or the Wishart normalization.
    d <- rbind(d[d$cluster == "3", ], d[d$cluster != "3", ],
               transform(d[1:30, ], cluster = "unused"))
    model <- "f =~ y1 + y2 + y3 + y4"
    ans <- cluster_invariance(d, "cluster", model, cluster.equal = c("loadings", "intercepts"),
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

    d <- d[d$cluster != "unused" & stats::complete.cases(d), ]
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
    expect_equal(idx$rmsea_robust, unname(lavaan::fitMeasures(js, "rmsea.robust")), tolerance = 3e-6)
    expect_equal(idx$rmsea_robust,
        sqrt(j * max(excess(abs_s), 0) / ((n - j) * unname(abs_s["df"]))), tolerance = 3e-6)
    expect_null(idx[["swain"]])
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
        expect_equal(scaled$statistic, expected[2, "Chisq diff"], tolerance = 3e-6)
        expect_equal(scaled$p_value, expected[2, "Pr(>Chisq)"], tolerance = 3e-6)
        expect_equal(scaled$scaling_factor, attr(expected, "scale")[2], tolerance = 3e-6)
        expected_rmsea <- sqrt(j * max(excess(abs_s) - excess(sta(ref)), 0) / ((n - j) * scaled$df))
        expect_equal(idx[[paste0("vs_", level)]]$rmsea_diff_robust, expected_rmsea, tolerance = 3e-6)
        expect_equal(expected_rmsea, expected[2, "RMSEA"] * sqrt(n / (n - j)), tolerance = 1e-7)
    }
    expect_equal(lr$statistic, unname(abs_s["chisq"] - sta(jc)["chisq"]), tolerance = 1e-5)
    adjusted <- cluster_invariance(d, "cluster", model, cluster.equal = c("loadings", "intercepts"),
        marker = "y2", estimator = "MLM", likelihood = "wishart",
        swain_correction = FALSE, scalar_rmsea_swain = TRUE, max_steps = 25)
    expect_false("chisq.scaled.swain" %in% names(adjusted$configural))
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
    expect_equal(swain$rmsea_robust, expected_swain, tolerance = 3e-6)
    expect_gt(swain$rmsea_robust, 0)
    expect_lt(swain$rmsea_robust, idx$rmsea_robust)
    direct_swain <- cluster_scalar(ans$configural, "y2", scalar_rmsea_swain = TRUE, max_steps = 25)
    expect_equal(direct_swain$profile$fit_indices$swain, swain, tolerance = 3e-6)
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
    expect_equal(alt$profile$fit_indices, idx, tolerance = 3e-6)
    expect_equal(alt$profile$likelihood_ratio_scaled$statistic,
                 prof$profile$likelihood_ratio_scaled$statistic, tolerance = 3e-6)
    expect_equal(alt$profile$likelihood_ratio_scaled_vs_metric$statistic,
                 prof$profile$likelihood_ratio_scaled_vs_metric$statistic, tolerance = 3e-6)
})

test_that("scalar MLM joint failures stay local to the affected comparison", {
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

    verify <- .profile_mlm_verify_joint
    local({
        local_mocked_bindings(.profile_mlm_verify_joint = function(..., level = NULL) {
            if (identical(level, "metric")) stop("simulated metric endpoint failure")
            verify(..., level = level)
        }, .package = "clustinvar")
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
        local_mocked_bindings(.profile_mlm_verify_joint = function(..., level = NULL) {
            result <- verify(..., level = level)
            if (identical(level, "metric")) result$chisq <- 1e4
            result
        }, .package = "clustinvar")
        partial <- cluster_scalar(cfg, "y2", max_steps = 25)$profile
        expect_equal(partial$likelihood_ratio_scaled, base$likelihood_ratio_scaled)
        expect_match(partial$likelihood_ratio_scaled_vs_metric$reason, "invalid discrepancy difference")
    })
    lrt <- lavaan::lavTestLRT
    local({
        local_mocked_bindings(lavTestLRT = function(...) {
            ans <- lrt(...)
            if (ans[2, "Df diff"] == 6) attr(ans, "scaled") <- FALSE
            ans
        }, .package = "lavaan")
        partial <- cluster_scalar(cfg, "y2", max_steps = 25)$profile
        expect_equal(partial$likelihood_ratio_scaled, base$likelihood_ratio_scaled)
        expect_equal(partial$fit_indices$rmsea_robust, base$fit_indices$rmsea_robust)
        expect_identical(partial$likelihood_ratio_scaled_vs_metric$status, "unavailable")
        expect_match(partial$fit_indices$vs_metric$reason, "Invalid joint Satorra-Bentler")
    })
    fits <- attr(cfg, "lavaan_fits")
    fits[[1]]@Data@X[[1]][, ] <- NA_real_
    attr(cfg, "lavaan_fits") <- fits
    no_raw <- cluster_scalar(cfg, "y2", max_steps = 25)$profile
    expect_equal(no_raw$likelihood_ratio, base$likelihood_ratio)
    expect_identical(no_raw$fit_indices$status, "unavailable")
    expect_match(no_raw$fit_indices$reason, "complete-case observations unavailable")
})

test_that("scalar MLM joint refits preserve free residual covariance terms", {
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
    expect_equal(comparison$statistic, joint[2, "Chisq diff"], tolerance = 3e-6)
    expect_equal(absolute <- ans$result$profile$fit_indices$rmsea_robust,
                 unname(lavaan::fitMeasures(scalar, "rmsea.robust")), tolerance = 3e-6)
    expect_gt(absolute, 0)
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
        marker = "y2", swain_correction = FALSE, scalar_rmsea_swain = TRUE)$result$profile
    expect_true(is.finite(ordinary$likelihood_ratio$p_value))
    expect_identical(ordinary$fit_indices$swain$status, "unavailable")
    expect_match(ordinary$fit_indices$swain$reason, "MLM Wishart")

    base <- cluster_scalar(cfg, "y2", max_steps = 25)$profile
    local_mocked_bindings(.swain_correction_factor = function(...) NA_real_,
                          .package = "clustinvar")
    bad <- cluster_scalar(cfg, "y2", max_steps = 25, scalar_rmsea_swain = TRUE)$profile
    expect_identical(bad$fit_indices$swain$status, "unavailable")
    expect_match(bad$fit_indices$swain$reason, "Invalid experimental Swain factor")
    expect_equal(bad$fit_indices[names(base$fit_indices)], base$fit_indices)
    expect_equal(bad$likelihood_ratio_scaled, base$likelihood_ratio_scaled)
    expect_equal(bad$likelihood_ratio_scaled_vs_metric, base$likelihood_ratio_scaled_vs_metric)
})
