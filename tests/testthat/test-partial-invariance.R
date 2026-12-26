partial_data <- function() {
    withr::with_seed(44, {
        n <- c(400, 450, 370)
        do.call(rbind, lapply(seq_along(n), function(g) {
            a <- c(1, .91, .66, .55 + (g - 1) * .19, .85)
            y <- outer(rnorm(n[g]), a) +
                matrix(rnorm(n[g] * 5, sd = .7), n[g])
            setNames(data.frame(site = g, y), c("site", paste0("y", 1:5)))
        }))
    })
}

partial_model <- "f =~ y1 + y2 + y3 + y4 + y5"

partial_configural <- function() {
    test_fixture("partial-configural", list(), function() {
        cluster_invariance(partial_data(), "site", partial_model, swain_correction = FALSE)
    })
}

fixed_factor_data <- function(n = c(360, 460, 530)) {
    withr::with_seed(158, {
        do.call(rbind, lapply(seq_along(n), function(g) {
            a <- c(c(.65, 1.05, 1.38)[g], 1.2, .82, .68, .92)
            eta <- (rchisq(n[g], df = 5) - 5) / sqrt(10) * c(.70, 1.05, 1.50)[g]
            y <- outer(eta, a) + matrix(rnorm(n[g] * 5, sd = .56), n[g])
            setNames(data.frame(site = g, y), c("site", paste0("y", 1:5)))
        }))
    })
}

test_that("automatic metric ML profiles match full and partial fixed-factor lavaan", {
    # Use equal group sizes for parameter comparisons so that the distributed
    # ordinary n-1 objective and lavaan's n weighting are proportional.
    dat <- fixed_factor_data(rep(460, 3))
    cfg <- cluster_invariance(dat, "site", partial_model, std.lv = TRUE,
        swain_correction = FALSE)
    cfg_fits <- cluster_lavaan_fits(cfg$configural)
    expect_true(all(vapply(cfg_fits, function(fit) {
        pt <- lavaan::parTable(fit)
        psi <- pt$lhs == "f" & pt$op == "~~" & pt$rhs == "f"
        all(pt$free[pt$op == "=~"] > 0) && pt$free[psi] == 0 && pt$est[psi] == 1
    }, logical(1))))
    for (exceptions in list(character(), "f =~ y1")) {
        control <- list(score_tolerance = 1e-8, objective_tolerance = 1e-9)
        out <- cluster_invariance(cfg$configural, cluster_equal = "loadings",
            cluster_partial = exceptions, control = control)
        result <- out$result
        ref <- lavaan::cfa(partial_model, dat, group = "site", std.lv = TRUE,
            meanstructure = TRUE, likelihood = "wishart", group.equal = "loadings",
            group.partial = exceptions)
        estimates <- lavaan::lavInspect(ref, "est")
        marker <- result$marker
        expect_identical(result$identification, "automatic_marker")
        expect_true(marker %in% paste0("y", 1:5))
        if (length(exceptions)) expect_false(identical(marker, "y1"))
        expect_output(print(result), "automatic internal marker")
        expect_identical(result$md$status, "unavailable")
        expect_null(result$common$md)
        expect_identical(result$profile$status, "score_converged")
        expect_equal(result$profile$final_chisq, unname(lavaan::fitMeasures(ref, "chisq")),
            tolerance = 1e-6)
        expect_equal(result$profile$likelihood_ratio$df, (4 - length(exceptions)) * 2)
        expect_equal(stats::anova(cfg, out)$Df[2L], unname(lavaan::fitMeasures(ref, "df")))
        for (g in seq_along(estimates)) {
            mg <- estimates[[g]]
            cond <- lavaan::lavInspect(result$lavaan_fits[[g]], "est")
            expect_equal(cond$psi["f", "f"],
                mg$psi["f", "f"] * mg$lambda[marker, "f"]^2, tolerance = 1e-5)
            expect_equal(cond$lambda[, "f"][rownames(mg$lambda)],
                mg$lambda[, "f"] / mg$lambda[marker, "f"], tolerance = 1e-5)
        }
        expect_gt(estimates[[3]]$psi["f", "f"], 2 * estimates[[1]]$psi["f", "f"])
        explicit <- cluster_metric(cfg$configural, marker, cluster_partial = exceptions,
            control = control)
        expect_true(is.finite(explicit$md$Q))
        expect_equal(result$profile$likelihood_ratio, explicit$profile$likelihood_ratio)
    }
})

test_that("automatic metric MLM profiles match full and partial fixed-factor SB2001", {
    dat <- fixed_factor_data()
    dat$y4[c(2, 405, 900)] <- NA_real_
    joint <- list(model = partial_model, data = dat, group = "site", std.lv = TRUE,
        meanstructure = TRUE, estimator = "MLM", likelihood = "wishart", missing = "listwise")
    configural <- do.call(lavaan::cfa, joint)
    sb_trace <- function(fit) lavaan::lavInspect(fit, "test")$satorra.bentler$trace.UGamma
    for (exceptions in list(character(), "f =~ y1")) {
        out <- cluster_invariance(dat, "site", partial_model, std.lv = TRUE,
            cluster_equal = "loadings", cluster_partial = exceptions,
            estimator = "MLM", likelihood = "wishart", swain_correction = FALSE)
        ref <- do.call(lavaan::cfa, c(joint, list(group.equal = "loadings",
            group.partial = exceptions)))
        comparison <- lavaan::lavTestLRT(configural, ref, method = "satorra.bentler.2001")
        scaled <- out$result$profile$likelihood_ratio_scaled
        expect_identical(out$result$identification, "automatic_marker")
        expect_identical(scaled$status, "ok")
        expect_equal(scaled$df, (4 - length(exceptions)) * 2)
        expect_equal(scaled$statistic, comparison$`Chisq diff`[2L], tolerance = 3e-6)
        expect_equal(scaled$configural_trace, sb_trace(configural), tolerance = 1e-6)
        expect_equal(scaled$metric_trace, sb_trace(ref), tolerance = 1e-6)
        expect_equal(scaled$joint_metric_chisq, unname(lavaan::fitMeasures(ref, "chisq")),
            tolerance = 1e-6)
    }
})

test_that("automatic identification preserves input and explicit-marker contracts", {
    dat <- fixed_factor_data()
    dat_by_site <- split(dat[-1], dat$site)
    args <- list(model = partial_model, cluster_equal = "loadings",
        cluster_partial = "f =~ y1", swain_correction = FALSE)
    raw <- do.call(cluster_invariance, c(args, list(data = dat, cluster = "site", std.lv = TRUE)))
    moments <- do.call(cluster_invariance, c(args, list(std.lv = TRUE,
        sample.cov = lapply(dat_by_site, stats::cov), sample.mean = lapply(dat_by_site, colMeans),
        sample.nobs = vapply(dat_by_site, nrow, integer(1)))))
    stored <- cluster_fit(dat, "site", partial_model, constraint = "none", std.lv = TRUE,
        swain_correction = FALSE, return_lavaan = TRUE)
    reused <- cluster_invariance(stored, cluster_equal = "loadings", cluster_partial = "f =~ y1")
    for (out in list(moments, reused)) {
        expect_identical(out$result$marker, raw$result$marker)
        expect_equal(out$result$profile$likelihood_ratio, raw$result$profile$likelihood_ratio,
            tolerance = 1e-6)
    }
    expect_error(cluster_invariance(stored, std.lv = FALSE), "Omit `std.lv`")
    expect_error(cluster_invariance(dat, "site", partial_model, std.lv = 1), "`std.lv`")
    expect_error(cluster_invariance(stored, cluster_equal = "loadings", method = "md"),
        "marker")
    expect_error(cluster_metric(stored, method = "md"), "required for metric MD")
    expect_error(cluster_invariance(stored, cluster_equal = c("loadings", "intercepts")),
        "marker")
    expect_error(cluster_metric(stored, cluster_partial = paste("f =~", paste0("y", 1:4))),
        "at least two shared")
    expect_error(cluster_metric(stored, marker = "y1", cluster_partial = "f =~ y1"),
        "fixed or marker")
    expect_error(cluster_metric(partial_configural()$configural, cluster_partial = "f =~ y1"),
        "fixed or marker")
    expect_identical(cluster_metric(partial_configural()$configural)$identification,
        "automatic_marker")
})

test_that("ordinary partial metric profiles match joint lavaan ML", {
    dat <- partial_data()
    cfg <- partial_configural()
    run <- function(partial = NULL, marker = "y1") {
        cluster_invariance(cfg$configural, cluster_equal = "loadings", marker = marker,
            cluster_partial = partial)
    }
    partial <- run("  f=~y4  ")
    full <- run()
    more_local <- run(c("f =~ y4", "f =~ y5"))
    fit <- partial$result
    mg <- function(partial = character()) {
        lavaan::cfa(partial_model, dat, group = "site", meanstructure = TRUE,
            likelihood = "wishart", group.equal = "loadings", group.partial = partial)
    }
    ref <- mg("f =~ y4")
    expect_identical(fit$cluster_partial, "f =~ y4")
    expect_identical(names(fit$common$final), c("y2", "y3", "y5"))
    expect_identical(fit$profile$status, "score_converged")
    expect_equal(fit$profile$likelihood_ratio$df, 3 * (3 - 1))
    expect_equal(fit$profile$final_chisq, unname(lavaan::fitMeasures(ref, "chisq")),
        tolerance = 1e-6)
    extract_loading <- function(fit) {
        lavaan::lavInspect(fit, "est")$lambda["y4", "f"]
    }
    expect_equal(unname(vapply(fit$lavaan_fits, extract_loading, numeric(1))),
        unname(vapply(lavaan::lavInspect(ref, "est"), function(z) z$lambda["y4", "f"],
            numeric(1))), tolerance = 5e-6)
    expect_true(all(vapply(fit$lavaan_fits, function(f) {
        pt <- lavaan::parTable(f)
        pt$free[pt$op == "=~" & pt$rhs == "y4"] > 0
    }, logical(1))))
    tab <- stats::anova(cfg, partial, full)
    expect_equal(tab$Df[[2L]], unname(lavaan::fitMeasures(ref, "df")))
    expect_equal(tab$`Df diff`, c(NA, 6, 2))
    expect_equal(tab$`Chisq diff`[[3L]], unname(lavaan::fitMeasures(mg(), "chisq") -
        lavaan::fitMeasures(ref, "chisq")), tolerance = 1e-6)
    expect_equal(stats::anova(more_local, partial, full)$`Df diff`, c(NA, 2, 2))
    expect_error(stats::anova(full, partial), "strictly nested sets")
    expect_error(stats::anova(partial, run("f =~ y5")), "strictly nested sets")
    expect_error(stats::anova(partial, run(marker = "y2")), "same normalization marker")

    split_dat <- split(dat[paste0("y", 1:5)], dat$site)
    from_moments <- cluster_invariance(model = partial_model,
        sample.cov = lapply(split_dat, stats::cov), sample.mean = lapply(split_dat, colMeans),
        sample.nobs = vapply(split_dat, nrow, integer(1)),
        cluster_equal = "loadings", cluster_partial = "f =~ y4", marker = "y1")
    expect_equal(from_moments$result$profile$final_chisq, fit$profile$final_chisq, tolerance = 1e-7)

    from_raw <- cluster_invariance(dat, "site", partial_model, cluster_equal = "loadings",
        cluster_partial = "f =~ y4", marker = "y1", clusters = c(1, 3))
    selected <- cluster_invariance(cfg$configural, cluster_equal = "loadings",
        cluster_partial = "f =~ y4", marker = "y1", clusters = c(1, 3))
    expect_equal(from_raw$result$profile$final_chisq, selected$result$profile$final_chisq)
    expect_identical(selected$result$cluster, c("1", "3"))
})

test_that("partial metric MD uses the marginal shared-ratio covariance", {
    shared <- c("y2", "y3", "y5")
    dat <- partial_data()
    robust <- cluster_invariance(dat, "site", partial_model,
        estimator = "MLM", likelihood = "wishart", swain_correction = FALSE)$configural
    for (cfg in list(partial_configural()$configural, robust)) {
        # Independent GLS on the shared coordinates of each unpooled block.
        complete <- cluster_metric(cfg, "y1", method = "md")$diagnostics$loading_summaries
        blocks <- lapply(complete, function(z) solve(z$covariance[shared, shared]))
        cov <- solve(Reduce(`+`, blocks))
        avg <- drop(cov %*% Reduce(`+`, Map(function(w, z) w %*% z$ratios[shared],
            blocks, complete)))
        q <- sum(unlist(Map(function(w, z) {
            delta <- z$ratios[shared] - avg
            drop(crossprod(delta, w %*% delta))
        }, blocks, complete)))
        fit <- cluster_metric(cfg, "y1", method = "md", cluster_partial = "f =~ y4")
        expect_equal(fit$common$md, avg)
        expect_equal(fit$md$covariance, cov)
        expect_equal(fit$md$Q, q)
        expect_equal(fit$md$df, 6)
    }
    # A one-coordinate information matrix must stay a matrix throughout.
    one <- cluster_metric(partial_configural()$configural, "y1",
        cluster_partial = c("f =~ y2", "f =~ y3", "f =~ y4"))
    expect_equal(one$profile$likelihood_ratio$df, 2)
    expect_identical(names(one$common$final), "y5")
})

test_that("partial metric MLM profiles match joint lavaan SB2001", {
    dat <- partial_data()
    # Increase heterogeneity in a shared loading so the absolute index is
    # positive rather than merely agreeing with lavaan after truncation.
    dat$y2 <- dat$y2 + 0.14 * dat$site * dat$y1
    dat$y2[c(2, 405, 900)] <- NA_real_
    distributed <- cluster_invariance(dat, "site", partial_model,
        cluster_equal = "loadings", marker = "y1", cluster_partial = "f =~ y4",
        estimator = "MLM", likelihood = "wishart", swain_correction = FALSE, max_steps = 0)
    joint <- list(model = partial_model, data = dat, group = "site",
        meanstructure = TRUE, estimator = "MLM", likelihood = "wishart", missing = "listwise")
    configural <- do.call(lavaan::cfa, joint)
    target <- do.call(lavaan::cfa, c(joint, list(group.equal = "loadings",
        group.partial = "f =~ y4")))
    comparison <- lavaan::lavTestLRT(configural, target, method = "satorra.bentler.2001")
    sb_trace <- function(fit) lavaan::lavInspect(fit, "test")$satorra.bentler$trace.UGamma

    p <- distributed$result$profile
    expect_null(p[["likelihood_ratio"]])
    scaled <- p$likelihood_ratio_scaled
    expect_identical(scaled$status, "ok")
    expect_equal(scaled$df, 6)
    expect_equal(scaled$statistic, comparison$`Chisq diff`[2], tolerance = 1e-6)
    expect_equal(scaled$p_value, comparison$`Pr(>Chisq)`[2], tolerance = 1e-5)
    expect_equal(scaled$configural_trace, sb_trace(configural), tolerance = 1e-6)
    expect_equal(scaled$metric_trace, sb_trace(target), tolerance = 1e-6)
    expect_equal(scaled$joint_metric_chisq, unname(lavaan::fitMeasures(target, "chisq")),
        tolerance = 1e-6)
    expect_identical(distributed$result$cluster, c("1", "2", "3"))
    expect_gt(p$fit_indices$rmsea_robust, 0)
    expect_equal(p$fit_indices$rmsea_robust, unname(lavaan::fitMeasures(target, "rmsea.robust")),
        tolerance = 1e-6)
})

test_that("partial scope and cluster_equal compatibility are explicit", {
    cfg <- partial_configural()$configural
    get_md <- function(x) x$result$common$md
    canonical <- get_md(cluster_invariance(cfg, cluster_equal = "loadings",
        marker = "y1", method = "md"))
    expect_equal(get_md(cluster_invariance(cfg, NULL, NULL, "loadings", "y1", "md")), canonical)
    expect_equal(get_md(cluster_invariance(cfg, NULL, NULL, "y1", "md",
        cluster.equal = "loadings")), canonical)
    expect_equal(get_md(cluster_invariance(cfg, cluster.equal = "loadings",
        marker = "y1", method = "md", cluster_partial = character())), canonical)
    expect_error(cluster_invariance(cfg, cluster.equal = "loadings", cluster_equal = "loadings"),
        "not both")
    expect_error(cluster_invariance(cfg, NULL, NULL, "loadings", cluster_equal = "loadings"),
        "not both")
    expect_error(cluster_invariance(cfg, cluster_equal = c("loadings", "intercepts"),
        cluster_partial = "f =~ y4"), "partial scalar")
    expect_error(cluster_invariance(cfg, cluster_partial = "f =~ y4"), "requires.*loadings")
    partial <- function(x, ...) cluster_metric(cfg, "y1", cluster_partial = x, ...)
    expect_error(partial("f =~ unknown"), "Unknown")
    expect_error(partial("f =~ y2 + y3"), "individual loading")
    expect_error(partial(c("f =~ y2", "f=~y2")), "duplicate")
    expect_error(partial("f =~ y1"), "fixed or marker")
    expect_error(cluster_metric(cfg, "y2", method = "md", cluster_partial = "f =~ y1"),
        "fixed or marker")
    expect_error(partial(paste("f =~", paste0("y", 2:5))), "at least one shared")
    expect_error(partial("f =~ y4", control = list(retry_markers = "y2")), "retry_markers")
})

test_that("reference partial metric frees only exceptions and gates pooled inference", {
    dat <- partial_data()
    ref <- lavaan::cfa(partial_model, dat)
    fit <- function(model, partial = NULL, ...) {
        cluster_fit(dat, "site", model, constraint = "loadings", cluster_partial = partial,
            swain_correction = FALSE, return_lavaan = TRUE, ...)
    }
    full <- fit(partial_model)
    partial <- fit(partial_model, "f =~ y4")
    supplied <- fit(ref, "f =~ y4")
    expect_equal(supplied$chisq, partial$chisq)
    expect_equal(partial$df, full$df - 1)
    expect_equal(attr(partial, "n_constrained"), 3)
    expect_equal(attr(partial[1, -1], "cluster_partial"), "f =~ y4")
    ref_values <- lavaan::lavInspect(ref, "est")$lambda[, "f"]
    for (local in cluster_lavaan_fits(partial)) {
        pt <- lavaan::parTable(local)
        rows <- which(pt$op == "=~")
        free <- pt$free[rows] > 0
        expect_equal(pt$rhs[rows][free], "y4")
        expect_equal(pt$est[rows][!free], unname(ref_values[pt$rhs[rows][!free]]))
    }
    expect_error(pool_cluster_chisq(partial, use_swain = FALSE), "Pooled inference for partial")
    expect_error(cluster_lrt(partial, full), "does not support partial metric reference")
    expect_error(fit(partial_model, "f =~ y1"), "fixed or marker")
    expect_error(fit(partial_model, paste("f =~", paste0("y", 2:5))), "at least one shared")
    expect_error(fit(partial_model, "f =~ y4", std.lv = TRUE), "fixed nonzero marker")
    expect_error(fit(partial_model, "f =~ y4", estimator = "MLM"), "ordinary listwise ML")
    expect_error(fit("f =~ y1 + a*y2 + y3 + a*y4 + y5", "f =~ y4"), "ties/constraints")
    expect_error(cluster_fit(dat, "site", partial_model, constraint = "intercepts",
        cluster_partial = "f =~ y4"), "requires.*loadings")
    expect_error(cluster_fit(model = partial_model, sample.cov = cov(dat[-1]),
        sample.nobs = nrow(dat), cluster_partial = "f =~ y4"), "Covariance-moment")
})

test_that("partial loading exceptions work on a fitted multilevel reference", {
    dat <- partial_data()
    # The reference needs enough groups for stable estimation of the between
    # covariance, and an intentionally simple between model.
    dat$site <- rep(1:20, length.out = nrow(dat))
    dat[-1] <- dat[-1] + dat$site / 8
    model <- paste("level: 1", partial_model, "level: 2",
        "b =~ y1 + y2 + y3 + y4 + y5", sep = "\n")
    ref <- lavaan::cfa(model, dat, cluster = "site", warn = FALSE)
    expect_true(lavaan::lavInspect(ref, "converged"))
    args <- list(constraint = "loadings", cluster_partial = "f =~ y4",
        return_lavaan = TRUE, swain_correction = FALSE, warn = FALSE)
    a <- do.call(cluster_fit, c(list(x = ref), args))
    b <- do.call(cluster_fit, c(list(x = dat, cluster = "site", model = ref), args))
    expect_equal(a$chisq[order(a$cluster)], b$chisq)
    expect_identical(attr(a, "cluster_partial"), "f =~ y4")
    expect_equal(attr(a, "n_constrained"), 3)
    expect_true(any(a$admissible))
    defaults <- list(estimator = "default", test = "default", missing = "default")
    default_fit <- do.call(cluster_fit, c(list(x = ref), args, defaults))
    expect_equal(a$chisq, default_fit$chisq)
    expect_error(do.call(cluster_fit, c(list(x = ref), args,
        list(test = c("standard", "SATORRA.BENTLER"), fit_measures = "chisq.scaled"))),
        "ordinary listwise ML")
    expect_error(do.call(cluster_fit, c(list(x = ref), args, list(bounds = "pos.var"))),
        "does not support parameter bounds")
    expect_error(do.call(cluster_fit, c(list(x = ref), args,
        list(optim.bounds = list(lower = "ov.var")))), "does not support parameter bounds")
})

test_that("reference partial checks use effective ordinary ML options", {
    dat <- partial_data()
    dat$y4[1] <- NA_real_
    run <- function(model = partial_model, ...) {
        cluster_fit(dat, "site", model, constraint = "loadings", cluster_partial = "f =~ y4",
            swain_correction = FALSE, return_lavaan = TRUE, ...)
    }
    reference <- lavaan::cfa(partial_model, dat)
    wishart <- run()
    normal <- run(likelihood = "NORMAL")
    defaults <- list(estimator = "default", test = "DEFAULT", missing = "default")
    for (args in c(lapply(names(defaults), function(nm) defaults[nm]), list(defaults))) {
        fit <- do.call(run, args)
        expect_equal(fit$chisq, wishart$chisq)
        expect_equal(fit$n_j, wishart$n_j)
        expect_identical(attr(fit, "likelihood"), "wishart")
        expect_false(attr(fit, "is_scaled"))
        expect_true(all(vapply(cluster_lavaan_fits(fit), function(local) {
            options <- lavaan::lavInspect(local, "options")
            identical(options$estimator, "ML") && identical(options$missing, "listwise") &&
                "standard" %in% options$test && identical(options$likelihood, "wishart")
        }, logical(1))))
    }
    fit <- do.call(run, c(defaults, list(likelihood = "DEFAULT")))
    expect_identical(attr(fit, "likelihood"), "normal")
    expect_equal(fit$chisq, normal$chisq)
    expect_equal(fit$chisq, do.call(run, c(defaults,
        list(model = reference, likelihood = "default")))$chisq)
    eqs <- run(mimic = "EQS", likelihood = "default")
    expect_identical(attr(eqs, "likelihood"), "wishart")
    expect_equal(eqs$chisq, run(mimic = "EQS", likelihood = "wishart")$chisq)

    for (spelling in c("satorra.bentler", "SATORRA.BENTLER")) {
        expect_error(run(reference, test = c("standard", spelling), fit_measures = "chisq.scaled"),
            "ordinary listwise ML")
        expect_error(run(test = c("standard", spelling), fit_measures = "chisq.scaled"),
            "ordinary listwise ML")
    }
    expect_error(run(reference, test = c("default", "SATORRA.BENTLER")), "ordinary listwise ML")
    expect_error(run(reference, scaled.test = "SATORRA.BENTLER"), "ordinary listwise ML")
    expect_error(run(reference, test = "standard, BROWNE.RESIDUAL.NT.MODEL"), "ordinary listwise ML")
    expect_error(run(reference, missing = "fiml", likelihood = "default"), "ordinary listwise ML")
    expect_error(run(mimic = "Mplus", missing = "default", likelihood = "default"),
        "ordinary listwise ML")
    expect_error(run(reference, mimic = "Mplus", missing = "default", likelihood = "default"),
        "ordinary listwise ML")
    expect_error(run(reference, estimator = "def"), "ordinary listwise ML")
    expect_error(run(reference, test = "def"), "ordinary listwise ML")
    expect_error(run(reference, missing = "def"), "ordinary listwise ML")
    expect_error(run(reference, likelihood = "def"), "verified normal or Wishart")
})

test_that("partial reference fits reject requested and effective local bounds", {
    dat <- partial_data()
    args <- list(x = dat, cluster = "site", model = lavaan::cfa(partial_model, dat),
        constraint = "loadings", cluster_partial = "f =~ y4", swain_correction = FALSE)
    expect_error(do.call(cluster_fit, c(args, list(bounds = "pos.var"))),
        "does not support parameter bounds")
    expect_error(do.call(cluster_fit, c(args, list(optim.bounds = list(lower = "ov.var")))),
        "does not support parameter bounds")
    expect_error(do.call(cluster_fit, c(args,
        list(fit_function_args = list(optim_bounds = list(lower = "ov.var"))))),
        "does not support parameter bounds")
    expect_equal(do.call(cluster_fit, c(args, list(bounds = "none", optim.bounds = list())))$chisq,
        do.call(cluster_fit, args)$chisq)

    # Bounds can also be present on the effective parameter table without a
    # non-default lavaan option. Finite values on fixed rows are not bounds on
    # the nuisance optimizer; a finite bound on a free row is.
    vars <- paste0("y", 1:5)
    prep <- .prepare_cluster_partable(args$model, "loadings", vars, "f",
        cluster_partial = "f =~ y4")
    pt <- prep$pta
    pt$lower <- ifelse(pt$free > 0L, -Inf, pt$ustart)
    pt$upper <- ifelse(pt$free > 0L, Inf, pt$ustart)
    opts <- .clean_lavaan_options(args$model)
    opts$warn <- FALSE
    fit_local <- function(model) {
        .fit_one_cluster(dat[dat$site == 1L, vars], model, opts, prep$run_do_fit,
            prep$int_idx, is_scaled = FALSE, fit_measures = "chisq", P = length(vars),
            fit_function = lavaan::cfa, check_reference_partial = TRUE)
    }
    expect_true(is.finite(fit_local(pt)$fm[["chisq"]]))
    pt$lower[pt$op == "~~" & pt$lhs == "y1" & pt$rhs == "y1"] <- 0
    expect_error(fit_local(pt), "does not support parameter bounds")
})
