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
    expect_error(cluster_metric(robust, "y1", cluster_partial = "f =~ y4"),
        "Partial metric profiles require ordinary ML Wishart")

    # A one-coordinate information matrix must stay a matrix throughout.
    one <- cluster_metric(partial_configural()$configural, "y1",
        cluster_partial = c("f =~ y2", "f =~ y3", "f =~ y4"))
    expect_equal(one$profile$likelihood_ratio$df, 2)
    expect_identical(names(one$common$final), "y5")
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
