make_satterthwaite_fit <- function(m1 = c(2, 8), m2 = c(2, 32), raw = c(1, 4),
                                   test = "standard,mean.var.adjusted") {
    ids <- as.character(seq_along(m1))
    components <- lapply(seq_along(ids), function(i) {
        list(raw_statistic = raw[i], model_df = 2,
             adjusted_statistic = raw[i] / (m2[i] / m1[i]),
             reference_df = m1[i]^2 / m2[i],
             scaling_factor = m2[i] / m1[i], trace1 = m1[i], trace2 = m2[i],
             information = "expected,expected",
             observed_information = "hessian,h1", h1_information = "structured,structured",
             mimic = "lavaan", df_convention = "unrounded",
             selected_test = "mean.var.adjusted", base_test = "standard",
             complete_data = TRUE, component_status = "available")
    })
    names(components) <- ids
    provenance <- lapply(ids, function(id) list(
        estimator = "MLMVS", estimator.effective = "ML",
        test = test, likelihood = "wishart",
        missing = "listwise", categorical = "FALSE", std.ov = "FALSE",
        unweighted = "TRUE", single.group = "TRUE", single.level = "TRUE",
        unbounded = "TRUE"))
    names(provenance) <- ids
    df <- data.frame(cluster = seq_along(ids), n_j = 100, admissible = TRUE,
                     chisq.scaled = vapply(components, `[[`, numeric(1), "adjusted_statistic"),
                     df.scaled = vapply(components, `[[`, numeric(1), "reference_df"),
                     chisq.scaling.factor = vapply(components, `[[`, numeric(1), "scaling_factor"))
    clustinvar:::new_cluster_fit(df, constraint = "none", fit_measures = character(),
        is_scaled = TRUE, chisq_family = list(chisq = "chisq.scaled", df = "df.scaled"),
        swain_correction = FALSE, adjust = NULL, P = 4, n_constrained = 0L,
        likelihood = "wishart", provenance = provenance, test_components = components)
}

test_that("Satterthwaite pooling ignores an auxiliary Browne test in saved provenance", {
    pool <- function(fit) pool_cluster_chisq(fit, pooling = "satterthwaite",
                                            use_swain = FALSE)
    saved <- make_satterthwaite_fit(
        test = "standard,mean.var.adjusted,browne.residual.nt.model"
    )
    expect_equal(pool(saved), pool(make_satterthwaite_fit()))
    components <- attr(saved, "test_components")
    components[[1L]]$base_test <- "browne.residual.nt.model"
    attr(saved, "test_components") <- components
    expect_error(pool(saved), "must use the standard base test")
})

test_that("legacy pooling preserves positional dots and uses selected df", {
    plain <- data.frame(chisq = c(2, 3), df = c(2, 2))
    positional <- pool_cluster_chisq(
        plain, FALSE, "chisq", NULL, FALSE, 0.90, "previously captured by dots"
    )
    expect_equal(positional$chisq, 5)
    expect_equal(positional$df, 4)

    scaled <- data.frame(
        chisq.scaled = c(3, 1), df.scaled = c(1.5, 2.5),
        chisq.scaling.factor = c(2, 4)
    )
    expect_warning(
        pooled <- pool_cluster_chisq(
            scaled, use_swain = FALSE, chisq_col = "chisq.scaled"
        ),
        "Degrees of freedom are not constant"
    )
    expected_scale <- sum(c(2, 4) * c(1.5, 2.5)) / sum(c(1.5, 2.5))
    expected_statistic <- sum(c(3, 1) * c(2, 4)) / expected_scale
    expect_equal(pooled$df, 4)
    expect_equal(pooled$scaling.factor, expected_scale)
    expect_equal(pooled$chisq.scaled, expected_statistic)
})

test_that("research runner aggregates selected df and selected statistics directly", {
    runner_path <- test_path("..", "..", "data-raw",
                             "sim_res_ordinal_pooling_extension.R")
    skip_if_not(file.exists(runner_path),
                "Research runner is excluded from source-package builds")
    runner <- new.env(parent = globalenv())
    expressions <- parse(runner_path)
    definition <- Filter(function(expr) {
        is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
            identical(expr[[2L]], as.name("pool_aggregate"))
    }, as.list(expressions))[[1L]]
    eval(definition, envir = runner)
    aggregate <- runner$pool_aggregate

    ## Deliberately distinguish structural df (4) from selected effective df
    ## (3), and raw_T_sum (10.75) from the package-style reconstructed numerator
    ## (10). This fails if either runner pooling weight/reference df or numerator
    ## reverts to the former implementation.
    local <- data.frame(
        test = "satorra.bentler", raw_T = c(6.25, 4.5), raw_df = c(2, 2),
        T = c(3, 1), df = c(1.25, 1.75), scaling = c(2, 4),
        trace1 = NA_real_, trace2 = NA_real_
    )
    pooled <- aggregate(local, "MLM_SB")
    expect_equal(pooled[["raw_T_sum"]], 10.75)
    expect_equal(pooled[["structural_df"]], 4)
    expect_equal(pooled[["local_df_sum"]], 3)
    expect_equal(pooled[["scale"]], 19 / 6)
    expect_equal(pooled[["T"]], 60 / 19)
    expect_equal(pooled[["df"]], 3)
    expect_equal(pooled[["p"]], pchisq(60 / 19, 3, lower.tail = FALSE))

    ## The experimental global branch continues to use summed direct moments.
    global <- local
    global$test <- "mean.var.adjusted"
    global$raw_T <- c(1, 4)
    global$trace1 <- c(2, 8)
    global$trace2 <- c(2, 32)
    pooled_global <- aggregate(global, "MLMVS_global_experimental")
    expect_equal(pooled_global[["scale"]], 3.4)
    expect_equal(pooled_global[["df"]], 100 / 34)
    expect_equal(pooled_global[["T"]], 5 / 3.4)
})

test_that("global Satterthwaite aggregates moments rather than local effective dfs", {
    fit <- make_satterthwaite_fit()
    pooled <- pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE)
    expect_equal(pooled$scaling.factor, 3.4)
    expect_equal(pooled$df, 100 / 34)
    expect_equal(pooled$raw.chisq, 5)
    expect_equal(pooled$chisq.scaled, 5 / 3.4)
    expect_equal(pooled$structural.df, 4)
    expect_equal(pooled$local.effective.df, 4)
    expect_true(is.na(pooled$rmsea))
    expect_identical(attr(pooled, "pooling"), "satterthwaite")
})

test_that("single-block and equal-scale identities hold", {
    single <- pool_cluster_chisq(make_satterthwaite_fit(2, 2, 1),
        pooling = "satterthwaite", use_swain = FALSE)
    expect_equal(single$chisq.scaled, 1)
    expect_equal(single$df, 2)
    equal <- pool_cluster_chisq(make_satterthwaite_fit(c(2, 2), c(2, 2), c(1, 2)),
        pooling = "satterthwaite", use_swain = FALSE)
    expect_equal(equal$scaling.factor, 1)
    expect_equal(equal$df, 4)
    expect_equal(equal$chisq.scaled, 3)
})

test_that("global mode rejects unsupported inputs and legacy guard is family-aware", {
    fit <- make_satterthwaite_fit()
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite"), "use_swain = FALSE")
    expect_error(pool_cluster_chisq(as.data.frame(fit), pooling = "satterthwaite"),
                 "requires a `cluster_fit` object")
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE,
                                    fit_indices = "cfi"), "Fit indices are unavailable")
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE,
                                    rmsea_ci = TRUE), "rmsea_ci.*must be FALSE")
    expect_error(pool_cluster_chisq(fit), "Scaled pooling is not supported")
    expect_error(pool_cluster_chisq(fit, pooling = "legacy"),
                 "Scaled pooling is not supported")

    ordinary <- clustinvar:::new_cluster_fit(
        data.frame(cluster = c("a", "b"), n_j = c(100, 100),
                   chisq = c(2, 3), df = c(1, 1)),
        constraint = "none", fit_measures = c("chisq", "df"),
        is_scaled = FALSE, chisq_family = list(chisq = "chisq", df = "df"),
        swain_correction = FALSE, adjust = NULL, P = 2
    )
    expect_s3_class(pool_cluster_chisq(ordinary), "cluster_fit_pooled")
    expect_equal(pool_cluster_chisq(ordinary),
                 pool_cluster_chisq(ordinary, pooling = "legacy"))
})

test_that("global mode refuses incomplete, constrained, and inconsistent ingredients", {
    fit <- make_satterthwaite_fit()
    components <- attr(fit, "test_components")
    components[[1]]$complete_data <- FALSE
    attr(fit, "test_components") <- components
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE),
                 "complete input data")

    fit <- make_satterthwaite_fit()
    attr(fit, "constraint") <- "loadings"
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE),
                 "constraint = 'none'")

    fit <- make_satterthwaite_fit()
    components <- attr(fit, "test_components")
    components[[1]]$trace2 <- 8
    attr(fit, "test_components") <- components
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE),
                 "inconsistent")
})

test_that("complete-data eligibility uses the original model-variable rows", {
    set.seed(902)
    n <- 240L
    eta <- rnorm(n)
    dat <- data.frame(
        cluster = rep(1:3, each = 80),
        y1 = eta + rnorm(n, sd = .5), y2 = .8 * eta + rnorm(n, sd = .5),
        y3 = .7 * eta + rnorm(n, sd = .5), y4 = .9 * eta + rnorm(n, sd = .5),
        auxiliary = rnorm(n)
    )
    dat$y1[1] <- NA_real_
    dat$auxiliary[81] <- NA_real_
    extra <- dat[rep(1, 2), ]
    extra$cluster <- c(4L, NA_integer_)
    extra[paste0("y", 1:4)] <- NA_real_
    dat <- rbind(dat, extra)
    dat$cluster <- factor(c("alpha", "zeta", "beta", "omitted")[dat$cluster],
                          levels = c("zeta", "unused", "beta", "alpha", "omitted"))
    # First occurrence order is alpha, then beta, then zeta, not factor order.
    first <- c(1, 161, 81, 242)
    dat <- dat[c(first, sample(setdiff(seq_len(nrow(dat)), first))), ]
    run_fit <- function(rows) cluster_fit(rows, cluster = "cluster",
        model = "f =~ y1 + y2 + y3 + y4", estimator = "MLMVS",
        likelihood = "normal", swain_correction = FALSE, warn = FALSE)
    expect_warning(fit <- run_fit(dat), "Rows with missing cluster IDs are excluded",
                   fixed = TRUE)
    components <- attr(fit, "test_components")
    expect_identical(as.character(fit$cluster), c("zeta", "beta", "alpha"))
    expect_identical(names(components), c("zeta", "beta", "alpha"))
    expect_identical(attr(fit, "omitted_clusters"), "omitted")
    expect_identical(fit$n_j, c(80, 80, 79))
    expect_identical(vapply(components, `[[`, logical(1), "complete_data"),
                     c(zeta = TRUE, beta = TRUE, alpha = FALSE))
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE),
                 "verified complete input data")
    pooled <- pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE,
                                 clusters = c("beta", "zeta"))
    expect_equal(pooled$n_clusters, 2L)
    expect_identical(attr(pooled, "included_clusters"), c("zeta", "beta"))

    # An unused auxiliary variable does not affect analysis-variable completeness.
    dat$y1[1] <- eta[1] + rnorm(1, sd = .5)
    fit_aux <- run_fit(dat[!is.na(dat$cluster), ])
    expect_true(all(vapply(attr(fit_aux, "test_components"), `[[`,
                           logical(1), "complete_data")))
    pooled_aux <- pool_cluster_chisq(fit_aux, pooling = "satterthwaite", use_swain = FALSE)
    expect_identical(attr(pooled_aux, "included_clusters"), c("zeta", "beta", "alpha"))
})

test_that("lavaan-reference fitting detects listwise deletion from norig and nobs", {
    dat <- lavaan::Demo.twolevel[lavaan::Demo.twolevel$cluster <= 5, ]
    first <- match(c(3, 5, 2, 4, 1), dat$cluster)
    dat <- dat[c(first, setdiff(seq_len(nrow(dat)), first)), ]
    ids <- c("rome", "athens", "oslo", "berlin", "zurich")
    dat$cluster <- factor(ids[dat$cluster],
                          levels = c("rome", "athens", "zurich", "unused", "berlin", "oslo"))
    model <- "level: 1\n  fw =~ y1 + y2 + y3 + y4\nlevel: 2\n  y1 ~~ y2 + y3 + y4\n  y2 ~~ y3 + y4\n  y3 ~~ y4"
    run_fit <- function(rows) suppressWarnings({
        reference <- lavaan::cfa(model, data = rows, cluster = "cluster", missing = "listwise")
        cluster_fit(reference, estimator = "MLMVS", swain_correction = FALSE)
    })
    complete <- run_fit(dat)
    expected <- c("oslo", "zurich", "athens", "berlin", "rome")
    expect_identical(as.character(complete$cluster), expected)
    expect_identical(names(attr(complete, "test_components")), expected)
    expect_true(all(vapply(attr(complete, "test_components"), `[[`,
                           logical(1), "complete_data")))
    pooled <- pool_cluster_chisq(complete, pooling = "satterthwaite",
                                 use_swain = FALSE, clusters = "oslo")
    expect_identical(attr(pooled, "included_clusters"), "oslo")
    expect_equal(pooled$n_total, sum(dat$cluster == "oslo"))

    dat$y1[which(dat$cluster == "rome")[2L]] <- NA_real_
    fit <- run_fit(dat)
    expect_identical(fit$cluster, complete$cluster)
    expect_true(all(!vapply(attr(fit, "test_components"), `[[`,
                            logical(1), "complete_data")))
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE),
                 "admissible fits")
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE,
                                   clusters = "oslo"),
                 "verified complete input data")
})

test_that("verified saturated blocks contribute zero moments", {
    fit <- make_satterthwaite_fit()
    components <- attr(fit, "test_components")
    make_saturated <- function(x, raw = 6.93e-14) {
        x$raw_statistic <- raw
        x$model_df <- 0
        x$adjusted_statistic <- NA_real_
        x$reference_df <- NA_real_
        x$scaling_factor <- NA_real_
        x$trace1 <- NA_real_
        x$trace2 <- NA_real_
        x$base_test <- NA_character_
        x
    }
    components[["1"]] <- make_saturated(components[["1"]])
    attr(fit, "test_components") <- components
    pooled <- pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE)
    expect_equal(pooled$raw.chisq, 4)
    expect_equal(pooled$structural.df, 2)
    expect_equal(pooled$local.effective.df, 2)

    fit <- make_satterthwaite_fit(c(2, 2), c(2, 2), c(0, 0))
    components <- attr(fit, "test_components")
    components[["1"]] <- make_saturated(components[["1"]])
    components[["2"]] <- make_saturated(components[["2"]])
    attr(fit, "test_components") <- components
    pooled <- pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE)
    expect_true(is.na(pooled$df))
    expect_true(is.na(pooled$p.value))
    expect_match(attr(pooled, "pooling_note"), "All selected clusters are saturated")

    components[["1"]]$raw_statistic <- 1e-5
    attr(fit, "test_components") <- components
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE),
                 "beyond numerical tolerance")
})

test_that("real saturated lavaan MLMVS fits are handled without trace moments", {
    set.seed(412)
    n <- 240L
    eta <- rnorm(n)
    dat <- data.frame(
        cluster = rep(1:3, each = 80),
        y1 = eta + rnorm(n, sd = .5), y2 = .8 * eta + rnorm(n, sd = .5),
        y3 = .7 * eta + rnorm(n, sd = .5)
    )
    fit <- cluster_fit(dat, cluster = "cluster", model = "f =~ y1 + y2 + y3",
        estimator = "MLMVS", likelihood = "normal", swain_correction = FALSE)
    components <- attr(fit, "test_components")
    expect_true(all(vapply(components, function(x) x$model_df == 0, logical(1))))
    expect_true(all(vapply(components, function(x) is.na(x$trace1) &&
                               is.na(x$base_test), logical(1))))
    pooled <- pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE)
    expect_equal(pooled$structural.df, 0)
    expect_equal(pooled$raw.chisq, 0)
    expect_true(is.na(pooled$df) && is.na(pooled$p.value))
})

test_that("unknown provenance and nonfinite adjusted statistics are refused", {
    fit <- make_satterthwaite_fit()
    provenance <- attr(fit, "provenance")
    for (i in seq_along(provenance)) provenance[[i]]$likelihood <- NA_character_
    attr(fit, "provenance") <- provenance
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE),
                 "complete continuous")

    fit <- make_satterthwaite_fit()
    components <- attr(fit, "test_components")
    components[["1"]]$information <- NA_character_
    attr(fit, "test_components") <- components
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE),
                 "known information")

    fit <- make_satterthwaite_fit()
    components <- attr(fit, "test_components")
    components[["1"]]$adjusted_statistic <- Inf
    attr(fit, "test_components") <- components
    expect_error(pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE),
                 "finite, nonnegative adjusted statistics")
})

test_that("cluster fitting retains unrounded components without lavaan objects", {
    set.seed(512)
    n <- 240L
    eta <- rnorm(n)
    dat <- data.frame(
        cluster = rep(1:3, each = 80),
        y1 = eta + rnorm(n, sd = .5), y2 = .8 * eta + rnorm(n, sd = .5),
        y3 = .7 * eta + rnorm(n, sd = .5), y4 = .9 * eta + rnorm(n, sd = .5)
    )
    fit <- cluster_fit(dat, cluster = "cluster", model = "f =~ y1 + y2 + y3 + y4",
                       estimator = "MLMVS", likelihood = "normal",
                       swain_correction = FALSE, return_lavaan = FALSE)
    components <- attr(fit, "test_components")
    expect_null(attr(fit, "lavaan_fits"))
    expect_true(all(vapply(components, function(x) identical(x$component_status,
                                                              "available"), logical(1))))
    expect_true(all(vapply(components, function(x) is.finite(x$trace1) &&
        is.finite(x$trace2) && x$complete_data, logical(1))))
    pooled <- pool_cluster_chisq(fit, pooling = "satterthwaite", use_swain = FALSE)
    expect_equal(pooled$n_clusters, 3L)
    expect_true(is.na(pooled$rmsea))
})

test_that("component metadata stays keyed through filtering and cluster selection", {
    fit <- make_satterthwaite_fit()
    selected <- pool_cluster_chisq(fit, pooling = "satterthwaite",
                                   use_swain = FALSE, clusters = 2)
    expect_identical(attr(selected, "included_clusters"), "2")
    filtered <- filter_clusters(fit, clusters = 2, verbose = FALSE)
    expect_identical(names(attr(filtered, "test_components")), "2")
})

test_that("independent blocks match multigroup MLMVS trace moments", {
    set.seed(731)
    n <- 240L
    eta <- rnorm(n)
    dat <- data.frame(
        cluster = rep(1:3, each = 80),
        y1 = eta + rnorm(n, sd = .55), y2 = .8 * eta + rnorm(n, sd = .55),
        y3 = .7 * eta + rnorm(n, sd = .55), y4 = .9 * eta + rnorm(n, sd = .55)
    )
    model <- "f =~ y1 + y2 + y3 + y4"
    for (likelihood in c("normal", "wishart")) {
        separate <- cluster_fit(dat, cluster = "cluster", model = model,
            estimator = "MLMVS", likelihood = likelihood, swain_correction = FALSE)
        components <- attr(separate, "test_components")
        multigroup <- lavaan::cfa(model, data = dat, group = "cluster",
            estimator = "MLMVS", likelihood = likelihood)
        test <- lavaan::lavInspect(multigroup, "test")[["mean.var.adjusted"]]
        expect_equal(sum(vapply(components, `[[`, numeric(1), "raw_statistic")),
                     unname(lavaan::fitMeasures(multigroup, "chisq")), tolerance = 2e-5)
        expect_equal(sum(vapply(components, `[[`, numeric(1), "trace1")),
                     test$trace.UGamma, tolerance = 2e-5)
        expect_equal(sum(vapply(components, `[[`, numeric(1), "trace2")),
                     test$trace.UGamma2, tolerance = 2e-5)
    }
})

test_that("raw invariance preserves MLMVS pooling metadata without retained fits", {
    set.seed(731)
    n <- 240L
    eta <- rnorm(n)
    dat <- data.frame(
        cluster = rep(1:3, each = 80),
        y1 = eta + rnorm(n, sd = .55), y2 = .8 * eta + rnorm(n, sd = .55),
        y3 = .7 * eta + rnorm(n, sd = .55), y4 = .9 * eta + rnorm(n, sd = .55)
    )
    model <- "f =~ y1 + y2 + y3 + y4"
    dat$irrelevant <- NA_real_
    pooled <- function(x) pool_cluster_chisq(x, pooling = "satterthwaite", use_swain = FALSE)
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLMVS", clusters = c(3, 1), return_lavaan = FALSE)$configural
    expect_null(attr(cfg, "lavaan_fits"))
    expect_identical(names(attr(cfg, "test_components")), c("1", "3"))
    expect_identical(names(attr(cfg, "provenance")), c("1", "3"))
    expect_identical(names(attr(cfg, "robust_test")), c("1", "3"))
    global <- pooled(cfg)
    expect_identical(attr(global, "included_clusters"), c("1", "3"))
    selected_dat <- dat[dat$cluster != 2, ]
    direct <- lavaan::cfa(model, data = selected_dat, group = "cluster",
        estimator = "MLMVS", likelihood = "normal", meanstructure = TRUE)
    tests <- lavaan::lavInspect(direct, "test")
    expect_equal(global$M1, tests[["mean.var.adjusted"]]$trace.UGamma, tolerance = 2e-5)
    expect_equal(global$M2, tests[["mean.var.adjusted"]]$trace.UGamma2, tolerance = 2e-5)
    expect_equal(global$raw.chisq, tests[["standard"]]$stat, tolerance = 2e-5)
    expect_equal(global$chisq.scaled, tests[["mean.var.adjusted"]]$stat, tolerance = 2e-5)
    expect_equal(global$df, tests[["mean.var.adjusted"]]$df, tolerance = 2e-5)
    ref <- cluster_invariance(selected_dat, cluster = "cluster", model = model,
        estimator = "MLMVS", return_lavaan = TRUE)$configural
    expect_equal(pooled(cfg), pooled(ref))

    dat$y1[which(dat$cluster == 2)[1L]] <- NA_real_
    all_cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLMVS", return_lavaan = FALSE)$configural
    expect_false(attr(all_cfg, "test_components")[["2"]]$complete_data)
    expect_error(pooled(all_cfg), "verified complete input data")
    reused <- cluster_invariance(all_cfg, clusters = c(3, 1))$configural
    expect_identical(names(attr(reused, "test_components")), c("1", "3"))
    expect_equal(pooled(reused), pooled(cfg))

    inadmissible <- cfg
    inadmissible$admissible[1] <- FALSE
    expect_error(pooled(inadmissible), "admissible fits")
    bounded <- cfg
    bounded_provenance <- attr(bounded, "provenance")
    bounded_provenance[[1]]$unbounded <- "FALSE"
    attr(bounded, "provenance") <- bounded_provenance
    expect_error(pooled(bounded), "unbounded")
})
