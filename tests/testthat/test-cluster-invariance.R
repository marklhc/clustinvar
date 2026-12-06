test_that("cluster_invariance configural matches per-cluster lavaan fits", {
    skip_if_not_installed("lavaan")
    set.seed(42)
    n_j <- c(60, 80, 100)
    dat <- do.call(rbind, lapply(seq_along(n_j), function(j) {
        eta <- rnorm(n_j[j])
        data.frame(country = paste0("c", j),
            y1 = 0.8 * eta + rnorm(n_j[j]),
            y2 = 0.9 * eta + 1 + rnorm(n_j[j]),
            y3 = 1.0 * eta + 2 + rnorm(n_j[j]))
    }))
    model <- "f =~ y1 + y2 + y3"

    cfg <- cluster_invariance(dat, cluster = "country", model = model)
    expect_s3_class(cfg, "cluster_invariance")
    expect_identical(cfg$level, "configural")
    expect_s3_class(cfg$configural, "cluster_fit")
    expect_identical(attr(cfg$configural, "constraint"), "none")
    expect_null(cfg$result)
    expect_identical(cfg$configural$cluster, paste0("c", 1:3))
    expect_true(all(cfg$configural$admissible))

    for (id in paste0("c", 1:3)) {
        ref <- lavaan::cfa(model, data = dat[dat$country == id, ],
            meanstructure = TRUE, likelihood = "wishart", warn = FALSE)
        expect_equal(cfg$configural$chisq[cfg$configural$cluster == id],
            unname(lavaan::fitMeasures(ref, "chisq")), tolerance = 1e-10)
        expect_equal(cfg$configural$df[cfg$configural$cluster == id],
            unname(lavaan::fitMeasures(ref, "df")))
    }
})

invariance_profile_data <- function() {
    set.seed(42)
    n_j <- c(60, 80, 100)
    do.call(rbind, lapply(seq_along(n_j), function(j) {
        eta <- rnorm(n_j[j])
        data.frame(country = paste0("c", j),
            y1 = 0.8 * eta + rnorm(n_j[j]),
            y2 = 0.9 * eta + 1 + rnorm(n_j[j]),
            y3 = 1.0 * eta + 2 + rnorm(n_j[j]))
    }))
}

test_that("unsupported invariance options are identified without forcing dots", {
    expect_error(cluster_invariance(group.equal = stop("forced"), missing = stop("forced")),
                 "Unknown arguments: `group.equal`, `missing`.*Use `cluster.equal`")
    expect_error(cluster_invariance(typo = ), "Unknown arguments: `typo`")
    expect_error(cluster_invariance(
        NULL, NULL, NULL, "none", NULL, "md", NULL, 0L, list(), TRUE,
        NULL, NULL, NULL, FALSE, TRUE, "BH", stop("forced"), extra = stop("forced")),
        "unnamed `\\.\\.\\.` argument 1, `extra`")
    expect_error(cluster_invariance(cluster.equal = "residuals"),
                 "`cluster.equal` must be.*scalar")
})

test_that("whole invariance results are not implicitly unwrapped", {
    out <- cluster_invariance(invariance_profile_data(), "country",
        "f =~ y1 + y2 + y3", return_lavaan = FALSE)
    guidance <- "whole `cluster_invariance` result.*\\$configural"
    expect_error(cluster_invariance(out, cluster.equal = "loadings"), guidance)
    expect_error(cluster_metric(out), paste0(guidance, ".*return_lavaan = TRUE"))
    expect_error(cluster_scalar(out), paste0(guidance, ".*return_lavaan = TRUE"))
    expect_s3_class(cluster_invariance(out$configural), "cluster_invariance")
})

test_that("negative retained standard df is diagnosed without dropping configural rows", {
    dat <- invariance_profile_data()
    split_dat <- split(dat[c("y1", "y2", "y3")], dat$country)
    moment_args <- list(sample.cov = lapply(split_dat, stats::cov),
        sample.mean = lapply(split_dat, colMeans),
        sample.nobs = lengths(lapply(split_dat, row.names)))
    fit <- function(model, moments) {
        args <- if (moments) moment_args else list(data = dat, cluster = "country")
        suppressWarnings(do.call(cluster_invariance,
            c(args, list(model = model, swain_correction = FALSE))))$configural
    }
    diagnosis <- "Underidentified configural model (standard df = -1)."
    for (moments in c(FALSE, TRUE)) {
        cfg <- fit("f =~ y1 + y2", moments)
        expect_identical(cfg$cluster, names(split_dat))
        expect_equal(cfg$df, rep(-1, 3))
        expect_identical(cfg$admissible, rep(FALSE, 3))
        expect_identical(cfg$admissibility_note, rep(diagnosis, 3))
        expect_true(all(grepl(diagnosis, cfg$note, fixed = TRUE)))
        expect_length(cluster_lavaan_fits(cfg), 3)

        # Report actual fit df even if the displayed df has been changed.
        cfg$df[] <- 0
        error <- "Cluster 'c1': Underidentified configural model \\(standard df = -1\\)"
        expect_error(cluster_metric(cfg, "y1", method = "md"), error)
        expect_error(cluster_metric(cfg, "y1"), error)
        expect_error(cluster_metric(cfg, "y1", admissibility = "allow"), error)
        expect_error(cluster_scalar(cfg, "y1"), error)

        saturated <- fit("f =~ y1 + y2 + y3", moments)
        expect_equal(saturated$df, rep(0, 3))
        expect_true(all(saturated$admissible))
        expect_s3_class(cluster_metric(saturated, "y1", method = "md"), "cluster_metric")
    }
})

invariance_raw_profile <- function(dat, model, equal) {
    args <- list(data = dat, cluster = "country", model = model,
                 cluster.equal = equal, marker = "y1", max_steps = 10)
    test_fixture("raw-invariance-profile", args,
                 function() do.call(cluster_invariance, args))
}

test_that("cluster_invariance metric and scalar match multigroup lavaan", {
    dat <- invariance_profile_data()
    model <- "f =~ y1 + y2 + y3"

    metric <- invariance_raw_profile(dat, model, "loadings")
    scalar <- invariance_raw_profile(dat, model, c("loadings", "intercepts"))
    expect_s3_class(metric$result, "cluster_metric")
    expect_s3_class(scalar$result, "cluster_scalar")
    expect_identical(metric$level, "metric")
    expect_identical(scalar$level, "scalar")
    expect_true(metric$result$profile$status == "score_converged")
    expect_true(scalar$result$profile$status == "score_converged")

    mg <- function(equal) lavaan::cfa(model, data = dat, group = "country",
        group.equal = equal, likelihood = "wishart", meanstructure = TRUE,
        warn = FALSE)
    config_chisq <- unname(lavaan::fitMeasures(mg(NULL), "chisq"))
    expect_equal(metric$result$profile$likelihood_ratio$statistic,
        unname(lavaan::fitMeasures(mg("loadings"), "chisq")) - config_chisq,
        tolerance = 1e-4)
    expect_equal(scalar$result$profile$likelihood_ratio$statistic,
        unname(lavaan::fitMeasures(mg(c("loadings", "intercepts")), "chisq")) -
            config_chisq, tolerance = 1e-4)
    expect_equal(metric$result$profile$likelihood_ratio$df,
        (3L - 1L) * (3L - 1L))
    expect_equal(scalar$result$profile$likelihood_ratio$df,
        2L * (3L - 1L) * (3L - 1L))

    # Two-stage form: cluster_fit object input reproduces the one-call result.
    two_stage <- cluster_invariance(metric$configural,
        cluster.equal = "loadings", marker = "y1")
    expect_equal(two_stage$result$profile$likelihood_ratio$statistic,
        metric$result$profile$likelihood_ratio$statistic, tolerance = 1e-10)

    # Stray moment arguments are rejected with stored-fit input.
    expect_error(cluster_invariance(metric$configural,
        cluster.equal = "loadings", marker = "y1",
        sample.nobs = c(60, 80, 100)), "moment and raw-data inputs")
    expect_error(cluster_invariance(metric$configural,
        cluster.equal = "loadings", marker = "y1",
        sample.mean = list(c(y1 = 0, y2 = 1, y3 = 2),
            c(y1 = 0, y2 = 1, y3 = 2), c(y1 = 0, y2 = 1, y3 = 2))),
        "moment and raw-data inputs")
})

test_that("ANOVA uses global profile discrepancies and sequential degrees of freedom", {
    dat <- invariance_profile_data()
    model <- "f =~ y1 + y2 + y3"
    metric <- invariance_raw_profile(dat, model, "loadings")
    scalar <- invariance_raw_profile(dat, model, c("loadings", "intercepts"))
    cfg <- cluster_invariance(scalar$configural, clusters = c("c3", "c1", "c2"))

    table <- stats::anova(cfg, metric, scalar)
    expect_s3_class(table, "anova")
    expect_identical(rownames(table), c("configural", "metric", "scalar"))
    expect_equal(table$Df, c(0, 4, 8))
    expect_equal(table[["Df diff"]], c(NA, 4, 4))
    expect_equal(table$Chisq[-1L], c(metric$result$profile$final_chisq,
                                   scalar$result$profile$final_chisq), tolerance = 0)
    for (pair in list(stats::anova(metric, scalar), stats::anova(cfg, metric))) {
        expect_true(is.na(pair[["Chisq diff"]][1L]))
        expect_equal(pair[["Chisq diff"]][2L],
                     table[rownames(pair)[2L], "Chisq diff"], tolerance = 0)
    }
    expect_equal(stats::anova(cfg, scalar)[["Chisq diff"]][2L],
                 scalar$result$profile$likelihood_ratio$statistic, tolerance = 1e-12)

    mg <- function(equal) lavaan::cfa(model, data = dat, group = "country",
        group.equal = equal, likelihood = "wishart", meanstructure = TRUE,
        warn = FALSE)
    joint <- lavaan::lavTestLRT(mg(NULL), mg("loadings"), mg(c("loadings", "intercepts")))
    expect_equal(table[["Chisq diff"]], joint[["Chisq diff"]], tolerance = 1e-4)
    expect_equal(table[["Pr(>Chisq)"]], joint[["Pr(>Chisq)"]], tolerance = 1e-4)
    expect_error(stats::anova(scalar, metric), "increasing restriction")
    expect_error(stats::anova(cfg, scalar$result), "cluster_invariance")
})

test_that("ANOVA verifies retained baselines rather than comparing displayed fit", {
    dat <- invariance_profile_data()
    model <- "f =~ y1 + y2 + y3"
    metric <- invariance_raw_profile(dat, model, "loadings")

    # Reflect observations about each cluster mean. This keeps the sample
    # moments (and model fit) the same but changes the actual observations.
    reflected <- dat
    for (v in c("y1", "y2", "y3")) {
        reflected[[v]] <- 2 * ave(dat[[v]], dat$country) - dat[[v]]
    }
    cfg <- cluster_invariance(reflected, "country", model)
    expect_equal(cfg$configural$chisq, metric$configural$chisq, tolerance = 1e-8)
    expect_error(stats::anova(cfg, metric), "different observations")

    cfg <- cluster_invariance(dat, "country", model, return_lavaan = FALSE)
    expect_error(stats::anova(cfg, metric), "retained configural lavaan fits")
    cfg <- cluster_invariance(metric$configural, clusters = c("c1", "c2"))
    expect_error(stats::anova(cfg, metric), "same cohort")
    md <- cluster_invariance(metric$configural, cluster.equal = "loadings",
                            marker = "y1", method = "md")
    expect_error(stats::anova(md, invariance_raw_profile(dat, model,
                                 c("loadings", "intercepts"))), "MD is not supported")
})

test_that("ANOVA checks achieved convergence and ignores marker names", {
    dat <- invariance_profile_data()
    model <- "f =~ y1 + y2 + y3"
    metric <- invariance_raw_profile(dat, model, "loadings")
    scalar <- invariance_raw_profile(dat, model, c("loadings", "intercepts"))
    named_scalar <- cluster_invariance(metric$configural,
        cluster.equal = c("loadings", "intercepts"), marker = c(item = "y1"))
    expect_equal(stats::anova(metric, named_scalar), stats::anova(metric, scalar),
                 tolerance = 1e-10)

    loose_scalar <- cluster_invariance(metric$configural,
        cluster.equal = c("loadings", "intercepts"), marker = "y1", max_steps = 0,
        control = list(score_tolerance = 1e10))
    expect_identical(loose_scalar$result$profile$status, "score_converged")
    expect_type(loose_scalar$result$profile$likelihood_ratio, "list")
    expect_error(stats::anova(metric, loose_scalar), "default profile score and nuisance tolerances")
})

test_that("cluster_invariance moment input matches raw-data results", {
    dat <- invariance_profile_data()
    model <- "f =~ y1 + y2 + y3"
    split_dat <- split(dat, dat$country)
    # Unbiased covariances, as required by the moment interface.
    covs <- lapply(split_dat, function(d) cov(d[, -1]))
    means <- lapply(split_dat, function(d) colMeans(d[, -1]))
    sizes <- vapply(split_dat, nrow, numeric(1))

    moment_metric <- cluster_invariance(model = model, sample.cov = covs,
        sample.mean = means, sample.nobs = sizes,
        cluster.equal = "loadings", marker = "y1", max_steps = 10)
    raw_metric <- invariance_raw_profile(dat, model, "loadings")
    raw_scalar <- invariance_raw_profile(dat, model, c("loadings", "intercepts"))
    expect_equal(moment_metric$result$profile$likelihood_ratio$statistic,
        raw_metric$result$profile$likelihood_ratio$statistic, tolerance = 1e-6)
    expect_equal(moment_metric$configural$chisq, raw_metric$configural$chisq,
        tolerance = 1e-10)

    moment_scalar <- cluster_invariance(model = model, sample.cov = covs,
        sample.mean = means, sample.nobs = sizes,
        cluster.equal = c("loadings", "intercepts"), marker = "y1",
        max_steps = 10)
    expect_equal(moment_scalar$result$profile$likelihood_ratio$statistic,
        raw_scalar$result$profile$likelihood_ratio$statistic, tolerance = 1e-6)
    alternate <- cluster_invariance(moment_scalar$configural, clusters = rev(names(covs)),
        cluster.equal = c("loadings", "intercepts"), marker = "y2",
        return_lavaan = FALSE)
    expect_null(alternate$result$lavaan_fits)
    expect_equal(stats::anova(moment_metric, alternate)[2L, "Chisq diff"],
        stats::anova(raw_metric, raw_scalar)[2L, "Chisq diff"], tolerance = 1e-5)
    expect_error(stats::anova(raw_metric, moment_scalar), "data/sample moments differ")

    # Configural-only moment input works without means.
    moment_cfg <- cluster_invariance(model = model, sample.cov = covs,
        sample.nobs = sizes)
    expect_identical(moment_cfg$level, "configural")
    expect_equal(moment_cfg$configural$chisq, raw_metric$configural$chisq,
        tolerance = 1e-10)
})

test_that("cluster_invariance input validation", {
    skip_if_not_installed("lavaan")
    set.seed(42)
    n_j <- c(60, 80, 100)
    dat <- do.call(rbind, lapply(seq_along(n_j), function(j) {
        eta <- rnorm(n_j[j])
        data.frame(country = paste0("c", j),
            y1 = 0.8 * eta + rnorm(n_j[j]),
            y2 = 0.9 * eta + 1 + rnorm(n_j[j]),
            y3 = 1.0 * eta + 2 + rnorm(n_j[j]))
    }))
    model <- "f =~ y1 + y2 + y3"
    covs <- lapply(split(dat, dat$country), function(d) cov(d[, -1]))
    sizes <- vapply(split(dat, dat$country), nrow, numeric(1))

    expect_error(cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = "residuals"), "cluster.equal")
    expect_error(cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = "lv.variances"), "cluster.equal")
    expect_error(cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = "loadings"), "marker")
    expect_error(cluster_invariance(model = model, sample.cov = covs,
        sample.nobs = sizes, cluster.equal = c("loadings", "intercepts"),
        marker = "y1"), "mean")
    expect_error(cluster_invariance(), "Supply")
    expect_error(cluster_invariance(dat, cluster = "country", model = model,
        sample.cov = covs), "not both")
    # Stray moment arguments must not be silently ignored with raw-data or
    # stored-fit input.
    expect_error(cluster_invariance(dat, cluster = "country", model = model,
        sample.mean = c(y1 = 0, y2 = 1, y3 = 2)), "not both")
    expect_error(cluster_invariance(dat, cluster = "country", model = model,
        sample.nobs = c(60, 80, 100)), "not both")
    expect_error(cluster_invariance(dat, cluster = "country", model = model,
        nonsense = 1), "Unknown arguments")
    expect_error(cluster_invariance(dat, cluster = "country",
        model = "f =~ y1 + missing_var"), "fit failed")
    expect_error(cluster_invariance(dat[1:50, ], cluster = "country",
        model = model), "At least two clusters")
})

test_that("cluster_invariance rejects single-cluster moment input", {
    skip_if_not_installed("lavaan")
    set.seed(7)
    dat <- data.frame(country = rep("c1", 100),
        y1 = rnorm(100), y2 = rnorm(100), y3 = rnorm(100))
    single_cov <- list(c1 = cov(dat[, -1]))
    expect_error(cluster_invariance(model = "f =~ y1 + y2 + y3",
        sample.cov = single_cov, sample.nobs = c(c1 = 100)),
        "At least two clusters")
    single_matrix <- cov(dat[, -1])
    expect_error(cluster_invariance(model = "f =~ y1 + y2 + y3",
        sample.cov = single_matrix, sample.nobs = 100),
        "At least two clusters")
})

test_that("cluster_invariance supports vector and factor cluster input", {
    skip_if_not_installed("lavaan")
    set.seed(42)
    n_j <- c(60, 80)
    dat <- do.call(rbind, lapply(seq_along(n_j), function(j) {
        eta <- rnorm(n_j[j])
        data.frame(y1 = 0.8 * eta + rnorm(n_j[j]),
            y2 = 0.9 * eta + 1 + rnorm(n_j[j]),
            y3 = 1.0 * eta + 2 + rnorm(n_j[j]))
    }))
    model <- "f =~ y1 + y2 + y3"
    ids <- rep(c("A", "B"), times = n_j)
    by_name <- cluster_invariance(dat, cluster = ids, model = model)
    expect_identical(by_name$configural$cluster, c("A", "B"))
    # A factor with unused levels is handled by its observed values.
    by_factor <- cluster_invariance(dat, cluster = factor(ids, levels = c("A", "B", "C")),
        model = model)
    expect_identical(by_factor$configural$cluster, c("A", "B"))
    expect_equal(by_factor$configural$chisq, by_name$configural$chisq,
        tolerance = 1e-12)

    # Missing cluster IDs are warned and excluded; the remaining cluster fits.
    dat_na <- data.frame(country = c(rep("A", 60), rep("B", 40), rep(NA, 40)),
        dat[c(seq_len(100), seq_len(40)), ], stringsAsFactors = FALSE)
    expect_true(nrow(dat_na) == 140)
    expect_warning(
        with_na <- cluster_invariance(dat_na, cluster = "country",
            model = model),
        "missing cluster IDs")
    expect_identical(with_na$configural$cluster, c("A", "B"))

    expect_error(cluster_invariance(as.matrix(dat), cluster = ids,
        model = model), "data frame")
    expect_error(cluster_invariance(dat, cluster = c("A", "B"),
        model = model), "does not match rows")
    expect_error(cluster_invariance(dat, cluster = "region",
        model = model), "not found")
})

test_that("cluster_invariance positive-df configural matches per-cluster fits", {
    skip_if_not_installed("lavaan")
    set.seed(42)
    n_j <- c(60, 80, 100)
    dat <- do.call(rbind, lapply(seq_along(n_j), function(j) {
        eta <- rnorm(n_j[j])
        data.frame(country = paste0("c", j),
            y1 = 0.8 * eta + rnorm(n_j[j]),
            y2 = 0.9 * eta + 1 + rnorm(n_j[j]),
            y3 = 1.0 * eta + 2 + rnorm(n_j[j]),
            y4 = 1.1 * eta + 0.5 + rnorm(n_j[j]))
    }))
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "country", model = model)
    expect_true(all(cfg$configural$df == 2))
    for (id in paste0("c", 1:3)) {
        ref <- lavaan::cfa(model, data = dat[dat$country == id, ],
            meanstructure = TRUE, likelihood = "wishart", warn = FALSE)
        expect_equal(cfg$configural$chisq[cfg$configural$cluster == id],
            unname(lavaan::fitMeasures(ref, "chisq")), tolerance = 1e-10)
    }
})

test_that("cluster_invariance MD method invariants", {
    dat <- invariance_profile_data()
    model <- "f =~ y1 + y2 + y3"
    metric_md <- cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = "loadings", marker = "y1", method = "md")
    scalar_md <- cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = c("loadings", "intercepts"), marker = "y1",
        method = "md")
    expect_identical(metric_md$level, "metric")
    expect_identical(scalar_md$level, "scalar")
    expect_identical(metric_md$result$profile$status, "md_only")
    expect_identical(scalar_md$result$profile$status, "md_only")
    expect_true(is.finite(metric_md$result$md$Q) && metric_md$result$md$Q >= 0)
    expect_true(is.finite(scalar_md$result$md$Q) && scalar_md$result$md$Q >= 0)
    expect_equal(sum(metric_md$result$md$contributions), metric_md$result$md$Q,
        tolerance = 1e-10)
    expect_equal(sum(scalar_md$result$md$contributions), scalar_md$result$md$Q,
        tolerance = 1e-10)
    expect_equal(metric_md$result$md$df, 2L * 2L)
    expect_equal(scalar_md$result$md$df, 2L * 2L * 2L)
    expect_equal(metric_md$result$md$p_value,
        stats::pchisq(metric_md$result$md$Q, metric_md$result$md$df,
            lower.tail = FALSE), tolerance = 1e-12)
    # print/summary methods run without error
    expect_output(print(metric_md), "cluster_invariance")
    expect_output(print(scalar_md), "cluster_invariance")
    expect_s3_class(summary(metric_md), "cluster_invariance")
})

test_that("cluster_invariance print and summary for all levels", {
    skip_if_not_installed("lavaan")
    set.seed(42)
    n_j <- c(60, 80)
    dat <- do.call(rbind, lapply(seq_along(n_j), function(j) {
        eta <- rnorm(n_j[j])
        data.frame(country = paste0("c", j),
            y1 = 0.8 * eta + rnorm(n_j[j]),
            y2 = 0.9 * eta + 1 + rnorm(n_j[j]),
            y3 = 1.0 * eta + 2 + rnorm(n_j[j]))
    }))
    model <- "f =~ y1 + y2 + y3"
    cfg <- cluster_invariance(dat, cluster = "country", model = model)
    expect_output(print(cfg), "configural")
    expect_s3_class(summary(cfg), "cluster_invariance")
    cfg_no_fits <- cluster_invariance(dat, cluster = "country",
        model = model, return_lavaan = FALSE)
    expect_output(print(cfg_no_fits), "configural")
    metric <- cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = "loadings", marker = "y1", method = "md")
    expect_output(print(metric), "metric")
    scalar <- cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = c("loadings", "intercepts"), marker = "y1",
        method = "md")
    expect_output(print(scalar), "scalar")
})

test_that("cluster_invariance applies cluster selection to configural", {
    skip_if_not_installed("lavaan")
    set.seed(42)
    n_j <- c(60, 80, 100)
    dat <- do.call(rbind, lapply(seq_along(n_j), function(j) {
        eta <- rnorm(n_j[j])
        data.frame(country = paste0("c", j),
            y1 = 0.8 * eta + rnorm(n_j[j]),
            y2 = 0.9 * eta + 1 + rnorm(n_j[j]),
            y3 = 1.0 * eta + 2 + rnorm(n_j[j]))
    }))
    model <- "f =~ y1 + y2 + y3"

    # Configural level honors clusters and returns only the selected rows.
    cfg_sel <- cluster_invariance(dat, cluster = "country", model = model,
        clusters = c("c1", "c3"))
    expect_identical(cfg_sel$configural$cluster, c("c1", "c3"))

    # Metric/scalar estimation also honors selection: the unselected cluster
    # must not contribute or trigger a failure before the estimator runs.
    metric_sel <- cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = "loadings", marker = "y1", clusters = c("c1", "c3"),
        max_steps = 10)
    expect_identical(metric_sel$configural$cluster, c("c1", "c3"))
    expect_identical(metric_sel$result$cluster, c("c1", "c3"))
    expect_true(metric_sel$result$profile$status == "score_converged")

    # Selected-subset results match fitting those clusters alone.
    subset_only <- cluster_invariance(dat[dat$country %in% c("c1", "c3"), ],
        cluster = "country", model = model, cluster.equal = "loadings",
        marker = "y1", max_steps = 10)
    expect_equal(metric_sel$result$profile$likelihood_ratio$statistic,
        subset_only$result$profile$likelihood_ratio$statistic, tolerance = 1e-6)

    # Fewer than two selected clusters errors.
    expect_error(cluster_invariance(dat, cluster = "country", model = model,
        clusters = "c1"), "At least two selected clusters")
    expect_error(cluster_invariance(dat, cluster = "country", model = model,
        clusters = "nope"), "Unknown cluster ID")
})

test_that("new raw and moment fits select before fitting and adjusting p-values", {
    set.seed(731)
    n_j <- c(c1 = 100L, c2 = 70L, c3 = 55L)
    dat <- do.call(rbind, lapply(names(n_j), function(id) {
        eta <- rnorm(n_j[[id]])
        shift <- if (id == "c3") 1 else 0
        data.frame(country = id,
            y1 = eta + rnorm(n_j[[id]], sd = .55) + shift,
            y2 = .8 * eta + rnorm(n_j[[id]], sd = .55),
            y3 = .7 * eta + rnorm(n_j[[id]], sd = .55),
            y4 = .9 * eta + rnorm(n_j[[id]], sd = .55))
    }))
    model <- "f =~ y1 + y2 + y3 + y4"
    selected <- c("c3", "c1", "c3")
    kept <- dat$country %in% selected
    subset_fit <- cluster_invariance(dat[kept, ], cluster = "country", model = model)$configural
    full_fit <- cluster_invariance(dat, cluster = "country", model = model)$configural
    reused <- cluster_invariance(full_fit, clusters = selected)$configural
    expect_equal(reused$pvalue.adj, full_fit$pvalue.adj[c(1, 3)])

    broken <- dat
    broken$y4[!kept] <- NA_real_
    expect_error(cluster_invariance(broken, cluster = "country", model = model), "c2.*fit failed")
    fit <- cluster_invariance(broken, cluster = "country", model = model,
        clusters = selected)$configural
    expect_identical(fit$cluster, c("c1", "c3"))
    expect_equal(fit$n_j, unname(n_j[c("c1", "c3")]))
    expect_equal(fit$pvalue.adj, subset_fit$pvalue.adj, tolerance = 1e-12)
    expect_equal(fit$pvalue.swain.adj, subset_fit$pvalue.swain.adj, tolerance = 1e-12)
    retained <- attr(fit, "lavaan_fits")
    expect_equal(lavaan::lavInspect(retained[["c1"]], "sampstat")$mean,
        colMeans(dat[dat$country == "c1", -1]))

    groups <- split(dat[, -1], dat$country)
    covs <- lapply(groups, stats::cov)
    means <- lapply(groups, colMeans)[c("c3", "c1", "c2")]
    sizes <- c(c2 = 1, c3 = n_j[["c3"]], c1 = n_j[["c1"]])
    covs$c2[1, 1] <- -1
    expect_error(cluster_invariance(model = model, sample.cov = covs,
        sample.mean = means, sample.nobs = sizes), "c2.*covariance matrix")
    moments <- cluster_invariance(model = model, sample.cov = covs,
        sample.mean = means, sample.nobs = sizes, clusters = selected)$configural
    expect_identical(moments$cluster, c("c1", "c3"))
    expect_equal(moments$n_j, unname(n_j[c("c1", "c3")]))
    expect_equal(moments$pvalue.adj, subset_fit$pvalue.adj, tolerance = 1e-9)
    expect_error(cluster_invariance(model = model, sample.cov = covs,
        sample.mean = means[c("c3", "c1")], sample.nobs = sizes, clusters = selected),
        "one value for each covariance matrix")
    unnamed <- cluster_invariance(model = model, sample.cov = unname(covs),
        sample.nobs = c(n_j[["c1"]], 1, n_j[["c3"]]), clusters = c(3, 1))$configural
    expect_identical(unnamed$cluster, c("1", "3"))
    expect_equal(unnamed$n_j, unname(n_j[c("c1", "c3")]))
})

test_that("cluster_invariance validates shared controls before fitting", {
    args <- list(data = data.frame(country = c("a", "b")),
        cluster = "country", model = "f =~ y1 + y2 + y3")
    for (control in c("return_lavaan", "swain_correction", "sample.cov.rescale")) {
        expect_error(do.call(cluster_invariance, c(args, stats::setNames(list(NA), control))),
            paste0(control, ".*TRUE or FALSE"))
    }
    expect_error(do.call(cluster_invariance, c(args, list(cluster.equal = NA_character_))),
        "cluster.equal")
    expect_error(do.call(cluster_invariance, c(args, list(adjust = "invalid"))), "adjust")
    expect_error(do.call(cluster_invariance, c(args, list(clusters = matrix(c("a", "b"))))),
        "character/numeric vector")
    expect_error(do.call(cluster_invariance, c(args, list(clusters = "a"))),
        "two selected clusters")
    expect_error(do.call(cluster_invariance, c(args, list(cluster.equal = "loadings",
        marker = "y1", return_lavaan = FALSE))), "retained")
})

test_that("cluster_invariance metric aligns with mean-structure refits", {
    skip_if_not_installed("lavaan")
    # Nonzero item and factor means: configural fits retain a mean structure,
    # and the metric profile must reproduce the joint multigroup LR.
    set.seed(42)
    n_j <- c(60, 80, 100)
    dat <- do.call(rbind, lapply(seq_along(n_j), function(j) {
        eta <- rnorm(n_j[j], mean = 1.5)
        data.frame(country = paste0("c", j),
            y1 = 0.8 * eta + rnorm(n_j[j]),
            y2 = 0.9 * eta + 1 + rnorm(n_j[j]),
            y3 = 1.0 * eta + 2 + rnorm(n_j[j]))
    }))
    model <- "f =~ y1 + y2 + y3"
    metric <- cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = "loadings", marker = "y1", max_steps = 10)
    expect_true(metric$result$profile$status == "score_converged")
    mg <- function(equal) lavaan::cfa(model, data = dat, group = "country",
        group.equal = equal, likelihood = "wishart", meanstructure = TRUE,
        warn = FALSE)
    config_chisq <- unname(lavaan::fitMeasures(mg(NULL), "chisq"))
    mg_metric <- mg("loadings")
    expect_equal(metric$result$profile$likelihood_ratio$statistic,
        unname(lavaan::fitMeasures(mg_metric, "chisq")) - config_chisq,
        tolerance = 1e-4)
    # Common loading SEs match the multigroup common-loading estimates.
    vc <- lavaan::lavInspect(mg_metric, "vcov")
    pt <- lavaan::parTable(mg_metric)
    common_rows <- pt[pt$op == "=~" & pt$free > 0, ]
    se_common <- sqrt(diag(vc))[unique(common_rows$free)][seq_len(2)]
    expect_equal(unname(metric$result$common$final_se), unname(se_common),
        tolerance = 1e-4)
})
