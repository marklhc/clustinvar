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

test_that("cluster_invariance metric and scalar match multigroup lavaan", {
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

    metric <- cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = "loadings", marker = "y1", max_steps = 10)
    scalar <- cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = c("loadings", "intercepts"), marker = "y1",
        max_steps = 10)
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

test_that("cluster_invariance moment input matches raw-data results", {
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
    split_dat <- split(dat, dat$country)
    # Unbiased covariances, as required by the moment interface.
    covs <- lapply(split_dat, function(d) cov(d[, -1]))
    means <- lapply(split_dat, function(d) colMeans(d[, -1]))
    sizes <- vapply(split_dat, nrow, numeric(1))

    moment_metric <- cluster_invariance(model = model, sample.cov = covs,
        sample.mean = means, sample.nobs = sizes,
        cluster.equal = "loadings", marker = "y1", max_steps = 10)
    raw_metric <- cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = "loadings", marker = "y1", max_steps = 10)
    raw_scalar <- cluster_invariance(dat, cluster = "country", model = model,
        cluster.equal = c("loadings", "intercepts"), marker = "y1",
        max_steps = 10)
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
    expect_equal(metric$result$profile$likelihood_ratio$statistic,
        unname(lavaan::fitMeasures(mg("loadings"), "chisq")) - config_chisq,
        tolerance = 1e-4)
    # Common loading SEs match the multigroup common-loading estimates.
    mg_metric <- mg("loadings")
    vc <- lavaan::lavInspect(mg_metric, "vcov")
    pt <- lavaan::parTable(mg_metric)
    common_rows <- pt[pt$op == "=~" & pt$free > 0, ]
    se_common <- sqrt(diag(vc))[unique(common_rows$free)][seq_len(2)]
    expect_equal(unname(metric$result$common$final_se), unname(se_common),
        tolerance = 1e-4)
})
