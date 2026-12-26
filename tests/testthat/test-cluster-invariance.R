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

test_that("fresh ML configural fits retain requested local measures and pooling inputs", {
    dat <- invariance_profile_data()
    dat$y4 <- rowMeans(dat[c("y1", "y2", "y3")]) + rnorm(nrow(dat))
    model <- "f =~ y1 + y2 + y3 + y4"
    measures <- c("cfi", "tli", "srmr")
    baseline <- c("baseline.chisq", "baseline.df")
    base <- cluster_invariance(dat, "country", model, return_lavaan = FALSE)$configural
    raw <- cluster_invariance(dat, "country", model,
        fit_measures = c(toupper(measures), "cfi", "Srmr"), return_lavaan = FALSE)$configural
    expect_false(any(c(measures, baseline) %in% names(base)))
    expect_identical(as.data.frame(raw)[names(base)], as.data.frame(base)[names(base)])
    expect_identical(anyDuplicated(attr(raw, "fit_measures")), 0L)
    expect_null(attr(raw, "lavaan_fits"))
    expect_true(all(is.finite(as.matrix(as.data.frame(raw)[c(measures, baseline)]))))

    groups <- split(dat[paste0("y", 1:4)], dat$country)
    args <- list(model = model, sample.cov = lapply(groups, stats::cov),
        sample.mean = lapply(groups, colMeans), sample.nobs = vapply(groups, nrow, integer(1)),
        fit_measures = measures, return_lavaan = FALSE)
    moments <- do.call(cluster_invariance, args)$configural
    reference <- do.call(cluster_fit, args)
    expect_null(attr(moments, "lavaan_fits"))
    expect_true("rmsea" %in% names(moments))
    for (nm in c(measures, baseline)) {
        expect_equal(moments[[nm]], reference[[nm]])
        expect_equal(raw[[nm]], moments[[nm]], tolerance = 1e-8)
    }
    pool <- function(cfg, use_swain) as.data.frame(pool_cluster_chisq(
        filter_clusters(cfg, verbose = FALSE), fit_indices = c("cfi", "tli", "srmr.rms"),
        use_swain = use_swain))
    for (use_swain in c(FALSE, TRUE)) {
        expected <- pool(reference, use_swain)
        expect_true(all(is.finite(as.matrix(expected[c("cfi", "tli", "srmr.rms")]))))
        expect_equal(pool(moments, use_swain), expected)
        expect_equal(pool(raw, use_swain), expected, tolerance = 1e-8)
    }
    expect_identical(cluster_invariance(raw, fit_measures = measures)$configural, raw)
    projected <- raw[, setdiff(names(raw), baseline), drop = FALSE]
    reused <- cluster_invariance(projected, fit_measures = "CFI")$configural
    expect_identical(reused, projected)
    expect_error(pool_cluster_chisq(reused, use_swain = FALSE, fit_indices = "cfi"),
                 "baseline statistics are missing")
    expect_error(cluster_invariance(base, fit_measures = "cfi"),
                 "Stored configural fits do not contain.*cfi")
    expect_error(cluster_invariance(dat, "country", model, fit_measures = "srmr.rms"),
                 "srmr.rms.*pooled index")
    expect_error(cluster_invariance(dat, "country", model, fit_measures = "rmsea.robust"),
                 "require a robust estimator")
    alias <- cluster_invariance(dat, "country", model, fit_measures = "nnfi")$configural
    expect_equal(alias$nnfi, raw$tli)
    expect_equal(alias$baseline.chisq, raw$baseline.chisq)
    pnfi <- cluster_invariance(dat, "country", model, fit_measures = "pnfi")$configural
    expect_true(all(is.finite(pnfi$pnfi)))
    expect_equal(pnfi$baseline.chisq, raw$baseline.chisq)
    expect_equal(pnfi$baseline.df, raw$baseline.df)
    args$fit_measures <- "cfi.scaled"
    expect_error(do.call(cluster_invariance, args), "moment input supports ordinary ML only")
    args$estimator <- "MLM"
    expect_error(do.call(cluster_invariance, args), "Robust estimators require raw data")
})

test_that("configural measure names cannot create a spurious correction column", {
    dat <- invariance_profile_data()
    dat$y4 <- rowMeans(dat[c("y1", "y2", "y3")]) + rnorm(nrow(dat))
    model <- "f =~ y1 + y2 + y3 + y4"
    fit <- function(measures) cluster_invariance(dat, "country", model,
        fit_measures = measures, small_sample_correction = "none",
        return_lavaan = FALSE)$configural
    expect_error(fit("chisq-swain"), "Invalid.*fit_measures.*chisq-swain")
    cfg <- fit(c("chisq_swain", "SRMR"))
    expect_true("chisq_swain" %in% names(cfg))
    expect_false("chisq.swain" %in% names(cfg))
    stored <- unserialize(serialize(cfg, NULL))
    reused <- cluster_invariance(stored, fit_measures = c("CHISQ_SWAIN", "srmr"))$configural
    expect_identical(reused, stored)
    pooled <- pool_cluster_chisq(reused, use_swain = TRUE, fit_indices = "srmr.rms")
    expect_identical(attr(pooled, "chisq_source"), "chisq")
    expect_match(attr(pooled, "swain_fallback_note"), "pooled the uncorrected statistic")
    expect_equal(pooled$chisq, sum(cfg$chisq))
})

test_that("configural extraction errors leave other optional measures available for pooling", {
    dat <- invariance_profile_data()
    dat$y4 <- rowMeans(dat[c("y1", "y2", "y3")]) + rnorm(nrow(dat))
    model <- "f =~ y1 + y2 + y3 + y4"
    extract <- .extract_lavaan_fit_measures
    local_mocked_bindings(.extract_lavaan_fit_measures = function(fit, measures, ...) {
        if ("failed.measure" %in% measures) stop("simulated optional extraction failure")
        extract(fit, measures, ...)
    })
    fit <- function(measures) cluster_invariance(dat, "country", model,
        fit_measures = measures, small_sample_correction = "none",
        return_lavaan = FALSE)$configural
    reference <- fit(c("srmr", "cfi"))
    recovered <- fit(c("srmr", "failed.measure", "cfi"))
    expect_true(all(is.na(recovered$failed.measure)))
    expect_true(all(recovered$note == "Unavailable lavaan fit measures: failed.measure"))
    expect_true(all(recovered$admissible))
    for (measure in c("chisq", "srmr", "cfi", "baseline.chisq", "baseline.df")) {
        expect_equal(recovered[[measure]], reference[[measure]])
    }
    pool <- function(cfg) pool_cluster_chisq(filter_clusters(cfg, verbose = FALSE),
        use_swain = FALSE, fit_indices = c("srmr.rms", "cfi"))
    pooled <- pool(recovered)
    expect_true(all(is.finite(c(pooled$srmr.rms, pooled$cfi))))
    expect_equal(pooled, pool(reference))
})

test_that("configural diagnostics distinguish omitted indices from named NAs", {
    dat <- invariance_profile_data()
    model <- "f =~ y1 + y2 + y3"
    extract <- .extract_lavaan_fit_measures
    requested <- c("omitted.measure", "na.measure")
    local_mocked_bindings(.extract_lavaan_fit_measures = function(fit, measures, ...) {
        values <- extract(fit, setdiff(measures, requested), ...)
        if ("na.measure" %in% measures) values <- c(values, na.measure = NA_real_)
        values
    })
    cfg <- cluster_invariance(dat, "country", model,
        fit_measures = requested, return_lavaan = FALSE)$configural
    expect_true(all(is.na(cfg$omitted.measure)))
    expect_true(all(is.na(cfg$na.measure)))
    expect_true(all(cfg$note == "Unavailable lavaan fit measures: omitted.measure"))
    expect_true(all(cfg$admissible))
    expect_identical(cluster_invariance(cfg, fit_measures = requested)$configural, cfg)
})

test_that("raw and moment configural fits pool Yuan 2005 CFI and TLI alike", {
    dat <- lavaan::HolzingerSwineford1939
    model <- "visual =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed =~ x7 + x8 + x9"
    opts <- list(model = model, fit_measures = "cfi", return_lavaan = FALSE,
                 small_sample_correction = "yuan2005")
    raw <- do.call(cluster_invariance, c(list(data = dat, cluster = "school"), opts))$configural
    groups <- split(dat[paste0("x", 1:9)], dat$school)
    moments <- do.call(cluster_invariance, c(list(sample.cov = lapply(groups, stats::cov),
        sample.mean = lapply(groups, colMeans), sample.nobs = vapply(groups, nrow, integer(1))),
        opts))$configural
    indices <- c("cfi.yuan2005", "tli.yuan2005")
    pool <- function(cfg) {
        pooled <- pool_cluster_chisq(filter_clusters(cfg, verbose = FALSE),
            use_swain = FALSE, chisq_col = "chisq.yuan2005", fit_indices = indices)
        unlist(pooled[indices], use.names = TRUE)
    }
    raw_indices <- pool(raw)
    expect_true(all(is.finite(raw_indices)))
    expect_equal(raw_indices, pool(moments), tolerance = 1e-8)
})

test_that("fresh configural Yuan 2005 matches Wishart moment fits and retained sample sizes", {
    dat <- invariance_profile_data()
    dat$y4 <- rowMeans(dat[c("y1", "y2", "y3")]) + rnorm(nrow(dat))
    dat$y4[1L] <- NA_real_
    model <- "f =~ y1 + y2 + y3 + y4"
    fit <- function(model, ...) cluster_invariance(dat, "country", model,
        clusters = c("c3", "c1"), return_lavaan = FALSE, ...)$configural
    raw <- fit(model, small_sample_correction = "yuan2005")
    plain <- fit(model, small_sample_correction = "none")
    base <- c("chisq", "df", "pvalue", "rmsea", "admissible", "admissibility_note")
    expect_equal(as.data.frame(raw)[base], as.data.frame(plain)[base])
    expect_identical(raw$cluster, c("c1", "c3"))
    expect_equal(raw$n_j, c(59, 100))
    expect_null(attr(raw, "lavaan_fits"))
    expect_false(any(endsWith(names(raw), ".swain")))
    expect_equal(raw$c.yuan2005, 1 - 17 / (6 * (raw$n_j - 1)))
    expect_equal(raw$chisq.yuan2005, raw$chisq * raw$c.yuan2005)
    expect_equal(raw$pvalue.yuan2005.adj, stats::p.adjust(raw$pvalue.yuan2005, "BH"))

    groups <- split(dat[stats::complete.cases(dat), -1L], dat$country[stats::complete.cases(dat)])
    args <- list(model = model, sample.cov = lapply(groups, stats::cov),
        sample.mean = lapply(groups, colMeans),
        sample.nobs = vapply(groups, nrow, integer(1)),
        return_lavaan = FALSE, small_sample_correction = "yuan2005")
    moments <- do.call(cluster_invariance, c(args, list(clusters = raw$cluster)))$configural
    for (nm in c("sample.cov", "sample.mean", "sample.nobs")) {
        args[[nm]] <- args[[nm]][raw$cluster]
    }
    reference <- do.call(cluster_fit, args)
    for (nm in c("chisq.yuan2005", "c.yuan2005", "pvalue.yuan2005", "pvalue.yuan2005.adj", "rmsea.yuan2005")) {
        expect_equal(raw[[nm]], moments[[nm]], tolerance = 1e-8)
        expect_equal(moments[[nm]], reference[[nm]])
    }
    pooled <- pool_cluster_chisq(raw, chisq_col = "chisq.yuan2005", use_swain = FALSE)
    expect_equal(pooled$chisq.yuan2005, sum(raw$chisq.yuan2005))

    restricted <- fit(paste(model, "y1 ~ 0*1", sep = "\n"),
        small_sample_correction = "yuan2005")
    expect_true(all(is.na(restricted$chisq.yuan2005)))
    expect_match(restricted$note, "restrictions on the observed means", all = TRUE)
})

test_that("stored configural Yuan 2005 reuse preserves adjusted columns and keyed records", {
    dat <- invariance_profile_data()
    dat$y4 <- rowMeans(dat[c("y1", "y2", "y3")]) + rnorm(nrow(dat))
    model <- "f =~ y1 + y2 + y3 + y4"
    fresh <- cluster_invariance(dat, "country", model, return_lavaan = FALSE,
        small_sample_correction = "yuan2005")
    expect_null(fresh$configural_test)
    cols <- setdiff(names(fresh$configural), "cluster")
    projected <- unserialize(serialize(fresh$configural[3:1, cols, drop = FALSE], NULL))
    reused <- cluster_invariance(projected, clusters = c("c1", "c3"), adjust = NULL,
        small_sample_correction = "yuan2005")
    expect_identical(.pool_cluster_ids(reused$configural), c("c3", "c1"))
    expect_identical(names(attr(reused$configural, "yuan2005_info")), c("c3", "c1"))
    expect_identical(reused$configural$pvalue.yuan2005.adj, fresh$configural$pvalue.yuan2005.adj[c(3, 1)])
    for (opts in list(list(), list(small_sample_correction = "none"))) {
        expect_identical(do.call(cluster_invariance, c(list(projected), opts))$configural, projected)
    }
    no_record <- projected
    attr(no_record, "yuan2005_info") <- NULL
    expect_error(cluster_invariance(no_record, small_sample_correction = "yuan2005"),
        "Yuan 2005 columns and records")
    expect_error(cluster_invariance(projected[, setdiff(cols, "chisq.yuan2005"), drop = FALSE],
        small_sample_correction = "yuan2005"), "Yuan 2005 columns and records")

    dat$y4[1L] <- NA_real_
    fiml <- cluster_fit(dat, "country", model, likelihood = "normal", missing = "ml",
        small_sample_correction = "yuan2005", warn = FALSE)
    expect_identical(cluster_invariance(fiml, small_sample_correction = "yuan2005")$configural, fiml)
    expect_error(cluster_invariance(fiml, small_sample_correction = "yuan"),
        "Yuan 2015 columns and records")
    expect_identical(vapply(.yuan2005_records(fiml), `[[`, character(1), "mode"),
        c("incomplete_fiml_sensitivity", "complete_fiml", "complete_fiml"))
})

test_that("the configural Yuan 2015 selector preserves defaults and inference boundaries", {
    dat <- invariance_profile_data()
    fit <- function(...) suppressWarnings(cluster_invariance(dat, "country", "f =~ y1 + y2 + y3", ...))
    expect_true("chisq.swain" %in% names(fit()$configural))
    expect_false("chisq.swain" %in% names(fit(small_sample_correction = "none")$configural))
    expect_error(fit(small_sample_correction = "yuan2005", swain_correction = TRUE),
        "Conflicting.*swain_correction")
    expect_error(fit(small_sample_correction = "y"), "small_sample_correction.*must be")
    expect_error(fit(small_sample_correction = "yuan2005", likelihood = "normal"), "wishart")
    expect_error(fit(small_sample_correction = "yuan2005", estimator = "MLR"), "ordinary ML")
    robust <- fit(estimator = "MLR")
    expect_false("chisq.scaled.swain" %in% names(robust$configural))
    robust_swain <- fit(estimator = "MLR", small_sample_correction = "swain")
    expect_true("chisq.scaled.swain" %in% names(robust_swain$configural))
    expect_identical(robust$configural_test, robust_swain$configural_test)
    robust_yuan2015 <- fit(estimator = "MLR", small_sample_correction = "yuan")
    expect_identical(robust$configural_test, robust_yuan2015$configural_test)
    expect_true("chisq.scaled.yuan2015" %in% names(robust_yuan2015$configural))
    expect_identical(cluster_invariance(robust_yuan2015$configural,
        small_sample_correction = "yuan2015")$configural, robust_yuan2015$configural)
    expect_error(cluster_invariance(robust$configural, small_sample_correction = "swain"),
        "do not contain `chisq.scaled.swain`")

    cfg <- fit(small_sample_correction = "yuan")
    plain_cfg <- fit(small_sample_correction = "none")
    expect_true(all(is.na(cfg$configural$chisq.yuan2015)))
    expect_true(all(is.na(cfg$configural$c.yuan2015)))
    expect_null(cfg$configural_test)
    equal <- list("loadings", c("loadings", "intercepts"))
    profiles <- lapply(equal, function(z) fit(cluster.equal = z, marker = "y1",
        small_sample_correction = "yuan"))
    plain <- lapply(equal, function(z) fit(cluster.equal = z, marker = "y1",
        small_sample_correction = "none"))
    for (i in seq_along(equal)) {
        expect_true("chisq.yuan2015" %in% names(profiles[[i]]$configural))
        expect_identical(profiles[[i]]$result$md, plain[[i]]$result$md)
        expect_false(is.null(profiles[[i]]$result$profile$likelihood_ratio))
        expect_identical(profiles[[i]]$result$profile$likelihood_ratio,
            plain[[i]]$result$profile$likelihood_ratio)
        md_fit <- function(x) cluster_invariance(x$configural, cluster.equal = equal[[i]],
            marker = "y1", method = "md")$result$md
        expect_identical(md_fit(cfg), md_fit(plain_cfg))
    }
    expect_identical(stats::anova(cfg, profiles[[1L]], profiles[[2L]]),
        stats::anova(plain_cfg, plain[[1L]], plain[[2L]]))

    restricted <- cluster_invariance(dat, "country", "f =~ y1 + 0.9*y2 + y3")
    expect_identical(cluster_lrt(restricted$configural, cfg$configural),
        cluster_lrt(restricted$configural, plain_cfg$configural))
})

test_that("standalone estimators expose only stored Yuan 2005 diagnostics for selected rows", {
    dat <- invariance_profile_data()
    dat$y4 <- rowMeans(dat[c("y1", "y2", "y3")]) + rnorm(nrow(dat))
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, "country", model,
        small_sample_correction = "yuan2005")$configural
    stored <- cfg[3:1, setdiff(names(cfg), "cluster"), drop = FALSE]
    records <- attr(stored, "yuan2005_info")
    attr(stored, "yuan2005_info") <- records[c("c3", "c1")]
    selected <- .select_cluster_rows(stored, c("c1", "c3"))
    expected <- selected
    attr(expected, "lavaan_fits") <- NULL
    expect_true(all(is.finite(expected$pvalue.yuan2005.adj)))

    for (estimator in list(cluster_metric, cluster_scalar)) {
        for (method in c("md", "profile")) {
            plain <- estimator(stored, "y1", method = method, clusters = c("c1", "c3"))
            got <- estimator(stored, "y1", method = method, clusters = c("c1", "c3"),
                configural_diagnostics = "yuan2005")
            expect_false("configural_yuan2005" %in% names(plain$diagnostics))
            diagnostic <- got$diagnostics$configural_yuan2005
            expect_identical(diagnostic, expected)
            expect_identical(.pool_cluster_ids(diagnostic), c("c3", "c1"))
            expect_identical(diagnostic$pvalue.yuan2005.adj, cfg$pvalue.yuan2005.adj[c(3, 1)])
            expect_null(attr(diagnostic, "lavaan_fits"))
            expect_false(is.null(attr(stored, "lavaan_fits")))
            expect_true(is.finite(got$md$Q))
            expect_identical(got$md, plain$md)
            expect_identical(got$common, plain$common)
            expect_identical(got$profile$status, plain$profile$status)
            if (method == "profile") {
                expect_false(is.null(got$profile$likelihood_ratio))
                expect_identical(got$profile$likelihood_ratio, plain$profile$likelihood_ratio)
            }
        }
        expect_error(estimator(stored, "y1", method = "md", configural_diagnostics = "yuan"),
            'Yuan 2015.*use `configural_diagnostics = "yuan2005"`')
        expect_error(estimator(cfg, "y1", configural_diagnostics = "y"),
            'configural_diagnostics.*must be NULL, "yuan", "yuan2015", or "yuan2005"')
    }
})

test_that("Yuan 2015 standalone diagnostics do not alter robust MD", {
    dat <- invariance_profile_data()
    dat$y4 <- rowMeans(dat[c("y1", "y2", "y3")]) +
        withr::with_seed(409, stats::rnorm(nrow(dat)))
    fit <- function(correction, equal = "none") suppressWarnings(cluster_invariance(
        dat, "country", "f =~ y1+y2+y3+y4", estimator = "MLR",
        cluster.equal = equal, marker = "y1", method = "md",
        small_sample_correction = correction))
    corrected <- fit("yuan2015", "loadings")
    uncorrected <- fit("none", "loadings")
    cfg <- corrected$configural
    expect_true(all(cfg$df.scaled > 0 & is.finite(cfg$chisq.scaled.yuan2015)))
    expect_true(any(abs(cfg$chisq.scaled - cfg$chisq.scaled.yuan2015) > 1e-6))
    expect_identical(corrected$configural_test, uncorrected$configural_test)
    expect_identical(corrected$result$md, uncorrected$result$md)
    for (estimator in list(cluster_metric, cluster_scalar)) {
        base <- estimator(cfg, "y1", method = "md")
        got <- estimator(cfg, "y1", method = "md", configural_diagnostics = "yuan2015")
        expect_identical(got$md, base$md)
        alias <- estimator(cfg, "y1", method = "md", configural_diagnostics = "yuan")
        expect_identical(alias$diagnostics, got$diagnostics)
        expect_identical(alias$md, got$md)
        expect_identical(got$diagnostics$configural_yuan2015$chisq.scaled.yuan2015,
                         cfg$chisq.scaled.yuan2015)
        expect_null(attr(got$diagnostics$configural_yuan2015, "lavaan_fits"))
    }
})

test_that("standalone Yuan 2005 diagnostics require public ordinary-ML Yuan 2005 output", {
    dat <- invariance_profile_data()
    model <- "f =~ y1 + y2 + y3"
    swain <- cluster_invariance(dat, "country", model)$configural
    robust <- cluster_invariance(dat, "country", model, estimator = "MLR")$configural
    yuan2005 <- cluster_invariance(dat, "country", model,
        small_sample_correction = "yuan2005")$configural
    for (estimator in list(cluster_metric, cluster_scalar)) {
        expect_error(estimator(swain, "y1", method = "md", configural_diagnostics = "yuan2005"),
            "Yuan 2005 columns and records")
        expect_error(estimator(robust, "y1", method = "md", configural_diagnostics = "yuan2005"),
            "ordinary ML.*stored scaled lavaan tests")
        diagnostic <- estimator(yuan2005, "y1", method = "md",
            configural_diagnostics = "yuan2005")$diagnostics$configural_yuan2005
        expect_equal(diagnostic$chisq.yuan2005, rep(0, nrow(yuan2005)))
        expect_true(all(is.na(diagnostic$pvalue.yuan2005)))
    }
})

test_that("unsupported invariance options are identified without forcing dots", {
    expect_error(cluster_invariance(group.equal = stop("forced"), missing = stop("forced")),
                 "Unknown arguments: `group.equal`, `missing`.*Use `cluster_equal`")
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
        cluster.equal = "loadings", method = "md"), "marker")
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
