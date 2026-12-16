yuan2017_hs_model <- "
    visual  =~ x1 + x2 + x3
    textual =~ x4 + x5 + x6
    speed   =~ x7 + x8 + x9
"

yuan2017_sb_cluster_fit <- function(data, correction = "yuan2017", ...) {
    cluster_fit(data, "school", yuan2017_hs_model, test = "fiml.sb",
                small_sample_correction = correction, ...)
}

test_that("default SB-FIML options match explicit structured expected information", {
    data <- lavaan::HolzingerSwineford1939
    default <- yuan2017_sb_cluster_fit(data)
    explicit <- yuan2017_sb_cluster_fit(data, information = "expected",
                                      h1.information = "structured")
    for (column in names(.yuan2017_fiml_columns)) {
        expect_true(all(is.finite(default[[column]])))
        expect_equal(default[[column]], explicit[[column]])
    }
})

test_that("complete-data SB-FIML e20 reproduces same-case Wishart MLM", {
    data <- lavaan::HolzingerSwineford1939
    fiml <- yuan2017_sb_cluster_fit(data, return_lavaan = TRUE)
    wishart <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
        likelihood = "wishart", test = "satorra.bentler", information = "expected",
        h1.information = "structured", small_sample_correction = "yuan2017")
    expect_identical(fiml$cluster, wishart$cluster)
    expect_equal(fiml$n_j, wishart$n_j)
    expect_equal(fiml$df, wishart$df.scaled)
    # Distinct H0 optimizations are not bit-for-bit identical. Compare the
    # worst cluster-wise relative difference, not the mean scaling error.
    expect_lt(max(abs(fiml$chisq.sb.fiml.yuan2017 / wishart$chisq.scaled.yuan2017 - 1)),
              1e-6)
    records <- attr(fiml, "yuan2017_records")
    reference <- attr(wishart, "yuan2017_records")
    fits <- cluster_lavaan_fits(fiml)
    for (i in seq_len(nrow(fiml))) {
        sb <- .fiml_sb_fit(fits[[i]], swain_correction = FALSE, spectrum = TRUE)
        spectrum <- attr(sb, "spectrum")
        expect_equal(sum(spectrum$eigenvalues), sb$trace.u.omega, tolerance = 1e-10)
        expect_equal(spectrum$t1, fiml$df[i] * fiml$c.sb.fiml[i], tolerance = 1e-10)
        rec <- records[[i]]
        expect_equal(rec$t1 * rec$spectrum_calibration, reference[[i]]$t1, tolerance = 1e-6)
        expect_equal(rec$t2 * rec$spectrum_calibration^2, reference[[i]]$t2, tolerance = 2e-6)
        expect_equal(rec$e20_multiplier, (rec$n - rec$dot) / rec$n)
        expect_equal(rec$factor, rec$e20_multiplier / rec$spectrum_calibration)
        attr(sb, "spectrum") <- NULL
        expect_identical(sb, fiml_sb(fits[[i]], swain_correction = FALSE))
    }
    expect_equal(fiml$chisq.sb.fiml.yuan2017, fiml$c.sb.fiml.yuan2017 * fiml$chisq.sb.fiml)
    expect_equal(fiml$pvalue.sb.fiml.yuan2017,
                 pchisq(fiml$chisq.sb.fiml.yuan2017, fiml$df, lower.tail = FALSE))
    expect_true("pvalue.sb.fiml.adj" %in% names(fiml))
    expect_true("pvalue.sb.fiml.yuan2017.adj" %in% names(fiml))
    expect_equal(fiml$pvalue.sb.fiml.yuan2017.adj,
                 p.adjust(fiml$pvalue.sb.fiml.yuan2017, "BH"))
    expect_output(print(fiml), "complete-data extension")
    expect_identical(attr(unserialize(serialize(fiml, NULL))[2:1, "df", drop = FALSE],
                          "yuan2017_records"), records[2:1])
    for (measure in names(.yuan2017_fiml_columns)) {
        expect_error(pool_cluster_chisq(fiml, chisq_col = measure), "cannot be pooled")
        expect_error(pool_cluster_chisq(fiml, fit_indices = measure), "cannot be pooled")
    }
    expect_equal(summarize_cluster_fit(fiml, "chisq.sb.fiml.yuan2017")$n_used, 2)
})

test_that("SB-FIML e20 preserves the base fit and never falls back on incomplete cases", {
    data <- lavaan::HolzingerSwineford1939
    data$x1[data$school == "Pasteur"][1L] <- NA_real_
    fit <- yuan2017_sb_cluster_fit(data)
    base <- yuan2017_sb_cluster_fit(data, "none")
    added <- c(names(.yuan2017_fiml_columns), "pvalue.sb.fiml.yuan2017.adj")
    expect_identical(sort(setdiff(names(fit), added)), sort(names(base)))
    for (column in setdiff(names(base), "note")) {
        expect_identical(fit[[column]], base[[column]], info = column)
    }
    incomplete <- which(fit$cluster == "Pasteur")
    complete <- which(fit$cluster == "Grant-White")
    expect_true(fit$admissible[incomplete] && is.finite(fit$chisq.sb.fiml[incomplete]))
    for (column in names(.yuan2017_fiml_columns)) {
        expect_true(is.na(fit[[column]][incomplete]))
        expect_true(is.finite(fit[[column]][complete]))
    }
    expect_match(fit$note[incomplete], "requires complete retained observations")
    expect_identical(filter_clusters(fit, p_cutoff = 0, verbose = FALSE)$cluster,
                     fit$cluster[complete])
    cutoff <- mean(c(fit$pvalue.sb.fiml[complete], fit$pvalue.sb.fiml.yuan2017[complete]))
    expect_identical(filter_clusters(fit, p_cutoff = cutoff, verbose = FALSE)$cluster,
                     fit$cluster[complete])
    expect_equal(nrow(filter_clusters(base, p_cutoff = cutoff, verbose = FALSE)), 0)
    expect_identical(pool_cluster_chisq(fit, use_swain = FALSE),
                     pool_cluster_chisq(base, use_swain = FALSE))
})

test_that("SB-FIML e20 validates explicit measure requests and fit eligibility", {
    data <- lavaan::HolzingerSwineford1939
    selected <- yuan2017_sb_cluster_fit(data, fit_measures = names(.yuan2017_fiml_columns))
    expect_true(all(names(.yuan2017_fiml_columns) %in% names(selected)))
    expect_false("chisq.scaled" %in% names(selected))
    adjusted <- yuan2017_sb_cluster_fit(data, fit_measures = "pvalue.sb.fiml.yuan2017.adj")
    expect_true("pvalue.sb.fiml.yuan2017.adj" %in% names(adjusted))
    expect_equal(adjusted$pvalue.sb.fiml.yuan2017.adj,
                 p.adjust(adjusted$pvalue.sb.fiml.yuan2017, "BH"))
    for (index in c(names(.yuan2017_index_columns), "rmsea.sb.fiml.yuan2017")) {
        expect_error(yuan2017_sb_cluster_fit(data, fit_measures = index),
                     "indices are not yet supported for SB-FIML")
    }
    expect_error(yuan2017_sb_cluster_fit(data, fit_measures = "chisq.scaled.yuan2017"),
                 "Wishart Yuan 2017 measure names")
    expect_error(cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
        fit_measures = "chisq.sb.fiml.yuan2017", small_sample_correction = "yuan2017"),
        "require `test")
    expect_error(yuan2017_sb_cluster_fit(data, constraint = "loadings"), "independent configural")
    expect_error(yuan2017_sb_cluster_fit(data, sampling.weights = "ageyr"), "weights")
    bounded <- suppressWarnings(yuan2017_sb_cluster_fit(data, bounds = "pos.var"))
    expect_true(all(is.na(bounded$chisq.sb.fiml.yuan2017)))
    expect_true(all(grepl("bounded", bounded$note)))
    opts <- cluster_fit(data, "school", yuan2017_hs_model, test = "fiml.sb",
        information = "observed", small_sample_correction = "yuan2017")
    expect_true(all(is.finite(opts$chisq.sb.fiml) & is.finite(opts$chisq.sb.fiml.yuan2017)))
    nacov <- suppressWarnings(yuan2017_sb_cluster_fit(data, NACOV = diag(54L)))
    expect_true(all(is.finite(nacov$chisq.sb.fiml) & is.na(nacov$chisq.sb.fiml.yuan2017)))
    expect_true(all(grepl("custom NACOV", nacov$note)))
})

test_that("SB-FIML e20 uses each local fitted-reference SB record only once", {
    skip_if(packageVersion("lavaan") < "0.7-4",
            "lavaan 0.7-3 cannot refit a no-cluster reference as one retained cohort")
    data <- lavaan::HolzingerSwineford1939
    data <- subset(data, school == "Pasteur")
    ref <- lavaan::cfa(yuan2017_hs_model, data, missing = "ml",
                       information = "expected", h1.information = "structured")
    expected <- yuan2017_sb_cluster_fit(data, adjust = "none")
    original <- .fiml_sb_trace
    calls <- 0L
    local_mocked_bindings(.fiml_sb_trace = function(...) {
        calls <<- calls + 1L
        original(...)
    })
    fit <- cluster_fit(ref, test = "fiml.sb", small_sample_correction = "yuan2017",
                       adjust = "none")
    expect_identical(calls, 1L)
    expect_equal(fit$chisq.sb.fiml.yuan2017, expected$chisq.sb.fiml.yuan2017,
                 tolerance = 1e-6)
})

test_that("the e20 formula matches the authors' Holz26 reference calculation", {
    # Reference scalars from the authors' R output, rounded as published.
    e20 <- .yuan2017_e20(n = 145, p = 26, df = 289, rank = 144,
                        t1 = 286.0529, t2 = 1167.64, m_skew = 1.089610,
                        m_kurt = 1.014002, base_statistic = 447.09577)
    expect_equal(e20$dot, 13.753945, tolerance = 1e-5)
    expect_equal(e20$statistic, 407.4969, tolerance = 1e-6)
    expect_equal(e20$p_value / 5.215211e-6, 1, tolerance = 2e-5)
    expect_error(.yuan2017_e20(n = 145, p = 26, df = 289, rank = 289,
                              t1 = 286.0529, t2 = 1167.64, m_skew = 1.089610,
                              m_kurt = 1.014002, base_statistic = 447.09577),
                 "invalid e20 inputs")
    expect_error(.yuan2017_e20(n = 10, p = 2, df = 2, rank = 2, t1 = 0.2,
                              t2 = 0.02, m_skew = 1, m_kurt = 1,
                              base_statistic = 1, eigenvalues = c(0.1, 0.1)),
                 "positive dispersion")
    expect_true(is.finite(.yuan2017_e20(n = 10, p = 2, df = 2, rank = 2,
                                     t1 = 0.2, t2 = 0.02, m_skew = 1,
                                     m_kurt = 1, base_statistic = 1,
                                     eigenvalues = c(0.1, 0.2))$statistic))
})

test_that("relative Mardia predictors agree with dense cross-distances", {
    raw <- cbind(c(-1, 0, 1, 2, 6), c(4, 1, 2, 0, 3))
    centered <- scale(raw, scale = FALSE)
    n <- nrow(raw)
    p <- ncol(raw)
    sample_cov <- crossprod(centered) / n
    whitened <- centered %*% backsolve(chol(sample_cov), diag(p))
    distances <- centered %*% solve(sample_cov) %*% t(centered)
    expect_equal(.yuan2017_mardia(whitened),
                 c(skew = sum(distances^3) / (n * p * (p + 1) * (p + 2)),
                   kurt = sum(diag(distances)^2) / (n * p * (p + 2))))
})

test_that("Yuan 2017 Table 2(a) boundaries are inclusive", {
    expect_identical(.yuan2017_extrapolation(100, 20), "")
    expect_identical(.yuan2017_extrapolation(40, 20), "")
    expect_identical(.yuan2017_extrapolation(800, 20), "")
    # Interpolated lower boundary between 16 and 20 indicators.
    expect_identical(.yuan2017_extrapolation(35, 18), "")
    for (sample in list(c(39, 20), c(801, 20), c(34, 18), c(100, 5))) {
        expect_match(.yuan2017_extrapolation(sample[1L], sample[2L]),
                     "outside the Table 2 calibration ranges")
    }
})

test_that("cluster_fit uses its Wishart default and skips saturated models", {
    data <- lavaan::HolzingerSwineford1939
    fit <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
                      small_sample_correction = "yuan2017", adjust = "none")
    expect_true(all(is.finite(fit$chisq.scaled.yuan2017)))
    expect_false("pvalue.scaled.yuan2017.adj" %in% names(fit))

    saturated <- cluster_fit(data, "school", "visual =~ x1 + x2 + x3",
                           estimator = "MLM", likelihood = "wishart",
                           small_sample_correction = "yuan2017")
    expect_true(all(saturated$df.scaled == 0))
    expect_true(all(saturated$admissible))
    expect_true(all(is.na(saturated$chisq.scaled.yuan2017)))
    expect_true(all(is.na(saturated$c.yuan2017)))
})

test_that("mixed Yuan 2017 records keep base results and report only eligible rows", {
    results <- data.frame(cluster = c("a", "b"), n_j = c(145, 145),
                          chisq.scaled = c(50, 60), df.scaled = c(24, 24),
                          note = c("", ""))
    records <- list(
        list(issue = "", n = 145, df = 24, base_statistic = 50,
             statistic = 45, p_value = 0.005, factor = 0.9, extrapolation = ""),
        list(issue = "requires a converged, structurally admissible fit")
    )
    processed <- clustinvar:::.apply_yuan2017(results, records)
    expect_equal(processed$chisq.scaled.yuan2017, c(45, NA))
    expect_equal(processed$pvalue.scaled.yuan2017, c(0.005, NA))
    expect_equal(processed$c.yuan2017, c(0.9, NA))
    expect_match(processed$note[2], "Yuan 2017 unavailable")
    expect_equal(processed$note[1], "")
    expect_identical(names(attr(processed, "yuan2017_records")), c("a", "b"))

    records[[1L]]$base_statistic <- 51
    mismatched <- .apply_yuan2017(results, records)
    expect_identical(mismatched$chisq.scaled, results$chisq.scaled)
    expect_true(is.na(mismatched$chisq.scaled.yuan2017[1L]))
    expect_match(mismatched$note[1L],
                 "the extracted statistic does not match the verified Satorra-Bentler test",
                 fixed = TRUE)
})

test_that("Yuan 2017 matches a dense U Gamma and Holz26 Test_20 reference", {
    data <- lavaan::HolzingerSwineford1939
    data <- data[data$school == "Pasteur", ]
    fit <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM", likelihood = "wishart",
                       small_sample_correction = "yuan2017", return_lavaan = TRUE)
    lav <- cluster_lavaan_fits(fit)[[1L]]
    record <- attr(fit, "yuan2017_records")[["Pasteur"]]
    x <- lavaan::lavInspect(lav, "data")[, paste0("x", 1:9)]
    n <- nrow(x)
    p <- ncol(x)
    centered <- scale(x, scale = FALSE)
    lower <- lower.tri(diag(p), diag = TRUE)
    pairs <- which(lower, arr.ind = TRUE)
    products <- centered[, pairs[, 1L]] * centered[, pairs[, 2L]]
    gamma <- crossprod(scale(products, scale = FALSE)) / n
    sigma <- lavaan::lavInspect(lav, "cov.ov")
    precision <- solve(sigma)
    weight <- (precision[pairs[, 1L], pairs[, 1L]] *
                   precision[pairs[, 2L], pairs[, 2L]] +
               precision[pairs[, 1L], pairs[, 2L]] *
                   precision[pairs[, 2L], pairs[, 1L]]) /
        outer(1 + (pairs[, 1L] == pairs[, 2L]), 1 + (pairs[, 1L] == pairs[, 2L]))
    derivative <- lavaan::lavInspect(lav, "delta")
    residual <- weight - weight %*% derivative %*%
        solve(crossprod(derivative, weight %*% derivative), crossprod(derivative, weight))
    product <- residual %*% gamma
    expect_equal(record$t1, sum(diag(product)), tolerance = 1e-6)
    expect_equal(record$t2, sum(diag(product %*% product)), tolerance = 1e-6)
    distances <- centered %*% solve(crossprod(centered) / n) %*% t(centered)
    expect_equal(record$m_skew, sum(distances^3) / (n * p * (p + 1) * (p + 2)))
    expect_equal(record$m_kurt, sum(diag(distances)^2) / (n * p * (p + 2)))
    # Independent reference from the authors' Holz26 Test_20 program, using
    # the dense trace moments, Mardia predictors, and Pasteur Wishart SB test.
    expect_equal(fit$chisq.scaled.yuan2017, 60.040922486783, tolerance = 1e-5)
})

test_that("Wishart Yuan 2017 allows freely varying observed means", {
    data <- subset(lavaan::HolzingerSwineford1939, school == "Pasteur")
    fit <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
                       small_sample_correction = "yuan2017", meanstructure = TRUE)
    base <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
                        small_sample_correction = "yuan2017", meanstructure = FALSE)
    expect_true(is.finite(fit$chisq.scaled.yuan2017))
    expect_equal(fit$chisq.scaled.yuan2017, base$chisq.scaled.yuan2017, tolerance = 1e-6)
    expect_identical(fit$note, "")
})

test_that("Wishart Yuan 2017 rejects unsupported fit options", {
    data <- subset(lavaan::HolzingerSwineford1939, school == "Pasteur")
    fit <- function(model = yuan2017_hs_model, ...) {
        suppressWarnings(cluster_fit(data, "school", model, estimator = "MLM",
                                     small_sample_correction = "yuan2017", ...))
    }
    check <- function(fit, note) {
        expect_true(is.finite(fit$chisq.scaled))
        expect_true(is.na(fit$chisq.scaled.yuan2017))
        expect_match(fit$note, note, fixed = TRUE)
    }
    equal <- paste(yuan2017_hs_model, "visual =~ a*x2\ntextual =~ a*x5", sep = "\n")
    check(fit(equal), "equality or inequality constraints")
    check(fit(bounds = "pos.var"), "parameter bounds")
    check(fit("y =~ x1 + x2 + x3\nx4 ~ y + x5\nx6 ~ x4", fixed.x = TRUE),
          "without fixed exogenous moments")
    check(fit(information = "observed"), "(information)")
    check(fit(h1.information = "unstructured"), "(h1.information)")
    check(fit(ridge = TRUE), "(ridge)")
    check(fit(std.ov = TRUE), "(std.ov)")
})

test_that("the residual spectrum can have lower rank than the model df", {
    withr::local_seed(413)
    n <- 44L
    p <- 12L
    indicators <- paste0("y", seq_len(p))
    data <- as.data.frame(rnorm(n) %o% rep(1, p) + matrix(rnorm(n * p, sd = 0.7), n, p))
    names(data) <- indicators
    data$id <- 1L
    model <- paste("f =~", paste(indicators, collapse = " + "))

    fit <- cluster_fit(data, "id", model, estimator = "MLM", likelihood = "wishart",
                       small_sample_correction = "yuan2017")
    record <- attr(fit, "yuan2017_records")[["1"]]
    expect_equal(record$rank, n - 1L)
    expect_equal(record$df, 54)
    expect_equal(record$t1, fit$df.scaled * fit$chisq.scaling.factor)
    expect_true(is.finite(fit$chisq.scaled.yuan2017))
})

test_that("the configural omnibus uses the base Satorra-Bentler statistics", {
    data <- lavaan::HolzingerSwineford1939
    corrected <- cluster_invariance(data, cluster = "school", model = yuan2017_hs_model,
                                    estimator = "MLM", likelihood = "wishart",
                                    small_sample_correction = "yuan2017")
    base <- cluster_invariance(data, cluster = "school", model = yuan2017_hs_model,
                               estimator = "MLM", likelihood = "wishart")
    expect_identical(corrected$configural_test, base$configural_test)
    expect_identical(corrected$configural_test$status, "ok")
    expect_equal(corrected$configural_test$statistic,
                 sum(base$configural$chisq.scaled))
})

test_that("a fitted reference can supply retained cases for Yuan 2017", {
    skip_if(packageVersion("lavaan") < "0.7-4",
            "lavaan 0.7-3 cannot refit a no-cluster reference as one retained cohort")
    data <- lavaan::HolzingerSwineford1939
    reference <- lavaan::cfa(yuan2017_hs_model, data = data, estimator = "MLM",
                           likelihood = "wishart")
    fit <- cluster_fit(reference, small_sample_correction = "yuan2017")
    expect_true(is.finite(fit$chisq.scaled.yuan2017))
    expect_equal(fit$n_j, lavaan::lavInspect(reference, "nobs"))
})

test_that("Yuan 2017 adds a separate adjusted family using the retained cases", {
    data <- lavaan::HolzingerSwineford1939
    data$x1[1L] <- NA
    fit <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
                       likelihood = "wishart", small_sample_correction = "yuan2017",
                       fit_measures = c("chisq.scaled.yuan2017", "c.yuan2017"))
    base <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
                        likelihood = "wishart", small_sample_correction = "none")

    expect_null(attr(fit, "lavaan_fits"))
    expect_true(all(is.finite(fit$chisq.scaled.yuan2017)))
    expect_equal(fit$chisq.scaled, base$chisq.scaled)
    expect_equal(fit$pvalue.scaled, base$pvalue.scaled)
    expect_identical(fit$admissible, base$admissible)
    expect_equal(fit$n_j, as.numeric(table(data$school[!is.na(data$x1)])[fit$cluster]))
    expect_equal(fit$chisq.scaled.yuan2017, fit$c.yuan2017 * fit$chisq.scaled)
    expect_equal(fit$pvalue.scaled.yuan2017,
                 pchisq(fit$chisq.scaled.yuan2017, fit$df.scaled, lower.tail = FALSE))
    expect_equal(fit$pvalue.scaled.yuan2017.adj, p.adjust(fit$pvalue.scaled.yuan2017, "BH"))
    expect_error(pool_cluster_chisq(fit, use_swain = FALSE, chisq_col = "chisq.scaled.yuan2017"),
                 "only for per-cluster tests")
    kept <- filter_clusters(fit, p_cutoff = 0.002, verbose = FALSE)
    expect_equal(nrow(kept), 1L)
    expect_identical(as.character(kept$cluster), as.character(fit$cluster[1L]))

    records <- attr(fit, "yuan2017_records")
    projected <- fit[2:1, setdiff(names(fit), "cluster"), drop = FALSE]
    expect_identical(names(records), as.character(fit$cluster))
    expect_identical(attr(projected, "yuan2017_records"), records[2:1])
})

test_that("Yuan 2017 configural diagnostics do not change the robust omnibus", {
    data <- lavaan::HolzingerSwineford1939
    fit <- cluster_invariance(data, cluster = "school", model = yuan2017_hs_model,
                              estimator = "MLM", likelihood = "wishart",
                              small_sample_correction = "yuan2017", return_lavaan = FALSE)
    base <- cluster_invariance(data, cluster = "school", model = yuan2017_hs_model,
                               estimator = "MLM", likelihood = "wishart",
                               return_lavaan = FALSE)

    expect_true(all(is.finite(fit$configural$chisq.scaled.yuan2017)))
    expect_identical(fit$configural_test, base$configural_test)
    reused <- cluster_invariance(fit$configural, small_sample_correction = "yuan2017")
    expect_identical(reused$configural, fit$configural)
    expect_error(cluster_invariance(base$configural, small_sample_correction = "yuan2017"),
                 "Yuan 2017 columns and records")
    expect_error(cluster_invariance(data, cluster = "school", model = yuan2017_hs_model,
                                    estimator = "MLM", small_sample_correction = "yuan2017"),
                 'likelihood = "wishart"')
})

test_that("an incompatible fit has no Yuan 2017 correction but retains base fit results", {
    data <- lavaan::HolzingerSwineford1939
    data <- data[data$school == data$school[1L], ]
    fit <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
                       likelihood = "normal", small_sample_correction = "yuan2017")
    expect_true(fit$admissible)
    expect_true(is.finite(fit$chisq.scaled))
    expect_true(is.na(fit$chisq.scaled.yuan2017))
    expect_match(fit$note, "^Yuan 2017 unavailable: requires .*Wishart MLM")

    restricted_mean <- paste(yuan2017_hs_model, "x1 ~ 4.9*1")
    constrained <- cluster_fit(data, "school", restricted_mean, estimator = "MLM",
                               likelihood = "wishart", small_sample_correction = "yuan2017")
    expect_true(constrained$admissible)
    expect_true(is.na(constrained$pvalue.scaled.yuan2017))
    expect_match(constrained$note, "means are not verified unrestricted")

    expect_error(cluster_fit(data, "school", yuan2017_hs_model, constraint = "loadings",
                             small_sample_correction = "yuan2017"),
                 "independent configural")
    expect_error(cluster_fit(model = yuan2017_hs_model, sample.cov = diag(9),
                             sample.nobs = nrow(data), small_sample_correction = "yuan2017"),
                 "requires raw observations")
    expect_error(cluster_fit(data, "school", yuan2017_hs_model,
                             fit_measures = "chisq.scaled.yuan2017"),
                 'small_sample_correction = "yuan2017"')
})

yuan2017_indices <- c("rmsea.scaled.yuan2017", "rmsea.robust.yuan2017",
                      "cfi.scaled.yuan2017", "cfi.robust.yuan2017")

test_that("Yuan 2017 fit indices use separately corrected target and baseline statistics", {
    data <- lavaan::HolzingerSwineford1939
    data$x1[1L] <- NA
    base_measures <- c("rmsea.scaled", "rmsea.robust", "cfi.scaled", "cfi.robust")
    fit <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
                       small_sample_correction = "yuan2017",
                       fit_measures = c(base_measures, yuan2017_indices))
    base <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
                        small_sample_correction = "yuan2017", fit_measures = base_measures)
    expect_identical(as.data.frame(fit)[names(base)], as.data.frame(base)[names(base)])
    expect_false(any(yuan2017_indices %in% names(base)))

    records <- attr(fit, "yuan2017_records")
    expect_true(all(is.finite(as.matrix(as.data.frame(fit)[yuan2017_indices]))))
    for (i in seq_len(nrow(fit))) {
        df <- fit$df.scaled[i]
        n <- fit$n_j[i]
        sc <- fit$chisq.scaling.factor[i]
        corrected <- fit$c.yuan2017[i] * fit$chisq.scaled[i]
        expect_equal(corrected, fit$chisq.scaled.yuan2017[i])
        expect_equal(fit$rmsea.scaled.yuan2017[i], sqrt(max(0, (corrected - df) / (df * (n - 1)))))
        expect_equal(fit$rmsea.robust.yuan2017[i], sqrt(max(0, (sc * corrected - df * sc) / (df * (n - 1)))))
        expect_false(isTRUE(all.equal(fit$rmsea.scaled.yuan2017[i], fit$rmsea.robust.yuan2017[i])))

        vars <- paste0("x", seq_len(9))
        baseline <- lavaan::cfa(paste(vars, "~~", vars, collapse = "\n"),
            data = data[data$school == fit$cluster[i], vars], estimator = "MLM",
            likelihood = "wishart", baseline = FALSE)
        sb0 <- lavaan::lavInspect(baseline, "test")$satorra.bentler
        b <- records[[i]]$baseline
        expect_equal(b$n, n)
        expect_equal(b$df, sb0$df)
        expect_equal(b$base_statistic, sb0$stat)
        expect_equal(b$scaling_factor, sb0$scaling.factor)
        corrected0 <- b$factor * sb0$stat
        expect_equal(b$statistic, corrected0)
        target <- corrected - df
        independence <- corrected0 - sb0$df
        expect_equal(fit$cfi.scaled.yuan2017[i], 1 - max(0, target) / max(0, target, independence))
        target <- sc * corrected - df * sc
        independence <- sb0$scaling.factor * corrected0 - sb0$df * sb0$scaling.factor
        expect_equal(fit$cfi.robust.yuan2017[i], 1 - max(0, target) / max(0, target, independence))
    }
    cfi <- as.matrix(as.data.frame(fit)[yuan2017_indices[3:4]])
    expect_true(all(cfi >= 0 & cfi <= 1))
    expect_identical(.yuan2017_cfi(-1, -2), 1)

    restored <- unserialize(serialize(fit, NULL))
    kept <- filter_clusters(restored, clusters = as.character(fit$cluster[2L]), verbose = FALSE)
    expect_identical(attr(kept, "yuan2017_records"), records[2L])
    expect_identical(as.list(as.data.frame(kept)[yuan2017_indices]),
                     as.list(as.data.frame(fit[2L, ])[yuan2017_indices]))
})

test_that("Yuan 2017 baseline failures do not affect RMSEA or the corrected test", {
    data <- lavaan::HolzingerSwineford1939
    data <- data[data$school == data$school[1L], ]
    calls <- 0L
    testthat::local_mocked_bindings(.yuan2017_baseline_info = function(fit) {
        calls <<- calls + 1L
        list(issue = "mocked baseline failure")
    })
    rmsea <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
                         small_sample_correction = "yuan2017", fit_measures = yuan2017_indices[1:2])
    expect_identical(calls, 0L)
    expect_warning(kept <- filter_clusters(rmsea, rmsea_cutoff = 0, verbose = FALSE),
                   "Yuan 2017 local RMSEA columns are ignored by design", fixed = TRUE)
    expect_identical(kept$cluster, rmsea$cluster)
    expect_false(any(yuan2017_indices[3:4] %in% names(rmsea)))
    fit <- cluster_fit(data, "school", yuan2017_hs_model, estimator = "MLM",
                       small_sample_correction = "yuan2017", fit_measures = yuan2017_indices)
    expect_identical(calls, 1L)
    expect_equal(fit$rmsea.robust.yuan2017, rmsea$rmsea.robust.yuan2017)
    expect_equal(fit$rmsea.scaled.yuan2017, rmsea$rmsea.scaled.yuan2017)
    expect_equal(fit$chisq.scaled.yuan2017, rmsea$chisq.scaled.yuan2017)
    expect_true(all(is.na(as.data.frame(fit)[yuan2017_indices[3:4]])))
    expect_match(fit$note, "Yuan 2017 CFI unavailable: independence baseline: mocked baseline failure")

    # A scaling factor of one is a formula identity, not an exemption from
    # the MLM eligibility requirements for actual fits.
    testthat::local_mocked_bindings(.yuan2017_fit_info = function(fit, admissible) {
        list(issue = "", scaling_factor = 1, statistic = 45, df = 24, n = 145)
    })
    unit <- .yuan2017_cluster_info(NULL, TRUE, yuan2017_indices[1:2])
    expect_identical(unit$rmsea_scaled, unit$rmsea_robust)
})

test_that("Yuan 2017 fit indices remain local and require eligible fits", {
    data <- lavaan::HolzingerSwineford1939
    fit <- cluster_fit(data, "school", "visual =~ x1 + x2 + x3", estimator = "MLM",
                      small_sample_correction = "yuan2017", fit_measures = yuan2017_indices)
    expect_true(all(fit$admissible))
    expect_true(all(is.na(as.data.frame(fit)[yuan2017_indices])))
    expect_true(all(grepl("Yuan 2017 unavailable", fit$note)))
    for (index in yuan2017_indices) {
        expect_error(pool_cluster_chisq(fit, chisq_col = index), "cannot be pooled")
        expect_error(pool_cluster_chisq(fit, fit_indices = index), "cannot be pooled")
    }
    expect_error(cluster_fit(data, "school", yuan2017_hs_model, fit_measures = yuan2017_indices),
                 'small_sample_correction = "yuan2017"')
    expect_error(cluster_invariance(data, "school", yuan2017_hs_model, fit_measures = yuan2017_indices),
                 'small_sample_correction = "yuan2017"')
})

test_that("cluster_invariance can compute or reuse local Yuan 2017 indices", {
    data <- lavaan::HolzingerSwineford1939
    corrected <- cluster_invariance(data, "school", yuan2017_hs_model, estimator = "MLM",
        likelihood = "wishart", small_sample_correction = "yuan2017",
        fit_measures = yuan2017_indices, return_lavaan = FALSE)
    cfg <- corrected$configural
    expect_true(all(is.finite(as.matrix(as.data.frame(cfg)[yuan2017_indices]))))
    reused <- cluster_invariance(cfg, small_sample_correction = "yuan2017",
                                 fit_measures = yuan2017_indices)
    expect_identical(reused$configural, cfg)
    base <- cluster_invariance(data, "school", yuan2017_hs_model, estimator = "MLM",
        likelihood = "wishart", small_sample_correction = "yuan2017", return_lavaan = FALSE)
    expect_identical(corrected$configural_test, base$configural_test)
    expect_error(cluster_invariance(base$configural, small_sample_correction = "yuan2017",
                                    fit_measures = yuan2017_indices), "requested Yuan 2017 fit indices")
})
