test_that("fit measure extraction keeps unavailable columns numeric and diagnoses them", {
    dat <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    ref <- lavaan::cfa(model, dat, meanstructure = TRUE)
    fitters <- list(
        function(...) cluster_fit(dat[dat$school == "Pasteur", ], "school", model, ...),
        function(...) cluster_fit(ref, ...)
    )
    for (fit in fitters) {
        expect_warning(all_unknown <- fit(fit_measures = "unknown.measure",
            swain_correction = FALSE), "unknown fit measure")
        expect_identical(all_unknown$unknown.measure, rep(NA_real_, nrow(all_unknown)))
        expect_true(all(grepl("Unavailable lavaan fit measures: unknown.measure",
                              all_unknown$note, fixed = TRUE)))
        expect_warning(mixed <- fit(fit_measures = c("ChiSq", "UNKNOWN.MEASURE"),
            swain_correction = FALSE), "unknown fit measure")
        expect_true(all(is.finite(mixed$chisq)))
        expect_true(all(c("df", "pvalue") %in% names(mixed)))
        expect_identical(mixed$unknown.measure, rep(NA_real_, nrow(mixed)))
        expect_warning(pooled_only <- fit(fit_measures = "srmr.rms",
            swain_correction = FALSE), "pooled index.*pool_cluster_chisq")
        expect_identical(pooled_only$srmr.rms, rep(NA_real_, nrow(pooled_only)))
        expect_warning(derived_only <- fit(fit_measures = "chisq.swain",
            swain_correction = FALSE), "Request the corresponding base measures")
        expect_false("chisq.swain" %in% names(derived_only))
        expect_error(fit(fit_measures = "ALL"), '"all" selector')
    }
    mom <- cluster_fit(model = model, sample.cov = cov(dat[paste0("x", 1:4)]),
        sample.nobs = nrow(dat), fit_measures = "UNKNOWN.MEASURE",
        swain_correction = FALSE)
    expect_true(all(is.finite(mom$chisq)))
    expect_identical(mom$unknown.measure, NA_real_)
    expect_match(mom$note, "Unavailable lavaan fit measures: unknown.measure")

    # A Swain placeholder used to block creation of the corrected raw
    # statistic when the scaled family was active.
    both <- cluster_fit(dat, "school", model, estimator = "MLR",
        fit_measures = c("chisq", "chisq.scaled", "chisq.swain"),
        warn = FALSE)
    expect_true(all(is.finite(both$chisq.swain)))
    expect_true(all(is.finite(both$chisq.scaled.swain)))
})

test_that("cluster IDs are validated before grouping or looking up named metadata", {
    dat <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    fitters <- list(
        function(data, cluster) cluster_fit(data, cluster, model, swain_correction = FALSE),
        function(data, cluster) cluster_invariance(data, cluster, model, swain_correction = FALSE)
    )
    invalid <- list(as.list(dat$school), matrix(dat$school, ncol = 1L),
        rep(c(1 + 1i, 2 + 0i), length.out = nrow(dat)),
        rep(c("", "B"), length.out = nrow(dat)),
        factor(rep(c(" \t\r\n", "B"), length.out = nrow(dat))),
        rep(c(1, 1 + .Machine$double.eps), length.out = nrow(dat)))
    messages <- c("one-dimensional atomic", "one-dimensional atomic", "excluding complex",
                  "non-empty", "non-whitespace", "distinct character")
    for (fit in fitters) {
        for (i in seq_along(invalid)) {
            expect_error(fit(dat, invalid[[i]]), messages[i])
            dat[["id"]] <- invalid[[i]]
            expect_error(fit(dat, "id"), messages[i])
        }
        expect_error(fit(dat, 1:3), "does not match rows")
    }
    ids <- factor(ifelse(dat$school == "Pasteur", " P ", " G "), levels = c(" P ", " G ", "unused"))
    ids[1] <- NA
    expect_warning(got <- cluster_fit(dat, ids, model, swain_correction = FALSE,
        return_lavaan = TRUE), "missing cluster IDs")
    expect_identical(got$cluster, factor(c(" P ", " G "), levels = levels(ids)))
    expect_identical(names(cluster_lavaan_fits(got)), c(" P ", " G "))
    expect_no_error(.validate_cluster_ids(c("\u00a0", " G ")))
    expect_warning(invariant <- cluster_invariance(dat, ids, model, clusters = c(" P ", " G "),
        swain_correction = FALSE), "missing cluster IDs")
    expect_setequal(invariant$configural$cluster, c(" P ", " G "))
    moments <- list(" " = stats::cov(dat[paste0("x", 1:4)]))
    expect_error(cluster_fit(model = model, sample.cov = moments, sample.nobs = nrow(dat)),
                 "whitespace-only")

    within <- test_demo_data()
    within$id <- ifelse(within$cluster == 1, "", paste0("cluster-", within$cluster))
    ref <- lavaan::cfa(test_demo_model, within, cluster = "id", warn = FALSE)
    expect_error(cluster_fit(ref), "non-empty character keys")
})

test_that("only the fitted-object route requires stored raw observations", {
    dat <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    cov <- stats::cov(dat[paste0("x", 1:4)])
    n <- nrow(dat)
    ref <- lavaan::cfa(model, sample.cov = cov, sample.nobs = n)
    expect_error(cluster_fit(ref), "does not contain raw observations.*model = ref.*sample.cov")
    raw <- cluster_fit(dat, "school", model = ref, swain_correction = FALSE)
    expect_setequal(raw$cluster, unique(dat$school))
    expect_true(all(is.finite(raw$chisq)))
    expect_true(is.finite(cluster_fit(model = model, sample.cov = cov, sample.nobs = n,
        swain_correction = FALSE)$chisq))
    raw_ref <- cluster_fit(lavaan::cfa(model, dat, meanstructure = TRUE),
        swain_correction = FALSE)
    expect_equal(raw_ref$cluster, 1L)
    expect_equal(raw_ref$n_j, n)
})

test_that("correction controls validate before checking results or extracting measures", {
    dat <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    ref <- lavaan::cfa(model, dat, meanstructure = TRUE)
    fitters <- list(
        function(...) cluster_fit(dat, "school", model, ...),
        function(...) cluster_fit(ref, ...),
        function(...) cluster_fit(model = model, sample.cov = cov(dat[paste0("x", 1:4)]),
                                   sample.nobs = nrow(dat), ...),
        function(...) cluster_invariance(dat, "school", model, ...),
        function(...) cluster_lrt(NULL, NULL, ...)
    )
    for (fit in fitters) {
        for (flag in list(NULL, NA, 1, "TRUE", c(TRUE, FALSE), matrix(TRUE))) {
            expect_error(fit(swain_correction = flag), "`swain_correction` must be TRUE or FALSE")
        }
        for (adj in list(character(), NA_character_, "", "h", c("BH", "BY"), 1, matrix("BH"))) {
            expect_error(fit(adjust = adj), "`adjust` must be NULL or a valid")
        }
    }
    frame <- data.frame()
    for (input in list(frame, structure(frame, class = c("cluster_fit", "data.frame")),
                      structure(frame, class = c("cluster_lrt", "data.frame")))) {
        for (flag in list(NULL, NA, 1, "TRUE", c(TRUE, FALSE), matrix(TRUE))) {
            expect_error(pool_cluster_chisq(input, use_swain = flag), "`use_swain` must be TRUE or FALSE")
        }
    }
    with_prefix <- cluster_fit(ref, swain_correction = FALSE, adjust = "n")
    expect_identical(with_prefix$pvalue.adj, with_prefix$pvalue)
    expect_false("pvalue.adj" %in% names(cluster_fit(ref, swain_correction = FALSE, adjust = "none")))
})

test_that("BH adjusts each column over its own nonmissing p-values", {
    x <- data.frame(pvalue = c(.01, NA, .04, NA),
                    pvalue.swain = c(.02, .05, NA, .10))
    adjusted <- .adjust_cluster_pvalues(x, "BH")
    expect_equal(adjusted$pvalue.adj, c(.02, NA, .04, NA))
    expect_equal(adjusted$pvalue.swain.adj, c(.06, .075, NA, .10))
})
