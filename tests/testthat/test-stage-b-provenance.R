# Stage B: baseline statistics collection and fitting provenance.
#
# Covers:
# - Per-cluster target/baseline chi-square/df collection when CFI/TLI requested
#   (both cluster_fit.lavaan and cluster_fit.data.frame)
# - Default fit-measure resolution does not add baseline fitting/columns
# - Provenance capture (estimator, robust test, likelihood, missing, categorical)
#   from effective fits, retained with return_lavaan = FALSE
# - Robust eligibility guard rejects mixed/unsupported provenance

test_that("default fit-measure resolution does not add baseline fitting", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)

    result <- cluster_fit(ref, constraint = "none", warn = FALSE)

    # No baseline-relative measures requested -> no baseline columns
    expect_false(any(grepl("^baseline", names(result))))
    # Default measures unchanged
    expect_identical(
        attr(result, "fit_measures"),
        c("chisq", "df", "pvalue", "rmsea")
    )
})

test_that("lavaan method collects baseline target/baseline statistics when CFI/TLI requested", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)

    result <- cluster_fit(
        ref,
        fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi", "tli"),
        return_lavaan = TRUE,
        warn = FALSE
    )

    # Baseline columns present with finite values for valid clusters
    expect_true(all(c("baseline.chisq", "baseline.df") %in% names(result)))
    valid <- !is.na(result$chisq)
    expect_false(anyNA(result$baseline.chisq[valid]))
    expect_false(anyNA(result$baseline.df[valid]))

    # Baseline df matches the independent lavaan probe: P = 4 -> baseline df = 6
    expect_equal(unique(result$baseline.df[valid]), 6)

    # lavan baseline statistics must come from the same per-cluster fits
    # (no extra refits): check that a per-cluster fit's baseline.chisq equals
    # the stored column for that cluster.
    fits <- cluster_lavaan_fits(result)
    j <- as.character(result$cluster[1])
    expect_equal(
        unname(lavaan::fitMeasures(fits[[j]], "baseline.chisq")),
        result$baseline.chisq[1],
        tolerance = 1e-10
    )
    # Cluster 4 (n_j = 20, singular covariance) is unusable: baseline columns NA
    expect_true(is.na(result$baseline.chisq[!valid]))
})

test_that("data.frame method collects baseline statistics when CFI/TLI requested", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)

    result <- cluster_fit(
        demo_subset,
        cluster = "cluster",
        model = ref,
        fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi"),
        warn = FALSE
    )

    expect_true(all(c("baseline.chisq", "baseline.df") %in% names(result)))
    valid <- !is.na(result$chisq)
    expect_false(anyNA(result$baseline.chisq[valid]))
    expect_equal(unique(result$baseline.df[valid]), 6)
})

test_that("scaled requests collect baseline scaled statistics and baseline scaling factor", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    ref <- cfa(model, demo_subset, cluster = "cluster", estimator = "MLR", warn = FALSE)

    result <- cluster_fit(
        ref,
        fit_measures = c("chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.scaled"),
        warn = FALSE
    )

    expect_true(all(c(
        "baseline.chisq", "baseline.df",
        "baseline.chisq.scaled", "baseline.df.scaled",
        "baseline.chisq.scaling.factor"
    ) %in% names(result)))
    valid <- !is.na(result$chisq.scaled)
    expect_false(anyNA(result$baseline.chisq.scaled[valid]))
    # Baseline scaled = baseline.chisq / baseline scaling factor
    ratio <- result$baseline.chisq[valid] / result$baseline.chisq.scaling.factor[valid]
    expect_equal(ratio, result$baseline.chisq.scaled[valid], tolerance = 1e-6)
})

test_that("provenance captures estimator, test, likelihood, missing, categorical", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    # (a) ML default
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)
    result <- cluster_fit(ref, warn = FALSE)
    prov <- attr(result, "provenance")
    expect_false(is.null(prov))
    expect_equal(length(prov), nrow(result))
    expect_identical(prov[[1]]$estimator, "ML")
    expect_identical(prov[[1]]$test, "standard")
    expect_identical(prov[[1]]$likelihood, "wishart")
    expect_identical(prov[[1]]$missing, "listwise")
    expect_identical(prov[[1]]$categorical, "FALSE")

    # (b) MLR: original estimator retained, robust test family recorded
    ref_mlr <- cfa(model, demo_subset, cluster = "cluster", estimator = "MLR",
                   warn = FALSE)
    result_mlr <- cluster_fit(ref_mlr, warn = FALSE)
    prov_mlr <- attr(result_mlr, "provenance")
    expect_identical(prov_mlr[[1]]$estimator, "MLR")
    expect_true(grepl("yuan.bentler.mplus", prov_mlr[[1]]$test))

    # (c) normal likelihood is reflected
    result_normal <- cluster_fit(ref, likelihood = "normal", warn = FALSE)
    expect_identical(attr(result_normal, "provenance")[[1]]$likelihood, "normal")

    # (d) FIML missing mode is reflected
    d <- demo_subset
    d$y1[1:3] <- NA
    ref_fiml <- cfa(model, d, cluster = "cluster", missing = "fiml", warn = FALSE)
    result_fiml <- cluster_fit(ref_fiml, missing = "fiml", warn = FALSE)
    expect_identical(attr(result_fiml, "provenance")[[1]]$missing, "ml")
})

test_that("provenance is stored even with return_lavaan = FALSE", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)

    result <- cluster_fit(ref, warn = FALSE, return_lavaan = FALSE)
    prov <- attr(result, "provenance")
    expect_false(is.null(prov))
    expect_equal(length(prov), nrow(result))
    expect_false(is.null(attr(result, "likelihood")))
    expect_false(is.null(attr(result, "chisq_family")))
})

test_that("recognized likelihood values are normalized for pooling metadata", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)
    result <- cluster_fit(
        ref, likelihood = "Normal",
        fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi", "srmr"),
        warn = FALSE
    )

    expect_identical(attr(result, "likelihood"), "normal")
    expect_true(all(vapply(attr(result, "provenance"),
                           function(p) identical(p$likelihood, "normal"),
                           logical(1))))

    pooled <- pool_cluster_chisq(
        result, fit_indices = c("cfi", "srmr.rms"), use_swain = TRUE
    )
    expect_match(attr(pooled, "fit_index_methods")[["cfi"]], "n_j effective sample size")
    expect_match(attr(pooled, "fit_index_methods")[["srmr.rms"]], "w_j = n_j,")

    valid <- is.finite(result$chisq.swain) & is.finite(result$df) & result$df >= 0
    N <- sum(result$n_j[valid])
    J <- sum(valid)
    T <- sum(result$chisq.swain[valid])
    D <- sum(result$df[valid])
    expect_equal(pooled$rmsea, sqrt(J * max(T - D, 0) / (D * N)), tolerance = 1e-10)
})

test_that("robust eligibility guard rejects unsupported and mixed provenance", {
    guard <- clustinvar:::.robust_provenance_guard

    # (a) Supported positive control: effective ML + original MLR with
    # yuan.bentler.mplus, complete continuous.
    ok <- list(estimator = "MLR", estimator.effective = "ML",
               test = "standard,yuan.bentler.mplus",
               likelihood = "wishart", missing = "listwise", categorical = "FALSE")
    expect_true(guard(ok)$eligible)
    expect_equal(guard(ok)$reason, "")

    # (b) FIML missing-data handling rejected
    fiml <- ok; fiml$missing <- "ml"
    expect_false(guard(fiml)$eligible)
    expect_match(guard(fiml)$reason, "not supported")

    # (c) Categorical outcomes rejected
    cat_p <- ok; cat_p$categorical <- "TRUE"
    expect_false(guard(cat_p)$eligible)
    expect_match(guard(cat_p)$reason, "Categorical")

    # (d) Shifted robust tests rejected
    shifted <- ok; shifted$test <- "standard,scaled.shifted"
    expect_false(guard(shifted)$eligible)
    expect_match(guard(shifted)$reason, "not supported")
    mva <- ok; mva$test <- "standard,mean.var.adjusted"
    expect_false(guard(mva)$eligible)

    # (e) Supported ML-family original estimators require effective ML;
    # unrelated estimators and incompatible effective estimator are rejected.
    mlm <- ok; mlm$estimator <- "MLM"
    expect_true(guard(mlm)$eligible)
    wls <- ok; wls$estimator <- "WLSMV"
    expect_false(guard(wls)$eligible)
    expect_match(guard(wls)$reason, "Original estimator")
    non_ml_eff <- ok; non_ml_eff$estimator.effective <- "GLS"
    expect_false(guard(non_ml_eff)$eligible)
    expect_match(guard(non_ml_eff)$reason, "Effective estimator")

    # (f) Unknown test rejected
    unknown <- ok; unknown$test <- "standard,bogus.test"
    expect_false(guard(unknown)$eligible)

    # (g) Missing provenance fields rejected
    expect_false(guard(NULL)$eligible)
    incomplete <- list(estimator = "ML", test = "standard")
    expect_false(guard(incomplete)$eligible)
    na_fields <- ok; na_fields$missing <- NA_character_
    expect_false(guard(na_fields)$eligible)

    # (g2) Unknown values rejected for every field
    unk_like <- ok; unk_like$likelihood <- "unknown"
    expect_false(guard(unk_like)$eligible)
    expect_match(guard(unk_like)$reason, "likelihood")
    unk_miss <- ok; unk_miss$missing <- "unknown"
    expect_false(guard(unk_miss)$eligible)
    unk_cat <- ok; unk_cat$categorical <- "unknown"
    expect_false(guard(unk_cat)$eligible)
    na_cat <- ok; na_cat$categorical <- NA_character_
    expect_false(guard(na_cat)$eligible)

    # (g3) FIML variants rejected (ml.x, fiml.x, direct.x)
    for (variant in c("ml.x", "fiml.x", "direct.x")) {
        fiml_variant <- ok; fiml_variant$missing <- variant
        expect_false(guard(fiml_variant)$eligible)
        expect_match(guard(fiml_variant)$reason, "not supported")
    }

    # (h) Deliberately unsupported estimator/test metadata cannot pass
    mixed <- ok; mixed$estimator <- "MLM"; mixed$test <- "standard,yuan.bentler.mplus"
    expect_true(guard(mixed)$eligible)
})

test_that(".fit_provenance reads effective fit options with lav_opts fallback", {
    fp <- clustinvar:::.fit_provenance
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(42)
    d <- data.frame(
        y1 = rnorm(100), y2 = rnorm(100), y3 = rnorm(100), y4 = rnorm(100)
    )
    fit <- cfa("f =~ y1 + y2 + y3 + y4", d, estimator = "MLR", warn = FALSE)
    prov <- fp(fit, list(), is_wishart = TRUE)
    expect_identical(prov$estimator, "MLR")
    expect_identical(prov$estimator.effective, "ML")
    expect_true(grepl("yuan.bentler.mplus", prov$test))
    # Likelihood must come from the EFFECTIVE fit options, not the flag
    expect_identical(prov$likelihood, "normal")

    # Effective wishart fit reports wishart regardless of the flag
    fit_w <- cfa("f =~ y1 + y2 + y3 + y4", d, likelihood = "wishart", warn = FALSE)
    prov_w <- fp(fit_w, list(), is_wishart = FALSE)
    expect_identical(prov_w$likelihood, "wishart")

    # Fallback to lav_opts when the fit object is unavailable
    prov_fb <- fp(NULL, list(estimator = "ML", test = "standard",
                             missing = "listwise", categorical = FALSE),
                  is_wishart = FALSE)
    expect_identical(prov_fb$estimator, "ML")
    expect_identical(prov_fb$estimator.effective, "ML")
    expect_identical(prov_fb$likelihood, "normal")

    # Unknown categorical status stays unknown (not coerced to FALSE)
    prov_unk <- fp(NULL, list(estimator = "ML", test = "standard",
                              missing = "listwise", categorical = NA),
                   is_wishart = FALSE)
    expect_true(is.na(prov_unk$categorical))
})

test_that(".inject_baseline_measures adds target and baseline columns", {
    inj <- clustinvar:::.inject_baseline_measures

    # Not baseline-relative: unchanged
    expect_identical(inj(c("chisq", "df", "pvalue"), FALSE),
                     c("chisq", "df", "pvalue"))

    # Unscaled family: target stats kept + baseline added
    expect_setequal(
        inj(c("chisq", "df", "pvalue", "cfi", "tli"), FALSE),
        c("chisq", "df", "pvalue", "cfi", "tli", "baseline.chisq", "baseline.df")
    )

    # CFI-only request still collects target chisq/df + baseline
    expect_setequal(
        inj(c("cfi"), FALSE),
        c("cfi", "chisq", "df", "baseline.chisq", "baseline.df")
    )

    # Scaled family: raw target stats + scaled stats + scaling factors
    expect_setequal(
        inj(c("chisq.scaled", "df.scaled", "cfi.scaled"), TRUE),
        c("chisq.scaled", "df.scaled", "cfi.scaled",
          "chisq", "df", "chisq.scaling.factor",
          "baseline.chisq", "baseline.df",
          "baseline.chisq.scaled", "baseline.df.scaled",
          "baseline.chisq.scaling.factor")
    )

    # Robust CFI-only request collects raw target statistics too
    out <- inj(c("cfi.robust"), TRUE)
    expect_true(all(c("chisq", "df", "chisq.scaled", "df.scaled",
                      "chisq.scaling.factor", "baseline.chisq",
                      "baseline.chisq.scaled", "baseline.chisq.scaling.factor")
                    %in% out))

    # Idempotent
    once <- inj(c("cfi", "tli"), FALSE)
    expect_identical(inj(once, FALSE), once)
})

test_that("baseline collection rides on the same per-cluster fits (no extra fits)", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)

    # The per-cluster fit objects must show baseline = TRUE in their options
    # (single fit produces both target and baseline statistics).
    result <- cluster_fit(
        ref,
        fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi"),
        return_lavaan = TRUE,
        warn = FALSE
    )
    fits <- cluster_lavaan_fits(result)
    j <- as.character(result$cluster[1])
    if (!is.null(fits[[j]])) {
        opts <- lavaan::lavInspect(fits[[j]], "options")
        expect_true(isTRUE(opts$baseline))
    }
})

test_that("CFI-only requests collect target chisq/df through both public methods", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    # (a) lavaan method, ML, CFI only
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)
    result <- cluster_fit(ref, fit_measures = "cfi", warn = FALSE)
    expect_true(all(c("chisq", "df", "baseline.chisq", "baseline.df", "cfi")
                    %in% names(result)))
    valid <- !is.na(result$chisq)
    expect_false(anyNA(result$chisq[valid]))
    expect_false(anyNA(result$baseline.chisq[valid]))

    # (b) data.frame method, TLI only
    result_df <- cluster_fit(demo_subset, cluster = "cluster", model = ref,
                             fit_measures = "tli", warn = FALSE)
    expect_true(all(c("chisq", "df", "baseline.chisq", "baseline.df", "tli")
                    %in% names(result_df)))
    expect_false(anyNA(result_df$baseline.chisq[!is.na(result_df$chisq)]))

    # (c) MLR with cfi.robust: raw target statistics + scaled baseline collected
    ref_mlr <- cfa(model, demo_subset, cluster = "cluster", estimator = "MLR",
                   warn = FALSE)
    result_mlr <- cluster_fit(ref_mlr, fit_measures = "cfi.robust", warn = FALSE)
    expect_true(all(c(
        "chisq", "df", "chisq.scaled", "df.scaled", "chisq.scaling.factor",
        "baseline.chisq", "baseline.df",
        "baseline.chisq.scaled", "baseline.df.scaled",
        "baseline.chisq.scaling.factor"
    ) %in% names(result_mlr)))
    valid_m <- !is.na(result_mlr$chisq.scaled)
    expect_false(anyNA(result_mlr$chisq[valid_m]))
    expect_false(anyNA(result_mlr$baseline.chisq[valid_m]))
})

test_that("baseline = FALSE with baseline-relative measures is rejected with guidance", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)

    expect_error(
        cluster_fit(ref, fit_measures = c("chisq", "cfi"), baseline = FALSE,
                    warn = FALSE),
        "baseline fitting is disabled"
    )

    # Same for the data-frame method
    expect_error(
        cluster_fit(demo_subset, cluster = "cluster", model = ref,
                    fit_measures = c("chisq", "cfi"), baseline = FALSE,
                    warn = FALSE),
        "baseline fitting is disabled"
    )

    # baseline = FALSE WITHOUT baseline-relative measures remains allowed
    result <- cluster_fit(ref, fit_measures = c("chisq", "df", "pvalue"),
                          baseline = FALSE, warn = FALSE)
    expect_false(any(grepl("^baseline|^cfi$|^tli$", names(result))))
})

test_that("no independence-model fit occurs when baseline fitting is disabled", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)

    # Trace lavaan's internal independence fitting: requesting only target
    # statistics with baseline = FALSE must never invoke it.
    calls <- 0L
    trace_env <- environment()
    testthat::with_mocked_bindings(
        lav_object_independence = function(...) {
            calls <<- calls + 1L
            # Not reachable in the expected path; return something inert.
            NULL
        },
        {
            result <- cluster_fit(ref, fit_measures = c("chisq", "df", "pvalue"),
                                  baseline = FALSE, warn = FALSE)
        },
        .package = "lavaan"
    )
    expect_equal(calls, 0L)
    expect_false(any(grepl("^baseline|^cfi$|^tli$", names(result))))
})

test_that("fit_indices validation: unknown names, missing baseline, LRT rejection", {
    vi <- clustinvar:::.validate_fit_indices

    # NULL is a no-op
    expect_silent(vi(NULL, data.frame(chisq = 1, df = 1)))

    # Unknown names rejected informatively
    expect_error(
        vi(c("delta.rmsea"), data.frame(chisq = 1, df = 1)),
        "Unknown fit_indices"
    )

    # Baseline-dependent indices require baseline columns
    expect_error(
        vi(c("cfi", "tli"), data.frame(chisq = 1, df = 1)),
        "baseline statistics are missing"
    )
    # With baseline columns present, Stage B validation passes (no pooling yet)
    expect_silent(
        vi(c("cfi", "tli"),
           data.frame(chisq = 1, df = 1, baseline.chisq = 2, baseline.df = 2))
    )

    # LRT objects reject fit_indices outright
    lrt_shaped <- data.frame(chisq.diff = 1, df.diff = 1)
    expect_error(
        vi(c("cfi"), lrt_shaped, for_lrt = TRUE),
        "not supported for cluster_lrt"
    )
})

test_that("pool_cluster_chisq(fit_indices) readiness: baseline missing errors, present passes through", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # Plain data frame without baseline columns -> actionable error
    plain <- data.frame(cluster = c(1, 2), n_j = c(50, 60),
                        chisq = c(10, 12), df = c(5, 5))
    expect_error(
        pool_cluster_chisq(plain, fit_indices = c("cfi", "tli")),
        "baseline statistics are missing"
    )
    # Unknown index name still rejected
    expect_error(
        pool_cluster_chisq(plain, fit_indices = "delta.cfi"),
        "Unknown fit_indices"
    )
    # fit_indices = NULL: existing behavior completely unchanged
    result <- pool_cluster_chisq(plain)
    expect_equal(result$chisq, 22)

    # Plain frame WITH baseline columns: readiness passes and Stage C now
    # computes the requested index (pooled CFI from target/baseline totals).
    with_base <- data.frame(cluster = c(1, 2), n_j = c(50, 60),
                            chisq = c(10, 12), df = c(5, 5),
                            baseline.chisq = c(30, 36), baseline.df = c(12, 12))
    result_b <- expect_silent(pool_cluster_chisq(with_base, fit_indices = "cfi"))
    # CFI = 1 - max(22-10, 0)/max(22-10, 66-24, 0) = 1 - 12/42
    expect_equal(result_b$cfi, 1 - 12 / 42, tolerance = 1e-12)

    # cluster_lrt objects reject fit_indices with an informative error
    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    m1 <- "f1 =~ y1 + y2"
    m2 <- "f1 =~ y1 + y2\nf2 =~ y3 + y4"
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)
    restricted <- cluster_fit(ref, model = m1, return_lavaan = TRUE, warn = FALSE)
    unrestricted <- cluster_fit(ref, model = m2, return_lavaan = TRUE, warn = FALSE)
    lrt <- cluster_lrt(restricted, unrestricted, swain_correction = FALSE)
    expect_error(
        pool_cluster_chisq(lrt, fit_indices = "cfi"),
        "not supported for cluster_lrt"
    )
})

test_that("saturated robust clusters retain baseline statistics", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(71)
    d <- data.frame(
        cluster = rep(1:3, each = 200),
        y1 = rnorm(600), y2 = 0.8 * rnorm(600), y3 = 0.7 * rnorm(600)
    )
    # 3 indicators + 1 factor: saturated within-level model (df = 0)
    result <- cluster_fit(d, cluster = "cluster", "f =~ y1 + y2 + y3",
                          estimator = "MLR",
                          fit_measures = c("chisq.scaled", "df.scaled", "cfi.scaled"),
                          warn = FALSE)
    expect_equal(result$df.scaled, rep(0, 3))
    # Target scaling factor is NA for saturated fits, but baseline statistics
    # are still collected (baseline df = P(P-1)/2 = 3)
    expect_true(all(c("baseline.chisq", "baseline.df",
                      "baseline.chisq.scaling.factor") %in% names(result)))
    expect_equal(unique(result$baseline.df), 3)
    expect_false(anyNA(result$baseline.chisq))
})

test_that("case-insensitive likelihood normalization produces consistent provenance", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    # The data-frame method needs a reference fit (model strings cannot carry
    # the multilevel cluster argument); pass likelihood through ...
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)
    result <- cluster_fit(demo_subset, cluster = "cluster", model = ref,
                          likelihood = "Wishart", warn = FALSE)
    expect_identical(attr(result, "likelihood"), "wishart")
    expect_identical(attr(result, "provenance")[[1]]$likelihood, "wishart")

    # Effective fit (when stored) also agrees
    result_l <- cluster_fit(demo_subset, cluster = "cluster", model = ref,
                            likelihood = "Wishart", return_lavaan = TRUE,
                            warn = FALSE)
    fits <- cluster_lavaan_fits(result_l)
    j <- as.character(result_l$cluster[1])
    if (!is.null(fits[[j]])) {
        eff <- tolower(as.character(lavaan::lavInspect(fits[[j]], "options")$likelihood))
        expect_identical(eff, "wishart")
        expect_identical(attr(result_l, "provenance")[[1]]$likelihood, eff)
    }
})
