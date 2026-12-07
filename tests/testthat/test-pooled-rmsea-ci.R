ci_fixture <- function(chisq = c(25, 31), df = c(10, 10),
                       n_j = c(100, 100), likelihood = "wishart",
                       test = "standard") {
    provenance <- lapply(seq_along(chisq), function(i) {
        list(estimator = "ML", estimator.effective = "ML", test = test,
             likelihood = likelihood, missing = "listwise", categorical = "FALSE")
    })
    names(provenance) <- c("a", "b")[seq_along(chisq)]
    new_cluster_fit(
        data.frame(cluster = names(provenance), chisq = chisq, df = df, n_j = n_j),
        constraint = "none", fit_measures = c("chisq", "df"),
        is_scaled = FALSE,
        chisq_family = list(family = "ml", chisq = "chisq", df = "df"),
        swain_correction = FALSE, adjust = NULL, P = 0L,
        likelihood = likelihood, provenance = provenance
    )
}

test_that("pooled RMSEA intervals invert and transform the noncentral chi-square", {
    x <- ci_fixture()
    pooled <- pool_cluster_chisq(x, use_swain = FALSE, rmsea_ci = TRUE)
    expect_equal(pool_cluster_chisq(x[setdiff(names(x), "cluster")],
        use_swain = FALSE, rmsea_ci = TRUE), pooled)
    target <- c(0.95, 0.05)
    endpoints <- c(pooled$rmsea.ci.lower, pooled$rmsea.ci.upper)
    probs <- mapply(function(epsilon) {
        lambda <- pooled$n_clusters * pooled$df * .pool_effective_n(
            pooled$n_total, pooled$n_clusters, "wishart"
        ) * epsilon^2 / (pooled$n_clusters^2)
        stats::pchisq(pooled$chisq, df = pooled$df, ncp = lambda)
    }, endpoints)
    expect_equal(unname(probs), target, tolerance = 1e-7)
    expect_equal(attr(pooled, "rmsea_ci_conf_level"), 0.90)
    expect_null(attr(pooled, "rmsea_ci_note"))
    expect_lte(pooled$rmsea.ci.lower, pooled$rmsea.ci.upper)
})

test_that("pooled RMSEA interval honors likelihood-specific effective N", {
    wishart <- pool_cluster_chisq(ci_fixture(likelihood = "wishart"),
                                  use_swain = FALSE, rmsea_ci = TRUE)
    normal <- pool_cluster_chisq(ci_fixture(likelihood = "normal"),
                                 use_swain = FALSE, rmsea_ci = TRUE)
    expect_gt(wishart$rmsea.ci.lower, normal$rmsea.ci.lower)
    expect_gt(wishart$rmsea.ci.upper, normal$rmsea.ci.upper)
})

test_that("default lavaan ML fits and Browne metadata remain eligible", {
    skip_if_not_installed("lavaan")
    dat <- lavaan::Demo.twolevel
    dat <- dat[dat$cluster <= 3, , drop = FALSE]
    fit <- cluster_fit(
        dat,
        cluster = "cluster",
        model = "f =~ y1 + y2 + y3 + y4",
        constraint = "none",
        estimator = "ML",
        warn = FALSE
    )
    expect_true(all(vapply(attr(fit, "provenance"), function(p) {
        "standard" %in% trimws(strsplit(p$test, ",", fixed = TRUE)[[1L]])
    }, logical(1))))
    pooled <- pool_cluster_chisq(fit, use_swain = FALSE, rmsea_ci = TRUE)
    expect_true(is.finite(pooled$rmsea.ci.lower))
    expect_true(is.finite(pooled$rmsea.ci.upper))
    expect_null(attr(pooled, "rmsea_ci_note"))

    robust <- pool_cluster_chisq(
        ci_fixture(test = "standard,yuan.bentler"),
        use_swain = FALSE, rmsea_ci = TRUE
    )
    expect_true(is.na(robust$rmsea.ci.lower))
    expect_match(attr(robust, "rmsea_ci_note"), "standard ML")
})

test_that("legacy Browne provenance requires retained evidence of the statistic role", {
    dat <- lavaan::HolzingerSwineford1939
    browne <- "browne.residual.nt"
    fit <- function(...) {
        cluster_fit(dat, "school", "f =~ x1 + x2 + x3 + x4", test = browne,
                    ..., return_lavaan = TRUE, warn = FALSE, swain_correction = FALSE)
    }
    pool <- function(x) pool_cluster_chisq(x, use_swain = FALSE, rmsea_ci = TRUE)
    as_legacy <- function(x, retain) {
        attr(x, "provenance") <- lapply(attr(x, "provenance"), function(p) {
            p$test <- paste("standard", browne, sep = ",")
            p[c("standard.test", "scaled.test")] <- NULL
            p
        })
        if (!retain) attr(x, "lavaan_fits") <- NULL
        x
    }
    auxiliary <- fit()
    no_fits <- auxiliary
    attr(no_fits, "lavaan_fits") <- NULL
    known <- pool(no_fits)
    expect_true(is.finite(known$rmsea.ci.upper))
    expect_equal(pool(as_legacy(auxiliary, retain = TRUE)), known)

    selected <- fit(standard.test = browne)
    for (x in list(as_legacy(auxiliary, retain = FALSE), selected,
                   as_legacy(selected, retain = TRUE), as_legacy(selected, retain = FALSE))) {
        got <- pool(x)
        expect_true(is.na(got$rmsea.ci.lower))
        expect_true(is.na(got$rmsea.ci.upper))
        expect_match(attr(got, "rmsea_ci_note"), "standard ML")
    }
})

test_that("zero pooled chi-square is reported as non-identifiable", {
    result <- .pooled_rmsea_ci(chisq = 0, df = 20, n = 4990,
                               n_clusters = 10, conf_level = 0.90)
    expect_true(is.na(result$lower))
    expect_true(is.na(result$upper))
    expect_match(result$reason, "exactly zero")
})

test_that("unsupported pooled RMSEA interval inputs return explicit diagnostics", {
    plain <- data.frame(cluster = c("a", "b"), chisq = c(25, 31),
                        df = c(10, 10), n_j = c(100, 100))
    result <- pool_cluster_chisq(plain, use_swain = FALSE, rmsea_ci = TRUE)
    expect_true(is.na(result$rmsea.ci.lower))
    expect_true(is.na(result$rmsea.ci.upper))
    expect_match(attr(result, "rmsea_ci_note"), "provenance")

    constrained <- ci_fixture()
    attr(constrained, "constraint") <- "loadings"
    constrained_result <- pool_cluster_chisq(
        constrained, use_swain = FALSE, rmsea_ci = TRUE
    )
    expect_true(is.na(constrained_result$rmsea.ci.lower))
    expect_match(attr(constrained_result, "rmsea_ci_note"), "configural")

    mismatched <- ci_fixture()
    attr(mismatched, "likelihood") <- "normal"
    mismatch_result <- pool_cluster_chisq(
        mismatched, use_swain = FALSE, rmsea_ci = TRUE
    )
    expect_match(attr(mismatch_result, "rmsea_ci_note"), "consistent")

    lrt <- structure(data.frame(chisq.diff = 12, df.diff = 4, n_j = 100),
                     class = c("cluster_lrt", "data.frame"))
    expect_error(pool_cluster_chisq(lrt, rmsea_ci = TRUE), "not supported")

    expect_error(pool_cluster_chisq(ci_fixture(), rmsea_ci = TRUE,
                                    conf_level = 1), "conf_level")
    expect_error(pool_cluster_chisq(ci_fixture(), rmsea_ci = NA), "rmsea_ci")
    expect_error(pool_cluster_chisq(ci_fixture(), rmsea_ci = TRUE,
                                    use_swain = FALSE, chisq_col = "chisq.scaled"),
                 "Cannot pool: chi-square/df columns not found")
})

test_that("RMSEA intervals are opt-in and do not alter point estimates", {
    x <- ci_fixture()
    base <- pool_cluster_chisq(x, use_swain = FALSE)
    with_ci <- pool_cluster_chisq(x, use_swain = FALSE, rmsea_ci = TRUE)
    expect_equal(with_ci$rmsea, base$rmsea)
    expect_false(any(grepl("rmsea.ci", names(base))))
})
