# Tests for cluster_lrt() (R/cluster-lrt.R).
#
# All fixtures use a 5-cluster data frame (n_j = 40 per cluster) with 6
# observed variables (P = 6) and two nested within-level CFA models:
#   m1 (restricted):   1 factor,  df = 9
#   m2 (unrestricted): 2 factors, df = 8
# so df.diff = 1 for every cluster.

# Hand-computed Swain (1975) correction factor, mirroring the formula in
# R/swain-correction.R. `n_eff` is the effective sample size: `n_j` under
# the normal likelihood, `n_j - 1` under the Wishart likelihood.
hand_c_swain <- function(df_j, n_eff, P) {
    cov_moments <- P * (P + 1) / 2
    q_cov <- cov_moments - df_j
    h_q <- (sqrt(1 + 8 * q_cov) - 1) / 2
    num_P <- P * (2 * P^2 + 3 * P - 1)
    num_q <- h_q * (2 * h_q^2 + 3 * h_q - 1)
    1 - (num_P - num_q) / (12 * df_j * n_eff)
}

test_that("Swain LRTs distinguish restricted from saturated means", {
    d <- lavaan::HolzingerSwineford1939
    d$id <- rep(1:3, length.out = nrow(d))
    model <- "f =~ x1 + x2 + x3 + x4 + x5"
    mean_restriction <- "x1 ~ 0*1"
    cov_restriction <- "x1 ~~ q*x1\nx2 ~~ q*x2"
    for (est in c("ML", "MLR")) {
        wishart <- est == "ML"
        fit <- function(...) {
            cluster_fit(d, "id", paste(c(model, ...), collapse = "\n"),
                        meanstructure = TRUE, estimator = est,
                        likelihood = if (wishart) "wishart" else "normal",
                        return_lavaan = TRUE, swain_correction = FALSE, warn = FALSE)
        }
        unrestricted <- fit()
        mean_only <- fit(mean_restriction)
        cov_only <- fit(cov_restriction)
        blocked <- cluster_lrt(mean_only, unrestricted)
        for (j in as.character(blocked$cluster)) {
            direct <- lavaan::lavTestLRT(cluster_lavaan_fits(mean_only)[[j]],
                                        cluster_lavaan_fits(unrestricted)[[j]])
            i <- match(j, blocked$cluster)
            expect_equal(blocked$chisq.diff[i], tail(direct[["Chisq diff"]], 1))
            expect_equal(blocked$pvalue[i], tail(direct[["Pr(>Chisq)"]], 1))
        }
        expect_equal(blocked$df.diff, rep(1, 3))
        expect_true(all(is.na(blocked$chisq.diff.swain) & is.na(blocked$pvalue.swain)))
        expect_true(all(grepl("restrictions on the observed means", blocked$note)))
        expect_error(pool_cluster_chisq(blocked), "use_swain = FALSE")
        expect_equal(pool_cluster_chisq(blocked, use_swain = FALSE)$chisq.diff.pooled,
                     sum(blocked$chisq.diff))

        positive <- cluster_lrt(cov_only, unrestricted)
        expect_equal(positive$df.diff, blocked$df.diff)
        expect_true(all(is.finite(positive$chisq.diff.swain)))
        expect_equal(positive$chisq.diff.swain, positive$chisq.diff *
                     hand_c_swain(1, positive$n_j - as.integer(wishart), 5))
    }
})

# Build the LRT fixture: one restricted (1-factor) and one unrestricted
# (2-factor) cluster_fit on the same data, both with return_lavaan = TRUE
# so cluster_lrt() can access the per-cluster lavaan objects.
# `likelihood = NULL` (default) exercises the package default ("wishart");
# pass "normal" to opt out.
lrt_fixture <- function(likelihood = NULL, estimator = NULL, test = NULL,
                        seed = 123, n_per = 40) {
    set.seed(seed)
    J <- 5
    clusters <- rep(1:J, each = n_per)
    y1 <- rnorm(J * n_per)
    y2 <- 0.8 * y1 + 0.6 * rnorm(J * n_per)
    y3 <- 0.7 * y1 + 0.7 * rnorm(J * n_per)
    y4 <- rnorm(J * n_per)
    y5 <- 0.8 * y4 + 0.6 * rnorm(J * n_per)
    y6 <- 0.7 * y4 + 0.7 * rnorm(J * n_per)
    dd <- data.frame(cluster = clusters, y1 = y1, y2 = y2, y3 = y3,
        y4 = y4, y5 = y5, y6 = y6)

    # 1 factor: df = 21 - 12 = 9 (restricted)
    m1 <- "f1 =~ y1 + y2 + y3 + y4 + y5 + y6"
    # 2 factors: df = 21 - 13 = 8 (unrestricted)
    m2 <- "f1 =~ y1 + y2 + y3\nf2 =~ y4 + y5 + y6"

    options <- list(
        cluster = "cluster",
        constraint = "none", return_lavaan = TRUE, warn = FALSE
    )
    if (!is.null(likelihood)) {
        options$likelihood <- likelihood
    }
    if (!is.null(estimator)) options$fit_function_args <- list(estimator = estimator)
    if (!is.null(test)) options$fit_function_args$test <- test
    test_fixture("lrt-pair", list(data = dd, models = c(m1, m2), options = options),
                 function() {
                     args <- c(list(dd), options)
                     list(
                         fit_1f = do.call(cluster_fit, c(args, list(model = m1))),
                         fit_2f = do.call(cluster_fit, c(args, list(model = m2)))
                     )
                 })
}

# Like lrt_fixture(), but forces a specific robust estimator (and optionally a
# robust test) so the estimator-compatibility guard in cluster_lrt() can be
# exercised. `seed`/`n_per` are exposed so a positive-control fixture with fully
# finite statistics can be built.
lrt_estimator_fixture <- function(estimator, test = NULL, seed = 123, n_per = 40) {
    lrt_fixture(estimator = estimator, test = test, seed = seed, n_per = n_per)
}

test_that("cluster_lrt basic LRT correctness", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    fx <- lrt_fixture()
    lrt <- cluster_lrt(fx$fit_1f, fx$fit_2f)

    expect_s3_class(lrt, "cluster_lrt")
    expect_s3_class(lrt, "data.frame")
    expect_equal(nrow(lrt), 5)
    expect_equal(lrt$cluster, as.character(1:5))
    expect_equal(lrt$n_j, rep(40L, 5))

    # One df apart: 1-factor (df = 9) vs 2-factor (df = 8)
    expect_equal(lrt$df.diff, rep(1L, 5))
    # The restricted model fits worse, so the difference statistic is positive
    expect_true(all(lrt$chisq.diff > 0))

    # pvalue is the chi-square tail probability of the difference
    expect_equal(
        lrt$pvalue,
        pchisq(lrt$chisq.diff, df = lrt$df.diff, lower.tail = FALSE),
        tolerance = 1e-8
    )

    # chisq.diff equals the difference of the per-cluster chi-squares
    # reported by the two cluster_fit objects
    expect_equal(
        lrt$chisq.diff,
        fx$fit_1f$chisq - fx$fit_2f$chisq,
        tolerance = 1e-6
    )
})

test_that("cluster_lrt nesting order auto-detection (argument order invariant)", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    fx <- lrt_fixture()

    lrt_a <- cluster_lrt(fx$fit_1f, fx$fit_2f)
    lrt_b <- cluster_lrt(fx$fit_2f, fx$fit_1f)

    # Reversing the argument order must not change the test:
    # the higher-df model is always treated as the restricted one
    expect_equal(lrt_a$chisq.diff, lrt_b$chisq.diff)
    expect_equal(lrt_a$df.diff, lrt_b$df.diff)
    expect_equal(lrt_a$pvalue, lrt_b$pvalue)
})

test_that("cluster_lrt Swain correction math", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    fx <- lrt_fixture()
    lrt <- cluster_lrt(fx$fit_1f, fx$fit_2f)

    P <- 6
    expect_false(anyNA(lrt$chisq.diff.swain))
    expect_false(anyNA(lrt$pvalue.swain))

    for (i in seq_len(nrow(lrt))) {
        # The default Wishart likelihood uses n_j - 1 as the effective n
        c_swain <- hand_c_swain(lrt$df.diff[i], lrt$n_j[i] - 1, P)
        expect_equal(
            lrt$chisq.diff.swain[i],
            lrt$chisq.diff[i] * c_swain,
            tolerance = 1e-8
        )
        expect_equal(
            lrt$pvalue.swain[i],
            pchisq(lrt$chisq.diff.swain[i], lrt$df.diff[i], lower.tail = FALSE),
            tolerance = 1e-8
        )
    }
})

test_that("cluster_lrt p-value adjustment (BH)", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    fx <- lrt_fixture()
    lrt <- cluster_lrt(fx$fit_1f, fx$fit_2f)

    expect_equal(
        lrt$pvalue.adj,
        p.adjust(lrt$pvalue, method = "BH"),
        tolerance = 1e-12
    )
    expect_equal(
        lrt$pvalue.swain.adj,
        p.adjust(lrt$pvalue.swain, method = "BH"),
        tolerance = 1e-12
    )
})

test_that("cluster_lrt uses (n_j - 1) Swain factor under the default Wishart likelihood", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # No explicit likelihood: the package default must be "wishart"
    fx <- lrt_fixture()
    expect_equal(attr(fx$fit_1f, "likelihood"), "wishart")
    expect_equal(attr(fx$fit_2f, "likelihood"), "wishart")

    lrt <- cluster_lrt(fx$fit_1f, fx$fit_2f)

    P <- 6
    ratio <- lrt$chisq.diff.swain / lrt$chisq.diff

    # df.diff = 1 and n_j = 40 for all clusters
    c_nm1 <- hand_c_swain(1, 40 - 1, P)
    c_n <- hand_c_swain(1, 40, P)

    # The factor uses n_j - 1 ...
    expect_equal(ratio, rep(c_nm1, 5), tolerance = 1e-8)
    # ... and is not the n_j-based factor
    expect_false(isTRUE(all.equal(ratio, rep(c_n, 5), tolerance = 1e-8)))
})

test_that("cluster_lrt Wishart chi-square diff is (n_j - 1)/n_j of the normal one", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    fx_w <- lrt_fixture()
    fx_n <- lrt_fixture("normal")
    expect_equal(attr(fx_n$fit_1f, "likelihood"), "normal")

    lrt_w <- cluster_lrt(fx_w$fit_1f, fx_w$fit_2f)
    lrt_n <- cluster_lrt(fx_n$fit_1f, fx_n$fit_2f)

    # These free-scale models have the same optimized discrepancy under both
    # covariance conventions, leaving only the N vs N-1 multiplier.
    expect_true(all(lrt_w$chisq.diff < lrt_n$chisq.diff))
    expect_equal(
        lrt_w$chisq.diff / lrt_n$chisq.diff,
        rep(39 / 40, 5),
        tolerance = 0.05
    )
})

test_that("cluster_lrt errors on mismatched likelihoods", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    fx_w <- lrt_fixture()
    fx_n <- lrt_fixture("normal")

    expect_error(
        cluster_lrt(fx_w$fit_1f, fx_n$fit_2f),
        "different likelihoods"
    )
})

test_that("cluster_lrt errors on mismatched likelihoods even when swain_correction = FALSE", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    fx_w <- lrt_fixture()
    fx_n <- lrt_fixture("normal")

    # The guard must run unconditionally: comparing chi-squares on the
    # Wishart (N-1) vs normal (N) basis is invalid regardless of Swain.
    expect_error(
        cluster_lrt(fx_w$fit_1f, fx_n$fit_2f, swain_correction = FALSE),
        "different likelihoods"
    )
})

test_that("cluster_lrt errors when models use different robust estimators", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    mlr <- lrt_estimator_fixture("MLR")
    mlm <- lrt_estimator_fixture("MLM")

    # Both are scaled (is_scaled = TRUE), so the scaled/unscaled guard passes;
    # the estimator-specific guard must still reject MLR vs MLM.
    for (swain in c(TRUE, FALSE)) {
        expect_error(
            cluster_lrt(mlr$fit_1f, mlm$fit_2f, swain_correction = swain),
            "different estimators or robust tests"
        )
    }

    # The signature helper distinguishes the two estimators...
    sig_mlr <- clustinvar:::.lrt_estimator_signature(cluster_lavaan_fits(mlr$fit_1f))
    sig_mlm <- clustinvar:::.lrt_estimator_signature(cluster_lavaan_fits(mlm$fit_1f))
    expect_false(identical(sig_mlr, sig_mlm))
    # ...but agrees within the same estimator across the nested pair.
    sig_mlr2 <- clustinvar:::.lrt_estimator_signature(cluster_lavaan_fits(mlr$fit_2f))
    expect_identical(sig_mlr, sig_mlr2)
})

test_that("cluster_lrt positive control and estimator/test guards", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # (a) A matching MLR pair (same estimator, same default robust test) is not
    #     rejected and yields finite LRT statistics on every cluster.
    pos <- lrt_estimator_fixture("MLR", seed = 2, n_per = 100)
    lrt <- cluster_lrt(pos$fit_1f, pos$fit_2f, swain_correction = FALSE)
    expect_equal(nrow(lrt), 5)
    expect_equal(lrt$df.diff, rep(1L, 5))
    expect_true(all(is.finite(lrt$chisq.diff)))
    expect_true(all(is.finite(lrt$pvalue)))

    # (b) The same original estimator (MLR) with different robust tests is
    #     rejected: the Satorra-Bentler and unscaled chi-square scales differ.
    sb <- lrt_estimator_fixture("MLR", test = "Satorra-Bentler")
    cs <- lrt_estimator_fixture("MLR", test = "chi-square")
    for (swain in c(TRUE, FALSE)) {
        expect_error(
            cluster_lrt(sb$fit_1f, cs$fit_2f, swain_correction = swain),
            "different estimators or robust tests"
        )
    }

    # (c) An unscaled (ML) vs scaled (MLM) pair reaches the scaled/unscaled
    #     guard before the estimator-specific one.
    ml <- lrt_estimator_fixture("ML")
    mlm <- lrt_estimator_fixture("MLM")
    expect_error(
        cluster_lrt(ml$fit_1f, mlm$fit_2f, swain_correction = FALSE),
        "scaled vs unscaled"
    )
})

test_that("cluster_lrt reports all clusters valid when both fits cover them", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    fx <- lrt_fixture()
    lrt <- cluster_lrt(fx$fit_1f, fx$fit_2f)

    expect_equal(nrow(lrt), 5)
    expect_equal(lrt$cluster, as.character(1:5))

    # Every cluster is present in both fits, so no row carries NA values
    valid_cols <- c(
        "n_j", "chisq.diff", "df.diff", "pvalue",
        "chisq.diff.swain", "pvalue.swain"
    )
    for (col in valid_cols) {
        expect_false(anyNA(lrt[[col]]), label = paste0("anyNA(", col, ")"))
    }

    # No diagnostics: note is the empty string on every row
    expect_equal(lrt$note, rep("", 5))
})

test_that("cluster_lrt swain_correction = FALSE drops .swain columns", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    fx <- lrt_fixture()
    lrt <- cluster_lrt(fx$fit_1f, fx$fit_2f, swain_correction = FALSE)

    expect_equal(
        names(lrt),
        c("cluster", "n_j", "chisq.diff", "df.diff", "pvalue", "pvalue.adj", "note")
    )
    expect_false(attr(lrt, "swain_correction"))
})

test_that("cluster_lrt adjust = NULL drops .adj columns", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    fx <- lrt_fixture()
    lrt <- cluster_lrt(fx$fit_1f, fx$fit_2f, adjust = NULL)

    expect_false(any(grepl("\\.adj$", names(lrt))))
    expect_true(all(c(
        "cluster", "n_j", "chisq.diff", "df.diff", "pvalue",
        "chisq.diff.swain", "pvalue.swain", "note"
    ) %in% names(lrt)))
    expect_null(attr(lrt, "adjust"))
})

test_that("pooled LRT RMSEA keeps the single-group normalization (Stage A sentinel)", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    # The pooled LRT RMSEA is based on the difference statistic and must NOT
    # gain the sqrt(J) multigroup multiplier that applies to absolute pooled
    # RMSEA. This sentinel pins the current behavior; do not update it when
    # absolute pooled RMSEA changes.

    # (a) Fixed-input sentinel on a plain data frame shaped like cluster_lrt
    #     output (deterministic, no lavaan dependence): J = 5 clusters,
    #     df.diff = 1 each -> pooled df = 5, N = 200 -> E = N - J = 195
    #     (plain frames retain the N - J convention). Pooled difference
    #     statistic T = 40. Single-group RMSEA = sqrt((40 - 5) / (5 * 195)) =
    #     sqrt(35/975), an independently computed constant. The J-multiplied
    #     value would be sqrt(5 * 35 / 975) and must differ.
    fixed <- data.frame(
        cluster = 1:5,
        n_j = rep(40, 5),
        chisq.diff = rep(8, 5),
        df.diff = rep(1, 5)
    )
    class(fixed) <- c("cluster_lrt", "data.frame")
    attr(fixed, "swain_correction") <- FALSE
    attr(fixed, "likelihood") <- "wishart"
    sentinel <- pool_cluster_chisq(fixed, use_swain = FALSE)
    expect_equal(sentinel$n_clusters, 5L)
    expect_equal(sentinel$df, 5)
    expect_equal(sentinel$rmsea, sqrt(35 / 975), tolerance = 1e-12)
    expect_equal(sentinel$rmsea, 0.189466186686, tolerance = 1e-11)
    expect_false(isTRUE(all.equal(sentinel$rmsea, sqrt(5 * 35 / 975), tolerance = 1e-8)))

    # (b) Runtime cross-check on the lavaan fixture: same formula with the
    #     observed pooled difference statistic.
    fx <- lrt_fixture()
    lrt <- cluster_lrt(fx$fit_1f, fx$fit_2f, swain_correction = FALSE)
    pooled <- pool_cluster_chisq(lrt, use_swain = FALSE)
    T <- pooled$chisq.diff.pooled
    expect_equal(pooled$n_clusters, 5L)
    expect_equal(pooled$df, 5)
    expect_equal(pooled$rmsea, sqrt(max(0, T - 5) / (5 * 195)), tolerance = 1e-10)
    rmsea_multigroup <- sqrt(5 * max(0, T - 5) / (5 * 195))
    expect_false(isTRUE(all.equal(pooled$rmsea, rmsea_multigroup, tolerance = 1e-8)))
})
