test_that("profile LR distinguishes roundoff from a materially negative difference", {
    tiny <- .profile_lr_test(2 - 1e-12, 2, 3)
    expect_identical(tiny$test$statistic, 0)
    expect_identical(tiny$test$p_value, 1)
    expect_null(tiny$note)
    scaled <- .profile_lr_test(2 - 7.1e-8, 2, 3, error_scale = 1e7)
    expect_identical(scaled$test$statistic, 0)
    expect_null(scaled$note)
    bad <- .profile_lr_test(1.999, 2, 3)
    expect_null(bad$test)
    expect_match(bad$note, "-0.001", fixed = TRUE)
    expect_equal(.profile_lr_test(3, 2, 3)$test$p_value,
                 pchisq(1, 3, lower.tail = FALSE))
})

test_that("large profile discrepancies do not multiply the sample-size allowance", {
    n <- 1e7
    tiny <- .profile_lr_test(n - 1e-7, n, 3, error_scale = n)
    expect_identical(tiny$test$statistic, 0)
    expect_null(tiny$note)

    bad <- .profile_lr_test(n - 2.2, n, 3, error_scale = n)
    expect_null(bad$test)
    expect_match(bad$note, "invalid discrepancy difference (-2.2)", fixed = TRUE)
})

test_that("identical cluster moments yield a near-zero profile LR for both models", {
    set.seed(1)
    n <- 200L
    z <- matrix(rnorm(4 * n), n, 4) + rnorm(n)
    colnames(z) <- paste0("y", 1:4)
    cfg <- cluster_fit(model = "f =~ y1 + y2 + y3 + y4",
        sample.cov = list(a = cov(z), b = cov(z)),
        sample.mean = list(a = colMeans(z), b = colMeans(z)),
        sample.nobs = rep(n, 2), return_lavaan = TRUE)
    methods <- list(cluster_metric, cluster_scalar)
    for (i in seq_along(methods)) {
        fit <- methods[[i]]
        without <- fit(cfg, marker = "y1", method = "profile", return_lavaan = FALSE)
        retained <- fit(cfg, marker = "y1", method = "profile", return_lavaan = TRUE)
        expect_identical(without$profile$status, "score_converged")
        expect_equal(without$profile$likelihood_ratio$statistic, 0, tolerance = 1e-8)
        expect_equal(without$profile$likelihood_ratio$df, 3 * i)
        expect_equal(without$profile$likelihood_ratio$p_value, 1)
        expect_equal(without$profile$likelihood_ratio, retained$profile$likelihood_ratio)
        expect_equal(without$common$final, retained$common$final)
        expect_true(lavaan::lavInspect(retained$lavaan_fits[[1]], "options")$baseline)
    }
})

test_that("profile LR tolerance scales with the underlying sample size", {
    a <- c(1, .8, .7, .9)
    S <- tcrossprod(a) + diag(c(.5, .4, .3, .6))
    dimnames(S) <- list(paste0("y", 1:4), paste0("y", 1:4))
    mu <- c(0, .2, .4, .6)
    names(mu) <- paste0("y", 1:4)
    n <- 1e7
    cfg <- cluster_fit(model = "f =~ y1 + y2 + y3 + y4",
        sample.cov = list(a = S, b = S), sample.mean = list(a = mu, b = mu),
        sample.nobs = rep(n, 2), return_lavaan = TRUE)
    for (fit in list(cluster_metric, cluster_scalar)) {
        out <- fit(cfg, marker = "y1", method = "profile", return_lavaan = FALSE)
        expect_identical(out$profile$status, "score_converged")
        expect_null(out$profile$likelihood_ratio_note)
        expect_equal(out$profile$likelihood_ratio$statistic, 0, tolerance = 1e-6)
    }
})

test_that("profile information agrees with the explicit Kronecker calculation", {
    K <- matrix(c(2, .1, .1, 1), 2)
    d <- list(diag(2), matrix(c(0, 1, 1, 0), 2), diag(c(0, 1)))
    D <- vapply(d, as.vector, numeric(4))
    expect_equal(.profile_cov_information(K, d, D), crossprod(D, (K %x% K) %*% D))
})

test_that("raw and scaled Swain corrections use their respective degrees of freedom", {
    input <- data.frame(n_j = 80, chisq = 8, df = 2, pvalue = .01, rmsea = .1,
        chisq.scaled = 6, df.scaled = 1.7, pvalue.scaled = .01)
    family <- .detect_chisq_family(names(input))
    out <- .apply_swain_correction(input, family, P = 4)
    raw <- 8 * .swain_correction_factor(2, 80, 4)
    expect_equal(out$chisq.swain, raw)
    expect_equal(out$chisq.scaled.swain, 6 * .swain_correction_factor(1.7, 80, 4))
    expect_equal(out$pvalue.swain, pchisq(raw, 2, lower.tail = FALSE))
    expect_equal(out$rmsea.swain, sqrt(max(0, (raw - 2) / (2 * 80))))
    pooled <- pool_cluster_chisq(out, chisq_col = "chisq")
    expect_equal(pooled$chisq.swain, raw)
    no_raw_df <- input[, setdiff(names(input), "df")]
    expect_false("chisq.swain" %in% names(.apply_swain_correction(no_raw_df, family, P = 4)))
})

test_that("MLMVS raw Swain pooling uses structural df", {
    set.seed(11)
    n <- 120L
    f <- rt(3 * n, 5)
    d <- data.frame(cluster = rep(1:3, each = n), y1 = f + rnorm(3 * n),
        y2 = .8 * f + rt(3 * n, 4), y3 = .7 * f + rnorm(3 * n),
        y4 = .9 * f + rnorm(3 * n))
    a <- cluster_fit(d, cluster = "cluster", model = "f =~ y1 + y2 + y3 + y4",
        estimator = "MLMVS", likelihood = "normal",
        fit_measures = c("chisq", "chisq.scaled", "rmsea"), adjust = NULL)
    expect_true(all(abs(a$df - a$df.scaled) > 1e-4))
    raw <- a$chisq * .swain_correction_factor(a$df, a$n_j, 4)
    expect_equal(a$chisq.swain, raw)
    expect_equal(a$pvalue.swain, pchisq(raw, a$df, lower.tail = FALSE))
    pooled <- pool_cluster_chisq(a, chisq_col = "chisq")
    expect_equal(pooled$chisq.swain, sum(raw))
    expect_equal(pooled$p.value, pchisq(sum(raw), sum(a$df), lower.tail = FALSE))
    uncorrected <- pool_cluster_chisq(a, chisq_col = "chisq", use_swain = FALSE)
    expect_equal(uncorrected$chisq, sum(a$chisq))
    expect_equal(uncorrected$df, sum(a$df))
    expect_equal(uncorrected$p.value,
                 pchisq(sum(a$chisq), sum(a$df), lower.tail = FALSE))
})

test_that("inadmissible moment fits populate both diagnostics", {
    S <- matrix(c(1, .7, .7, .7, 1, .2, .7, .2, 1), 3,
                dimnames = rep(list(paste0("y", 1:3)), 2))
    fit <- suppressWarnings(cluster_fit(model = "f =~ y1 + y2 + y3",
        sample.cov = S, sample.nobs = 200))
    expect_false(fit$admissible)
    expect_match(fit$note, "post-check failed")
    expect_identical(fit$note, fit$admissibility_note)
    expect_error(cluster_invariance(fit), "At least two clusters")
    expect_error(cluster_invariance(fit, clusters = "1"), "At least two selected clusters")
})
