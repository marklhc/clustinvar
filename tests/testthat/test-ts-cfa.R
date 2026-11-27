# Deterministic helpers for the internal one-series time-series CFA test.
ts_cfa_series <- function(n, p, factor_phi, resid_phi, seed = 1) {
    set.seed(seed)
    x <- matrix(stats::rnorm(n * (p + 1L)), n, p + 1L)
    phi <- c(factor_phi, rep_len(resid_phi, p))
    for (t in 2:n) {
        x[t, ] <- phi * x[t - 1L, ] + sqrt(1 - phi^2) * x[t, ]
    }
    y <- 0.8 * x[, 1L] + x[, -1L, drop = FALSE]
    colnames(y) <- paste0("y", seq_len(p))
    y
}

# Independent Gaussian population calculation: sum the lagged covariance
# contributions to the long-run covariance and project off the one-factor
# tangent space. `phi_resid` is the vector of residual AR coefficients.
ts_cfa_pop_weights <- function(lam, factor_phi, phi_resid) {
    p <- length(lam)
    S <- tcrossprod(lam) + diag(p)
    idx <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)
    moment_pairs <- function(C) {
        C[idx[, 1L], idx[, 1L]] * C[idx[, 2L], idx[, 2L]] +
            C[idx[, 1L], idx[, 2L]] * C[idx[, 2L], idx[, 1L]]
    }
    Gamma <- moment_pairs(S)
    for (h in seq_len(200L)) {
        Sh <- factor_phi^h * tcrossprod(lam) + diag(phi_resid^h)
        Bh <- moment_pairs(Sh)
        Gamma <- Gamma + Bh + t(Bh)
    }
    V <- solve(moment_pairs(S))
    d_lam <- vapply(seq_len(p), function(k) {
        e <- diag(p)[, k]
        (tcrossprod(e, lam) + tcrossprod(lam, e))[idx]
    }, numeric(nrow(idx)))
    d_theta <- vapply(seq_len(p), function(k) {
        M <- matrix(0, p, p)
        M[k, k] <- 1
        M[idx]
    }, numeric(nrow(idx)))
    Delta <- cbind(d_lam, d_theta)
    U <- V - V %*% Delta %*% solve(crossprod(Delta, V %*% Delta),
                                    crossprod(Delta, V))
    eig <- Re(eigen(U %*% Gamma, only.values = TRUE)$values)
    sort(eig, decreasing = TRUE)
}

ts_cfa_vech <- function(p) {
    which(lower.tri(matrix(0, p, p), diag = TRUE), arr.ind = TRUE)
}

ts_cfa_six_indicator_fit <- function(y = ts_cfa_series(100, 6, .7, .5)) {
    clustinvar:::.ts_cfa_test(y, seq_len(nrow(y)), gamma = "hannan_bartlett",
                             lag = 6, return_lavaan = TRUE)
}

test_that("vech indexing and cross-product columns follow lavaan order", {
    set.seed(101)
    y <- ts_cfa_series(12, 4, .5, .3)
    yc <- sweep(y, 2L, colMeans(y), "-")
    S <- crossprod(yc) / nrow(yc)
    idx <- clustinvar:::.ts_cfa_vech_index(4)
    expect_equal(idx, ts_cfa_vech(p = 4))
    expect_equal(S[idx], as.numeric(lavaan::lav_matrix_vech(S)))
    W <- sweep(yc[, idx[, 1L], drop = FALSE] * yc[, idx[, 2L], drop = FALSE],
                2L, S[idx], "-")
    for (k in c(1L, 5L, 10L)) {
        expect_equal(W[, k], yc[, idx[k, 1L]] * yc[, idx[k, 2L]] - S[idx[k, 1L], idx[k, 2L]],
                     tolerance = 1e-12)
    }
})

test_that("indicator order does not change the fit statistics", {
    y <- ts_cfa_series(80, 5, .6, .4, seed = 105)
    y <- sweep(y, 2L, c(.7, 1.2, 1.6, .8, 2), "*")
    perm <- c(3L, 1L, 5L, 2L, 4L)
    time <- seq_len(nrow(y))
    base <- clustinvar:::.ts_cfa_test(y, time, gamma = "hannan_bartlett", lag = 4)
    permuted <- clustinvar:::.ts_cfa_test(y[, perm, drop = FALSE], time,
                                            gamma = "hannan_bartlett", lag = 4)
    expect_identical(base$status, "ok")
    expect_identical(permuted$status, "ok")
    expect_equal(permuted$tests$df, base$tests$df)
    expect_equal(permuted$tests$chisq, base$tests$chisq, tolerance = 1e-6)
    expect_equal(permuted$tests$chisq.sb, base$tests$chisq.sb, tolerance = 1e-6)
    expect_equal(permuted$tests$chisq.ss, base$tests$chisq.ss, tolerance = 1e-6)
})

test_that("data frames are accepted with the same moments", {
    y <- ts_cfa_series(60, 4, .5, .3, seed = 106)
    time <- seq_len(nrow(y))
    as_frame <- as.data.frame(y)
    matrix_fit <- clustinvar:::.ts_cfa_test(y, time, gamma = "hannan_bartlett", lag = 3)
    frame_fit <- clustinvar:::.ts_cfa_test(as_frame, time,
                                           gamma = "hannan_bartlett", lag = 3)
    expect_identical(frame_fit$status, "ok")
    expect_equal(frame_fit$tests$chisq, matrix_fit$tests$chisq, tolerance = 1e-10)
    expect_equal(frame_fit$tests$chisq.sb, matrix_fit$tests$chisq.sb,
                 tolerance = 1e-10)
})

test_that("quadratic-spectral HAC matches sandwich::lrvar", {
    testthat::skip_if_not_installed("sandwich")
    y <- ts_cfa_series(100, 6, .7, .5, seed = 804001)
    res <- clustinvar:::.ts_cfa_test(y, seq_len(nrow(y)), gamma = "hac_qs")
    expect_identical(res$status, "ok")

    yc <- sweep(y, 2L, colMeans(y), "-")
    S <- crossprod(yc) / nrow(yc)
    idx <- clustinvar:::.ts_cfa_vech_index(ncol(y))
    W <- sweep(yc[, idx[, 1L], drop = FALSE] * yc[, idx[, 2L], drop = FALSE],
                2L, S[idx], "-")
    automatic <- nrow(yc) * sandwich::lrvar(
        W, type = "Andrews", kernel = "Quadratic Spectral",
        prewhite = FALSE, adjust = TRUE
    )
    explicit <- nrow(yc) * sandwich::lrvar(
        W, type = "Andrews", kernel = "Quadratic Spectral",
        prewhite = FALSE, adjust = TRUE, bw = res$tests$bandwidth
    )
    expect_equal(res$gamma, automatic, tolerance = 1e-10)
    expect_equal(res$gamma, explicit, tolerance = 1e-10)
    expect_equal(
        res$tests$bandwidth,
        sandwich::bwAndrews(W, kernel = "Quadratic Spectral",
                            prewhite = 0L, approx = "AR(1)"),
        tolerance = 1e-10
    )
})

test_that("Gaussian Hannan long-run covariance matches an explicit loop", {
    y <- ts_cfa_series(30, 4, .5, .3, seed = 103)
    yc <- sweep(y, 2L, colMeans(y), "-")
    idx <- clustinvar:::.ts_cfa_vech_index(4)
    for (lag in c(1L, 3L)) {
        actual <- clustinvar:::.ts_cfa_gamma_hannan(yc, lag, idx)
        Tn <- nrow(yc)
        moment_pairs <- function(C) {
            C[idx[, 1L], idx[, 1L]] * C[idx[, 2L], idx[, 2L]] +
                C[idx[, 1L], idx[, 2L]] * C[idx[, 2L], idx[, 1L]]
        }
        expected <- moment_pairs(crossprod(yc) / Tn)
        if (lag > 0L) {
            for (h in seq_len(lag)) {
                Ch <- crossprod(yc[(h + 1L):Tn, , drop = FALSE],
                                yc[seq_len(Tn - h), , drop = FALSE]) / Tn
                Bh <- moment_pairs(Ch)
                expected <- expected + (1 - h / (lag + 1)) * (Bh + t(Bh))
            }
        }
        expect_equal(actual, expected, tolerance = 1e-10)
    }
})

test_that("Hannan lag zero matches direct Gaussian moments by quadrature", {
    y <- ts_cfa_series(60, 4, .5, .3, seed = 106)
    n <- nrow(y)
    S <- stats::cov(y) * ((n - 1) / n)
    # Three-point normal quadrature is exact through degree five in each
    # independent standard normal coordinate, including all product moments.
    grid <- as.matrix(expand.grid(rep(list(1:3), ncol(y))))
    z <- matrix(c(-sqrt(3), 0, sqrt(3))[grid], nrow(grid)) %*% chol(S)
    w <- apply(matrix(c(1, 4, 1)[grid] / 6, nrow(grid)), 1L, prod)
    products <- t(apply(z, 1L, function(x) {
        as.numeric(lavaan::lav_matrix_vech(tcrossprod(x)))
    }))
    mu <- as.numeric(crossprod(w, products))
    expected <- crossprod(products * sqrt(w)) - tcrossprod(mu)
    res <- clustinvar:::.ts_cfa_test(y, seq_len(n), "hannan_bartlett", lag = 0)
    expect_identical(res$status, "ok")
    expect_equal(unname(res$gamma), expected, tolerance = 1e-10)
})

test_that("lavaan consumes the supplied long-run covariance", {
    y <- ts_cfa_series(100, 6, .7, .5)
    res <- ts_cfa_six_indicator_fit(y)
    expect_identical(res$status, "ok")
    expect_identical(dim(res$ugamma), c(21L, 21L))
    expect_equal(qr(res$ugamma, tol = 1e-8)$rank, res$tests$df)
    expect_equal(unname(lavaan::lavInspect(res$fit, "gamma")), unname(res$gamma),
                 tolerance = 1e-8)
    expect_equal(res$tests$chisq.sb, res$tests$chisq / res$tests$c.sb,
                 tolerance = 1e-8)
    expect_equal(res$tests$chisq.ss,
                 res$tests$chisq / res$tests$c.ss + res$tests$shift.ss,
                 tolerance = 1e-8)
    expect_equal(lavaan::lavInspect(res$fit, "test")$satorra.bentler$scaled.test.stat,
                 res$tests$chisq, tolerance = 1e-8)
    expect_equal(lavaan::lavInspect(res$fit, "test")$scaled.shifted$scaled.test.stat,
                 res$tests$chisq, tolerance = 1e-8)

    yc <- sweep(y, 2L, colMeans(y), "-")
    S <- crossprod(yc) / nrow(yc)
    dimnames(S) <- list(colnames(y), colnames(y))
    doubled <- lavaan::cfa(
        "tsf =~ y1 + y2 + y3 + y4 + y5 + y6",
        sample.cov = S,
        sample.nobs = nrow(y),
        sample.cov.rescale = FALSE, estimator = "ML", likelihood = "normal",
        meanstructure = FALSE, std.lv = TRUE, information = "expected",
        se = "none", baseline = FALSE,
        test = c("satorra.bentler", "scaled.shifted"),
        NACOV = 2 * res$gamma
    )
    expect_equal(lavaan::lavInspect(doubled, "test")$standard$stat,
                 res$tests$chisq, tolerance = 1e-8)
    expect_equal(lavaan::lavInspect(doubled, "test")$satorra.bentler$scaling.factor,
                 2 * res$tests$c.sb, tolerance = 1e-6)
})

test_that("Gaussian population weights match known scaling identities", {
    lam <- c(.7, .9, .6, .8)
    p <- length(lam)
    iid <- ts_cfa_pop_weights(lam, 0, rep(0, p))
    factor_only <- ts_cfa_pop_weights(lam, .7, rep(0, p))
    single_resid <- ts_cfa_pop_weights(lam, .7, c(.5, 0, 0, 0))
    common_5 <- ts_cfa_pop_weights(lam, .7, rep(.5, p))
    common_7 <- ts_cfa_pop_weights(lam, .7, rep(.7, p))
    hetero <- ts_cfa_pop_weights(lam, .7, seq(.2, .8, length.out = p))

    expect_equal(iid[1:2], c(1, 1), tolerance = 1e-6)
    expect_equal(factor_only[1:2], c(1, 1), tolerance = 1e-6)
    expect_equal(single_resid[1:2], c(1, 1), tolerance = 1e-6)
    expect_equal(common_5[1:2], rep(5 / 3, 2), tolerance = 1e-6)
    expect_equal(common_7[1:2], rep((1 + .7^2) / (1 - .7^2), 2), tolerance = 1e-6)
    expect_gt(max(hetero[1:2]) - min(hetero[1:2]), .05)
})

test_that("invalid long-run covariance matrices are rejected", {
    p <- 4
    m <- p * (p + 1L) / 2L
    expect_false(clustinvar:::.ts_cfa_check_gamma(diag(m + 1L), p)$ok)
    expect_false(clustinvar:::.ts_cfa_check_gamma(matrix(NA_real_, m, m), p)$ok)
    bad <- diag(m)
    bad[1, 2] <- 1
    expect_false(clustinvar:::.ts_cfa_check_gamma(bad, p)$ok)
    indefinite <- diag(m)
    indefinite[1, 1] <- -1
    expect_false(clustinvar:::.ts_cfa_check_gamma(indefinite, p)$ok)
    expect_true(clustinvar:::.ts_cfa_check_gamma(diag(m), p)$ok)
})

test_that("an invalid projection never reports either correction", {
    res <- ts_cfa_six_indicator_fit()
    tests <- lavaan::lavInspect(res$fit, "test")
    df <- tests$standard$df
    expect_equal(df, 9)
    projected <- diag(c(rep(1, 9), rep(0, 12)))
    indefinite <- complex_weights <- projected
    indefinite[1, 1] <- -1
    complex_weights[1, 2] <- -1
    complex_weights[2, 1] <- 1
    expect_equal(qr(indefinite)$rank, df)
    expect_equal(qr(complex_weights)$rank, df)

    cases <- list(NULL, diag(9), diag(21), indefinite, complex_weights)
    notes <- c("unavailable", "wrong dimensions", "has rank 21",
               "materially indefinite", "complex weights")
    for (i in seq_along(cases)) {
        row <- clustinvar:::.ts_cfa_row(
            tests = tests, n = 100, p = 6, df = df, gamma = "hannan_bartlett",
            bandwidth = NA_real_, lag = 6L, converged = TRUE, admissible = TRUE,
            ugamma = cases[[i]], corrected = TRUE, cov_note = NULL
        )
        expect_identical(row$status, "correction_unavailable")
        expect_equal(row$chisq, res$tests$chisq)
        expect_equal(row$pvalue, res$tests$pvalue)
        expect_true(all(is.na(row[c("chisq.sb", "pvalue.sb", "chisq.ss", "pvalue.ss")])))
        expect_match(row$note, notes[i])
    }
})

test_that("failure of one correction leaves the other family reportable", {
    res <- ts_cfa_six_indicator_fit()
    records <- lavaan::lavInspect(res$fit, "test")
    fields <- list(satorra.bentler = c("chisq.sb", "pvalue.sb"),
                   scaled.shifted = c("chisq.ss", "pvalue.ss"))
    notes <- c("Satorra-Bentler", "scaled-shifted")
    for (i in seq_along(fields)) {
        tests <- records
        tests[[names(fields)[i]]]$scaling.factor <- NA_real_
        row <- clustinvar:::.ts_cfa_row(
            tests = tests, n = 100, p = 6, df = records$standard$df,
            gamma = "hannan_bartlett", bandwidth = NA_real_, lag = 6L,
            converged = TRUE, admissible = TRUE, ugamma = res$ugamma,
            corrected = TRUE, cov_note = NULL
        )
        expect_identical(row$status, "correction_unavailable")
        expect_match(row$note, notes[i])
        expect_true(all(is.na(row[fields[[i]]])))
        other <- fields[[3L - i]]
        expect_equal(row[other], res$tests[other])
    }
})

test_that("a failed corrected fit falls back to raw ML without returning NACOV", {
    real_fit <- clustinvar:::.ts_cfa_fit
    local_mocked_bindings(.ts_cfa_fit = function(S, n, model, Gamma) {
        if (!is.null(Gamma)) return(simpleError("injected corrected fit failure"))
        real_fit(S, n, model, NULL)
    })
    y <- ts_cfa_series(100, 6, .7, .5)
    res <- clustinvar:::.ts_cfa_test(
        y, seq_len(nrow(y)), "hannan_bartlett", lag = 6, return_lavaan = TRUE
    )
    expect_identical(res$status, "correction_unavailable")
    expect_match(res$message, "corrected CFA fit failed")
    expect_true(res$tests$converged && res$tests$admissible)
    expect_s4_class(res$fit, "lavaan")
    standard <- lavaan::lavInspect(res$fit, "test")$standard
    expect_true(is.finite(res$tests$chisq) && is.finite(res$tests$pvalue))
    expect_equal(res$tests$chisq, standard$stat)
    expect_true(all(is.na(res$tests[c("chisq.sb", "pvalue.sb", "chisq.ss", "pvalue.ss")])))
    expect_null(res$gamma)
    expect_null(res$ugamma)
})

test_that("a converged fit that fails lavaan's post-check is inadmissible", {
    # Match a positive definite covariance with a negative unique variance.
    S <- matrix(.64, 4, 4) + diag(c(-.15, 1, 1, 1))
    n <- 16L
    y <- sqrt(n) * qr.Q(qr(stats::contr.helmert(n)[, 1:4])) %*% chol(S)
    colnames(y) <- paste0("y", 1:4)
    expect_warning(
        res <- clustinvar:::.ts_cfa_test(
            y, seq_len(n), "hannan_bartlett", lag = 0, return_lavaan = TRUE
        ),
        "variances are negative"
    )
    expect_identical(res$status, "inadmissible")
    expect_match(res$message, "inadmissible")
    expect_true(res$tests$converged)
    expect_false(res$tests$admissible)
    expect_true(all(is.na(res$tests[c("chisq", "pvalue", "chisq.sb", "pvalue.sb",
                                    "chisq.ss", "pvalue.ss")])))
    expect_equal(unname(lavaan::lavInspect(res$fit, "gamma")), unname(res$gamma))
})

test_that("failure of both fits reports fit_error", {
    local_mocked_bindings(.ts_cfa_fit = function(...) simpleError("injected fit failure"))
    y <- ts_cfa_series(100, 6, .7, .5)
    res <- clustinvar:::.ts_cfa_test(
        y, seq_len(nrow(y)), "hannan_bartlett", lag = 6, return_lavaan = TRUE
    )
    expect_identical(res$status, "fit_error")
    expect_match(res$message, "CFA fit failed")
    expect_false(res$tests$converged)
    expect_false(res$tests$admissible)
    expect_true(all(is.na(res$tests[c("chisq", "pvalue", "chisq.sb", "pvalue.sb",
                                    "chisq.ss", "pvalue.ss")])))
    expect_null(res$fit)
    expect_null(res$gamma)
    expect_null(res$ugamma)
})

test_that("quadratic-spectral HAC reports when sandwich is missing", {
    skip_if(requireNamespace("sandwich", quietly = TRUE), "sandwich is installed")
    y <- ts_cfa_series(30, 4, .5, .3)
    expect_error(clustinvar:::.ts_cfa_test(y, seq_len(nrow(y)), "hac_qs"),
                 "requires the `sandwich` package")
})

test_that("invalid inputs are rejected", {
    y <- ts_cfa_series(30, 4, .5, .3)
    time <- seq_len(nrow(y))
    expect_error(clustinvar:::.ts_cfa_test(y, time + (time > 10)), "gaps")
    expect_error(clustinvar:::.ts_cfa_test(y, matrix(time)), "numeric vector")
    bad_syntax <- y
    colnames(bad_syntax)[1L] <- "x + z"
    expect_error(clustinvar:::.ts_cfa_test(bad_syntax, time), "identifiers")
    expect_error(clustinvar:::.ts_cfa_test(y, time, gamma = "hac_qs", lag = 1),
                 "only used with")
    expect_error(clustinvar:::.ts_cfa_test(y, time, gamma = "unknown"),
                 "hac_qs.*hannan_bartlett")
    expect_error(clustinvar:::.ts_cfa_test(y, time, gamma = "hannan_bartlett",
                                            bandwidth = 1),
                 "only used with")
    expect_error(clustinvar:::.ts_cfa_test(y, time, gamma = "hannan_bartlett",
                                            lag = -1),
                 "between 0 and")
    expect_error(clustinvar:::.ts_cfa_test(y, time, gamma = "hannan_bartlett",
                                            lag = nrow(y)),
                 "between 0 and")
    expect_error(clustinvar:::.ts_cfa_test(y, time, gamma = "hannan_bartlett",
                                            lag = 1.5),
                 "between 0 and")
    expect_error(clustinvar:::.ts_cfa_test(y, time, bandwidth = -1),
                 "finite positive")
    expect_error(clustinvar:::.ts_cfa_test(y, time, bandwidth = 1:2),
                 "finite positive")
    for (bandwidth in list(0, "1", Inf, NA_real_)) {
        expect_error(clustinvar:::.ts_cfa_test(y, time, bandwidth = bandwidth),
                     "finite positive")
    }
    for (lag in list("1", Inf, NA_real_, 1:2)) {
        expect_error(clustinvar:::.ts_cfa_test(y, time, "hannan_bartlett", lag = lag),
                     "between 0 and")
    }
    expect_error(clustinvar:::.ts_cfa_test(y, time, return_lavaan = NA),
                 "TRUE or FALSE")

    bad_time <- time
    bad_time[3] <- bad_time[2]
    expect_error(clustinvar:::.ts_cfa_test(y, bad_time), "consecutive")
    expect_error(clustinvar:::.ts_cfa_test(y, time[-1]), "one value per row")
    expect_error(clustinvar:::.ts_cfa_test(y, rev(time)), "consecutive")

    bad_names <- y
    colnames(bad_names)[2] <- colnames(bad_names)[1]
    expect_error(clustinvar:::.ts_cfa_test(bad_names, time), "unique")
    colnames(bad_names) <- NULL
    expect_error(clustinvar:::.ts_cfa_test(bad_names, time), "column names")

    missing <- y
    missing[2, 2] <- NA_real_
    expect_error(clustinvar:::.ts_cfa_test(missing, time), "finite")
    nonfinite <- y
    nonfinite[2, 2] <- Inf
    expect_error(clustinvar:::.ts_cfa_test(nonfinite, time), "finite")

    expect_error(clustinvar:::.ts_cfa_test(y[, 1:3, drop = FALSE], time),
                 "at least four")
    singular <- y
    singular[, 4] <- singular[, 1]
    expect_error(clustinvar:::.ts_cfa_test(singular, time), "positive definite")
    expect_error(clustinvar:::.ts_cfa_test("not data", time), "matrix or data frame")
})
