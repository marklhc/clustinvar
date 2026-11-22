fit_fiml_sb_fixture <- function(data, missing = "ml", test = "standard", ...) {
    lavaan::cfa(
        "f =~ x1 + x2 + x3 + x4 + x5", data = data, missing = missing,
        meanstructure = TRUE, likelihood = "normal", se = "none",
        test = test, information = "expected", h1.information = "structured",
        omega.information = "expected", omega.h1.information = "unstructured",
        omega.h1.information.meat = "unstructured", ...
    )
}

test_that("FIML SB-type correction agrees with both complete-data benchmarks", {
    dat <- lavaan::HolzingerSwineford1939
    fit <- fit_fiml_sb_fixture(dat)
    actual <- fiml_sb(fit, swain_correction = FALSE)
    for (family in c("satorra.bentler", "yuan.bentler")) {
        benchmark <- fit_fiml_sb_fixture(dat, "listwise", family)
        ref <- lavaan::lavInspect(benchmark, "test")[[family]]
        expect_equal(actual$chisq.sb.fiml, as.numeric(ref$stat), tolerance = 1e-8)
        expect_equal(actual$c.sb.fiml, as.numeric(ref$scaling.factor), tolerance = 1e-8)
    }
    expect_false("c.swain" %in% names(actual))
})

test_that("partial-item FIML uses the expected/structured trace and retained N for Swain", {
    dat <- lavaan::HolzingerSwineford1939
    dat$x2[seq(1, 150, by = 2)] <- NA_real_
    dat[1L, paste0("x", 1:5)] <- NA_real_
    fit <- suppressWarnings(fit_fiml_sb_fixture(dat))
    opts <- lavaan::lavInspect(fit, "options")
    actual <- fiml_sb(fit)
    expect_identical(lavaan::lavInspect(fit, "options"), opts)

    # Independent implementation of Eq. 37: lavaan's YB trace routine
    # uses the same matrices under these explicitly matched options.
    yb <- suppressWarnings(fit_fiml_sb_fixture(dat, test = "yuan.bentler"))
    reference <- lavaan::lavInspect(yb, "test")[["yuan.bentler"]]
    expect_equal(actual$trace.u.omega, as.numeric(reference$trace.UGamma), tolerance = 1e-8)
    expect_equal(actual$chisq.sb.fiml, as.numeric(reference$stat), tolerance = 1e-8)
    expect_equal(actual$df, reference$df)
    expect_equal(actual$n, nrow(dat) - 1)
    expect_gt(actual$n, sum(complete.cases(dat[paste0("x", 1:5)])))

    swain <- .swain_correction_factor(actual$df, actual$n, 5)
    expect_equal(actual$c.swain, swain)
    expect_equal(actual$chisq.sb.fiml.swain, actual$chisq.sb.fiml * swain)
    expect_equal(actual$pvalue.sb.fiml.swain,
                 pchisq(actual$chisq.sb.fiml.swain, actual$df, lower.tail = FALSE))
})

test_that("FIML SB diagnostic has a narrow scope and no pooling representation", {
    expect_error(.fiml_sb_internals(package_version("0.6-19")), "Update lavaan")
    dat <- lavaan::HolzingerSwineford1939
    listwise <- fit_fiml_sb_fixture(dat, missing = "listwise")
    expect_error(fiml_sb(listwise), 'missing = "ml"', fixed = TRUE)
    fit <- fit_fiml_sb_fixture(dat)
    expect_error(fiml_sb(fit, NA), "must be TRUE or FALSE")
    expect_error(pool_cluster_chisq(fiml_sb(fit)), "chi-square")
    expect_error(pool_cluster_chisq(fiml_sb(fit), chisq_col = "chisq.sb.fiml"),
                 "chisq_col")

    same <- lavaan::cfa("f =~ x1 + a*x2 + a*x3 + x4 + x5",
                        data = dat, missing = "ml", se = "none")
    expect_error(fiml_sb(same), "constrained")
    plugin <- fit_fiml_sb_fixture(dat, do.fit = FALSE)
    expect_error(fiml_sb(plugin), "converged")
})

test_that("finite free-parameter bounds and untrustworthy H0 convergence are rejected", {
    dat <- lavaan::HolzingerSwineford1939
    pt <- lavaan::parTable(fit_fiml_sb_fixture(dat))
    idx <- pt$op == "=~" & pt$rhs == "x2"
    pt$upper <- rep(Inf, nrow(pt))
    pt$upper[idx] <- .2
    bounded <- lavaan::cfa(pt, dat, missing = "ml", se = "none")
    expect_true(lavaan::lavInspect(bounded, "converged"))
    expect_equal(lavaan::parTable(bounded)$est[idx], .2, tolerance = 1e-8)
    expect_error(fiml_sb(bounded), "bounded")

    forced <- suppressWarnings(fit_fiml_sb_fixture(
        dat, optim.force.converged = TRUE, optim.attempts = 1,
        control = list(iter.max = 1)
    ))
    expect_true(lavaan::lavInspect(forced, "converged"))
    expect_match(forced@optim$warn.txt, "NOT been found")
    expect_error(fiml_sb(forced), "H0 convergence")
    forced@Options$optim.force.converged <- FALSE
    expect_error(fiml_sb(forced), "optimizer reported")

    old <- fit_fiml_sb_fixture(dat)
    old@version <- "0.7-2"
    expect_error(fiml_sb(old), "Refit with the installed lavaan version")
})

test_that("saturated H1 EM exhaustion invalidates even an apparently converged fit", {
    dat <- lavaan::HolzingerSwineford1939
    dat$x2[1:210] <- NA_real_
    bad <- NULL
    expect_warning(bad <- fit_fiml_sb_fixture(
        dat, em.h1.args = list(max_iter = 10, acceleration = "none", tol = 1e-10)
    ), "Maximum number of iterations")
    expect_true(lavaan::lavInspect(bad, "converged"))
    expect_error(fiml_sb(bad), "Cannot verify saturated H1 estimation")
    silent_bad <- fit_fiml_sb_fixture(
        dat, warn = FALSE,
        em.h1.args = list(max_iter = 10, acceleration = "none", tol = 1e-10,
                          warn = FALSE)
    )
    expect_error(fiml_sb(silent_bad), "Maximum number of iterations")
    good <- fit_fiml_sb_fixture(dat, em.h1.args = list(max_iter = 1000, tol = 1e-10))
    expect_true(is.finite(fiml_sb(good)$chisq.sb.fiml))
})

test_that("mean restrictions suppress only Swain", {
    dat <- lavaan::HolzingerSwineford1939
    fit <- lavaan::sem("x1 ~~ x2; x1 ~ 0*1; x2 ~ 1", dat, missing = "ml",
                       se = "none")
    sb <- fiml_sb(fit, swain_correction = FALSE)
    both <- fiml_sb(fit)
    expect_equal(sb$df, 1)
    expect_true(is.finite(sb$chisq.sb.fiml))
    expect_equal(both[names(sb)], sb)
    expect_setequal(setdiff(names(both), names(sb)),
                    c("c.swain", "chisq.sb.fiml.swain", "pvalue.sb.fiml.swain"))
    expect_true(all(is.na(both[c("c.swain", "chisq.sb.fiml.swain",
                               "pvalue.sb.fiml.swain")])))
})

test_that("coupled mean and covariance restrictions keep Swain unavailable", {
    dat <- lavaan::HolzingerSwineford1939[, c("school", paste0("x", 1:5))]
    coupled <- paste0(
        "f =~ x1 + x2 + x3 + x4 + x5\n",
        "x1 ~ 0*1\nx2 ~ 0*1\nf ~ 1"
    )
    # Total df 6 is split into 5 covariance df and 1 mean df, so the
    # covariance-only Swain factor is unavailable even though the marginal
    # mean Jacobian has full rank.
    got <- cluster_fit(dat, "school", coupled, test = "fiml.sb", warn = FALSE)
    expect_true(all(got$df == 6))
    expect_true(all(is.na(got$c.swain) & is.na(got$chisq.sb.fiml.swain)))
    expect_true(all(is.finite(got$chisq.sb.fiml) & got$admissible))
    scaled <- dat
    scaled$x2 <- scaled$x2 * .1
    got_scaled <- cluster_fit(scaled, "school", coupled, test = "fiml.sb",
                              warn = FALSE)
    expect_true(all(got_scaled$df == 6))
    expect_true(all(is.na(got_scaled$c.swain)))

    # A covariance-only control with saturated means has a finite Swain factor
    # that does not depend on the scale of an indicator.
    control <- "f =~ x1 + x2 + x3 + x4 + x5\nf ~~ 1*f"
    plain <- cluster_fit(dat, "school", control, test = "fiml.sb", warn = FALSE)
    scaled_control <- cluster_fit(scaled, "school", control, test = "fiml.sb",
                                  warn = FALSE)
    expect_true(all(is.finite(plain$c.swain)))
    expect_equal(scaled_control$c.swain, plain$c.swain)
    expect_equal(scaled_control$df, plain$df)
})

test_that("two-pattern normal likelihood gives an independent matrix and Swain oracle", {
    dat <- lavaan::HolzingerSwineford1939[1:80, c("x1", "x2")]
    dat$x2[seq(2, 70, 2)] <- NA_real_
    dat <- rbind(dat, c(NA_real_, NA_real_))
    fit <- suppressWarnings(lavaan::sem(
        "x1 ~~ 0*x2; x1 ~ 1; x2 ~ 1", dat, missing = "ml", se = "none",
        em.h1.args = list(tol = 1e-12)
    ))
    got <- fiml_sb(fit)

    # Factorize f(x,y) as f(x) f(y|x). X is always observed among
    # retained rows; the Y|X regression uses only the paired observations.
    x <- dat$x1[!is.na(dat$x1)]
    y <- dat$x2[!is.na(dat$x1)]
    paired <- !is.na(y)
    n <- length(x)
    v <- function(z) mean((z - mean(z))^2)
    reg <- stats::lm(y[paired] ~ x[paired])
    alpha <- unname(stats::coef(reg)[1])
    beta <- unname(stats::coef(reg)[2])
    mu0 <- c(mean(x), mean(y[paired]))
    mu1 <- c(mean(x), alpha + beta * mean(x))
    s0 <- diag(c(v(x), v(y[paired])))
    s1 <- matrix(c(v(x), beta * v(x), beta * v(x),
                   beta^2 * v(x) + mean(stats::residuals(reg)^2)), 2)

    # Coordinates (mu_x, mu_y, var_x, cov_xy, var_y); take the
    # corresponding derivatives of the observed marginal normal density.
    basis <- list(diag(c(1, 0)), matrix(c(0, 1, 1, 0), 2), diag(c(0, 1)))
    moments <- function(mu, sigma) {
        info <- matrix(0, 5, 5)
        scores <- matrix(0, n, 5)
        loglik <- 0
        for (i in seq_len(n)) {
            z <- c(x[i], y[i])
            j <- which(!is.na(z))
            s <- sigma[j, j, drop = FALSE]
            k <- solve(s)
            r <- z[j] - mu[j]
            kr <- k %*% r
            info[j, j] <- info[j, j] + k
            scores[i, j] <- kr
            for (a in seq_len(3)) {
                sa <- basis[[a]][j, j, drop = FALSE]
                scores[i, a + 2L] <- (drop(crossprod(kr, sa %*% kr)) -
                                          sum(diag(k %*% sa))) / 2
                for (b in seq_len(3)) {
                    sb <- basis[[b]][j, j, drop = FALSE]
                    info[a + 2L, b + 2L] <- info[a + 2L, b + 2L] +
                        sum(diag(k %*% sa %*% k %*% sb)) / 2
                }
            }
            loglik <- loglik - (as.numeric(determinant(s, logarithm = TRUE)$modulus) +
                                    drop(crossprod(r, kr))) / 2
        }
        list(info = info / n, meat = crossprod(scores) / n, loglik = loglik)
    }
    h0 <- moments(mu0, s0)
    h1 <- moments(mu1, s1)
    inv <- solve(h1$info)
    omega <- inv %*% h1$meat %*% inv
    # Only cov_xy is restricted, so U has a single nonzero entry here.
    trace <- h0$info[4L, 4L] * omega[4L, 4L]
    stat <- 2 * (h1$loglik - h0$loglik) / trace
    # P=2, df=1: 2(2+1)/2 - 1 = 2 unrestricted covariance moments.
    q <- (sqrt(17) - 1) / 2
    swain <- 1 - (26 - q * (2 * q^2 + 3 * q - 1)) / (12 * n)
    expect_equal(got$n, n)
    expect_equal(got$df, 1)
    expect_equal(got$trace.u.omega, trace, tolerance = 1e-6)
    expect_equal(got$chisq.sb.fiml, stat, tolerance = 1e-6)
    expect_equal(got$c.swain, swain, tolerance = 1e-12)
    expect_equal(got$chisq.sb.fiml.swain, stat * swain, tolerance = 1e-6)
})

test_that("the missing-data calibration study varies replicates and applies 2 MCSE", {
    runner_path <- test_path("..", "..", "data-raw", "sim_fiml_sb_missing.R")
    skip_if_not(file.exists(runner_path),
                "Research runner is excluded from source-package builds")
    old <- Sys.getenv("FIML_SB_DEFINE_ONLY", unset = NA_character_)
    Sys.setenv(FIML_SB_DEFINE_ONLY = "true")
    on.exit(if (is.na(old)) {
        Sys.unsetenv("FIML_SB_DEFINE_ONLY")
    } else {
        Sys.setenv(FIML_SB_DEFINE_ONLY = old)
    }, add = TRUE)
    runner <- new.env(parent = globalenv())
    sys.source(runner_path, envir = runner)

    # lavaan restores the RNG state around a fit, so a shared seed would
    # generate the same dataset for every replicate. The study must use one
    # seed per replicate.
    cell <- runner$fiml_sb_cell(100, "complete", 4)
    expect_equal(cell$reps, 4)
    expect_gt(cell$mcse_mean_sb, 0)
    expect_true(cell$mean_raw > 0 && cell$mean_sb > 0)

    # The calibration rule is two Monte Carlo standard errors around .05.
    expect_true(runner$fiml_sb_calibrated(.05, .001))
    expect_true(runner$fiml_sb_calibrated(.049, .001))
    expect_false(runner$fiml_sb_calibrated(.09, .01))
})
