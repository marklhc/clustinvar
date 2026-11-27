## Research-only timestamp-matched bootstrap; source after loading clustinvar.
## The clock and observation mask are fixed, and times and half-lives use the
## same units (hours for the Westhoff response schedule).

.westhoff_ct_static <- function(y) {
    colnames(y) <- paste0("y", 1:4)
    yc <- sweep(y, 2L, colMeans(y), "-")
    S <- crossprod(yc) / nrow(y)
    suppressWarnings(clustinvar:::.ts_cfa_fit(
        S, nrow(y), "tsf =~ y1 + y2 + y3 + y4"
    ))
}

.westhoff_ct_raw <- function(fit) {
    if (!inherits(fit, "lavaan")) return(NA_real_)
    test <- tryCatch({
        if (isTRUE(lavaan::lavInspect(fit, "converged")) &&
            isTRUE(suppressWarnings(lavaan::lavInspect(fit, "post.check")))) {
            lavaan::lavInspect(fit, "test")$standard
        } else NULL
    }, error = function(e) NULL)
    if (is.null(test) || !isTRUE(test$df == 2) || length(test$stat) != 1L ||
        !is.finite(test$stat) || test$stat < -1e-8) {
        return(NA_real_)
    }
    max(0, test$stat)
}

## Twice the profile negative log likelihood (ignoring constants) for k
## independent standardized OU channels, including the stationary first row.
## Also used as a pairwise likelihood when rho represents a scalar mixture:
## use the first marginal and adjacent conditional *marginals*, not a Markov
## likelihood for the mixture. Profile a separate constant mean per channel.
.westhoff_ct_profile <- function(z, rho, innovation_var) {
    sd <- sqrt(innovation_var)
    w <- c(1, (1 - rho) / sd)
    u <- rbind(z[1L, , drop = FALSE],
               (z[-1L, , drop = FALSE] -
                    rho * z[-nrow(z), , drop = FALSE]) / sd)
    mu <- drop(crossprod(w, u)) / sum(w^2)
    sum((u - tcrossprod(w, mu))^2) + ncol(z) * sum(log(innovation_var))
}

## Search in relative units; zero is included explicitly. At the positive
## lower endpoint exp(-log(2)*min(gap)/half_life) is negligible. Cap at the
## series span: much slower rates are not resolved by the chosen design.
.westhoff_ct_search <- function(objective, gaps) {
    bound <- c(log(min(gaps) / 40), log(sum(gaps)))
    grid <- seq(bound[1L], bound[2L], length.out = 17L)
    loss <- vapply(c(0, exp(grid)), objective, numeric(1))
    if (any(!is.finite(loss))) stop("non-finite dynamic objective")
    k <- which.min(loss[-1L])
    interval <- grid[c(max(1L, k - 1L), min(length(grid), k + 1L))]
    pos <- stats::optimize(function(x) objective(exp(x)), interval, tol = 1e-5)
    candidates <- c(0, exp(grid[k]), exp(pos$minimum))
    values <- c(loss[1L], loss[k + 1L], pos$objective)
    j <- which.min(values)
    if (values[1L] <= values[j] + 1e-8) j <- 1L
    list(half_life = candidates[j],
         boundary = if (j == 1L) "white" else if (
             log(candidates[j]) >= bound[2L] - 1e-5
         ) "upper" else "interior")
}

.westhoff_ct_dynamics <- function(y, gaps, fit) {
    pars <- lavaan::lavInspect(fit, "est")
    lambda <- drop(pars$lambda)
    theta <- diag(pars$theta)
    if (any(!is.finite(c(lambda, theta))) || any(theta <= 0)) {
        stop("the fitted null needs positive uniquenesses and finite loadings")
    }
    # Whitening by the fitted diagonal uniqueness covariance makes the three
    # directions orthogonal to the whitened loading vector pure residual OU.
    # The parallel direction, standardized to unit variance, is a mixture of
    # independent factor and residual OU. Estimate residual persistence first,
    # then factor persistence conditional on that estimate and the static CFA.
    a <- lambda / sqrt(theta)
    signal <- sum(a^2)
    if (!is.finite(signal) || signal <= 1e-8) stop("factor signal is too weak")
    basis <- qr.Q(qr(matrix(a, ncol = 1L)), complete = TRUE)
    # Translation does not affect the profiled objective; center for stability.
    yc <- sweep(y, 2L, colMeans(y), "-")
    z <- sweep(yc, 2L, sqrt(theta), "/") %*% basis
    r <- z[, -1L, drop = FALSE]
    f <- z[, 1L, drop = FALSE] / sqrt(1 + signal)
    fit_r <- .westhoff_ct_search(function(h) {
        log_rho <- -log(2) * (gaps / h)
        .westhoff_ct_profile(r, exp(log_rho), -expm1(2 * log_rho))
    }, gaps)
    w_factor <- signal / (1 + signal)
    w_resid <- 1 / (1 + signal)
    loss_r <- -expm1(-log(2) * (gaps / fit_r$half_life))
    fit_f <- .westhoff_ct_search(function(h) {
        loss <- w_factor * -expm1(-log(2) * (gaps / h)) + w_resid * loss_r
        .westhoff_ct_profile(f, 1 - loss, loss * (2 - loss))
    }, gaps)
    list(mean = colMeans(y), loading = lambda, uniqueness = theta,
         half_life = c(factor = fit_f$half_life, residual = fit_r$half_life),
         boundary = c(factor = fit_f$boundary, residual = fit_r$boundary))
}

## Exact transition for independent stationary unit-variance OU channels.
## Precompute transition coefficients once per outer replicate.
.westhoff_ct_transition <- function(time, half_life) {
    decay <- -log(2) * outer(diff(time), 1 / rep(half_life, c(1L, 4L)))
    list(a = exp(decay), sd = sqrt(-expm1(2 * decay)))
}

.westhoff_ct_series <- function(dynamics, transition) {
    n <- nrow(transition$a) + 1L
    z <- matrix(stats::rnorm(n * 5L), nrow = n)
    for (i in seq_len(n - 1L)) {
        z[i + 1L, ] <- transition$a[i, ] * z[i, ] +
            transition$sd[i, ] * z[i + 1L, ]
    }
    y <- tcrossprod(z[, 1L], dynamics$loading) +
        sweep(z[, -1L, drop = FALSE], 2L, sqrt(dynamics$uniqueness), "*")
    sweep(y, 2L, dynamics$mean, "+")
}

.westhoff_ct_tail <- function(raw, bootstrap_raw, min_success) {
    good <- is.finite(bootstrap_raw)
    n_valid <- sum(good)
    n_failed <- length(bootstrap_raw) - n_valid
    n_exceed <- sum(bootstrap_raw[good] >= raw)
    list(
        pvalue = if (n_valid > 0L && n_valid >= min_success * length(bootstrap_raw)) {
            (1 + n_exceed) / (1 + n_valid)
        } else NA_real_,
        # Sensitivity to the failed draws: count them all as non-exceedances
        # (lower) or all as exceedances (upper), retaining the attempted B.
        pvalue_bounds = c(lower = 1 + n_exceed, upper = 1 + n_exceed + n_failed) /
            (1 + length(bootstrap_raw)),
        n_valid = n_valid, n_failed = n_failed, n_exceed = n_exceed
    )
}

## Test the same static Gaussian ML discrepancy in the input and bootstrap.
## A usable p-value is conditional on successful inner CFA fits. No resampling
## until success and no i.i.d. or chi-square fallback on failure. min_success
## defaults to .95; bounds quantify the uncertainty due to failed fits.
## The static CFA is refitted inside the bootstrap, not the dynamics: the
## latter are nuisance parameters of the generating null, not of the test
## statistic. This is a plug-in test, not an exact finite-sample null test.
## When supplied, seed is local and the caller's RNG state is restored.
westhoff_ct_bootstrap <- function(y, time, B, seed = NULL, min_success = .95) {
    if (is.data.frame(y)) y <- as.matrix(y)
    if (!is.matrix(y) || !is.numeric(y) || ncol(y) != 4L || nrow(y) <= 4L ||
        any(!is.finite(y))) {
        stop("`y` must be a finite numeric four-column matrix with more than four rows.",
             call. = FALSE)
    }
    if (!is.numeric(time) || !is.null(dim(time)) || length(time) != nrow(y) ||
        any(!is.finite(time)) || any(!is.finite(diff(time))) ||
        any(diff(time) <= 0) || !is.finite(time[length(time)] - time[1L])) {
        stop("`time` must be a finite strictly increasing numeric clock, one value per row.",
             call. = FALSE)
    }
    if (!is.numeric(B) || length(B) != 1L || !is.finite(B) ||
        B < 1 || B > .Machine$integer.max || B != floor(B)) {
        stop("`B` must be a positive integer.", call. = FALSE)
    }
    if (!is.numeric(min_success) || length(min_success) != 1L ||
        !is.finite(min_success) || min_success <= 0 || min_success > 1) {
        stop("`min_success` must be in (0, 1].", call. = FALSE)
    }
    if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L ||
                           !is.finite(seed) || abs(seed) > .Machine$integer.max ||
                           seed != floor(seed))) {
        stop("`seed` must be NULL or a valid integer seed.", call. = FALSE)
    }
    empty <- list(status = "observed_fit_failed", message = "", pvalue = NA_real_,
                  pvalue_bounds = c(lower = NA_real_, upper = NA_real_),
                  raw = NA_real_, half_life = c(factor = NA_real_, residual = NA_real_),
                  dynamics = NULL, bootstrap_raw = numeric(), B = B, min_success = min_success,
                  n_attempted = 0L, n_valid = 0L, n_failed = 0L, n_exceed = NA_integer_)
    fit <- .westhoff_ct_static(y)
    raw <- .westhoff_ct_raw(fit)
    if (!is.finite(raw)) {
        empty$message <- if (inherits(fit, "error")) conditionMessage(fit) else
            "static CFA did not produce a converged, admissible 2-df statistic"
        return(empty)
    }
    dynamics <- tryCatch(.westhoff_ct_dynamics(y, diff(time), fit), error = identity)
    if (inherits(dynamics, "error")) {
        empty$status <- "dynamics_failed"
        empty$message <- conditionMessage(dynamics)
        empty$raw <- raw
        return(empty)
    }
    if (!is.null(seed)) {
        rng <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        on.exit({
            if (!is.null(rng)) {
                assign(".Random.seed", rng, envir = .GlobalEnv)
            } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        }, add = TRUE)
        set.seed(seed)
    }
    transition <- .westhoff_ct_transition(time, dynamics$half_life)
    bootstrap_raw <- vapply(seq_len(B), function(i) {
        yb <- .westhoff_ct_series(dynamics, transition)
        .westhoff_ct_raw(.westhoff_ct_static(yb))
    }, numeric(1))
    tail <- .westhoff_ct_tail(raw, bootstrap_raw, min_success)
    ok <- is.finite(tail$pvalue)
    c(list(status = if (ok) "ok" else "too_few_valid_bootstrap",
           message = if (ok) "" else "too few usable inner CFA fits",
           raw = raw, half_life = dynamics$half_life, dynamics = dynamics,
           bootstrap_raw = bootstrap_raw, B = B, min_success = min_success,
           n_attempted = B), tail)
}
