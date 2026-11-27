## Research-only calibration; run from package root. No tests on observed items.
## WESTHOFF_REPS=20 WESTHOFF_CORES=8 Rscript --vanilla data-raw/sim_westhoff_ts_cfa.R
## Source this file to access the functions without launching a run.

westhoff_answered <- function() {
    d <- openesm::get_dataset("0008", metadata_version = "2.0.0",
                             version = "2.0.0")$data
    items <- c("depressed", "anxious", "stressed", "angry")
    eligible <- stats::complete.cases(d[, c("id", "day", items)])
    z <- d[eligible, ]
    stopifnot(all(is.finite(as.matrix(z[, items]))))
    z
}

westhoff_schedules <- function(z = westhoff_answered()) {
    unname(lapply(split(z, z$id), function(x) {
        x <- x[order(x$response_time), ]
        response <- as.numeric(x$response_time) / 3600
        scheduled <- as.numeric(x$scheduled_time) / 3600
        start <- as.numeric(x$start_date) / 3600
        stopifnot(all(is.finite(response)), all(is.finite(scheduled)),
                  all(is.finite(start)), all(diff(response) > 0))
        list(time = response - response[1L], day = x$day,
             scheduled = scheduled - response[1L],
             delay = response - scheduled, duration = response - start)
    }))
}

westhoff_design <- function() {
    list(
        iid = list(factor = 0, residual = rep(0, 4), oracle = TRUE),
        factor_only = list(factor = 4, residual = rep(0, 4), oracle = TRUE),
        residual_2h = list(factor = 4, residual = rep(2, 4), oracle = TRUE),
        residual_12h = list(factor = 4, residual = rep(12, 4), oracle = TRUE),
        residual_unequal = list(factor = 4, residual = c(1, 2, 4, 12)),
        heavy_residual_2h = list(factor = 4, residual = rep(2, 4), heavy = TRUE)
    )
}

westhoff_series <- function(time, spec) {
    n <- length(time)
    z <- matrix(stats::rnorm(n * 5L), n)
    rate <- log(2) / c(spec$factor, spec$residual)
    for (i in 2:n) {
        a <- exp(-rate * (time[i] - time[i - 1L]))
        z[i, ] <- a * z[i - 1L, ] + sqrt(1 - a^2) * z[i, ]
    }
    residuals <- z[, -1L, drop = FALSE]
    if (!is.null(spec$omitted)) {
        stopifnot(spec$residual[1L] == spec$residual[2L], abs(spec$omitted) < 1)
        residuals[, 2L] <- spec$omitted * residuals[, 1L] +
            sqrt(1 - spec$omitted^2) * residuals[, 2L]
    }
    y <- .8 * z[, 1L] + residuals
    if (isTRUE(spec$heavy)) {
        # Independent positive row scales with E(scale^2) = 1. Preserve
        # the lag-zero null while adding non-Gaussian fourth moments.
        y <- y * exp(.45 * stats::rnorm(n) - .45^2)
    }
    colnames(y) <- paste0("y", 1:4)
    y
}

westhoff_prepare <- function(schedule) {
    d <- abs(outer(schedule$time, schedule$time, "-"))
    d_scheduled <- abs(outer(schedule$scheduled, schedule$scheduled, "-"))
    bandwidths <- c(6, 12, 24)
    list(
        time = schedule$time, day = schedule$day, distance = d,
        kernels = c(stats::setNames(lapply(bandwidths, function(b) pmax(1 - d / b, 0)),
                                    paste0("time_", bandwidths)),
                    list(scheduled_12 = pmax(1 - d_scheduled / 12, 0)))
    )
}

westhoff_oracle <- function(distance, half_life) {
    if (half_life == 0) return(1)
    sum(exp(-2 * log(2) / half_life * distance)) / nrow(distance)
}

westhoff_projection <- function(fit) {
    root <- chol(lavaan::lavInspect(fit, "wls.v"))
    tangent <- qr(root %*% lavaan::lavInspect(fit, "delta"))
    stopifnot(tangent$rank == ncol(tangent$qr),
              nrow(tangent$qr) - tangent$rank == 2L)
    crossprod(root, qr.Q(tangent, complete = TRUE)[, (tangent$rank + 1L):10L])
}

westhoff_adjust <- function(raw, projected) {
    eig <- eigen((projected + t(projected)) / 2, symmetric = TRUE,
                 only.values = TRUE)$values
    if (min(eig) <= 1e-8 * max(1, abs(eig))) return(c(sb = NA_real_, ss = NA_real_))
    df <- length(eig)
    scale <- sqrt(mean(eig^2))
    c(sb = raw / mean(eig), ss = raw / scale + df - sum(eig) / scale)
}

westhoff_names <- function() {
    c("raw", "oracle", paste0(rep(c("index_qs", "time_6", "time_12",
                                    "time_24", "day", "scheduled_12"), each = 2L),
                              rep(c("_sb", "_ss"), 6L)))
}

westhoff_fit <- function(y, schedule, spec) {
    n <- nrow(y)
    out <- stats::setNames(rep(NA_real_, length(westhoff_names())), westhoff_names())
    yc <- sweep(y, 2L, colMeans(y), "-")
    S <- crossprod(yc) / n
    model <- "tsf =~ y1 + y2 + y3 + y4"
    fit <- suppressWarnings(clustinvar:::.ts_cfa_fit(S, n, model))
    if (inherits(fit, "error") || !lavaan::lavInspect(fit, "converged")) {
        return(c(out, converged = 0, admissible = 0))
    }
    if (!suppressWarnings(lavaan::lavInspect(fit, "post.check"))) {
        return(c(out, converged = 1, admissible = 0))
    }
    raw <- lavaan::lavInspect(fit, "test")$standard$stat
    out["raw"] <- raw
    if (isTRUE(spec$oracle)) {
        out["oracle"] <- raw / westhoff_oracle(schedule$distance, spec$residual[1L])
    }
    idx <- clustinvar:::.ts_cfa_vech_index(4L)
    W <- sweep(yc[, idx[, 1L]] * yc[, idx[, 2L]], 2L, S[idx], "-")
    B <- tryCatch(westhoff_projection(fit), error = function(e) NULL)
    if (is.null(B)) return(c(out, converged = 1, admissible = 1))
    Z <- W %*% B
    xs <- lapply(schedule$kernels, function(K) crossprod(Z, K %*% Z) / n)
    sums <- rowsum(Z, schedule$day)
    D <- nrow(sums)
    if (D > 1L) xs$day <- D / (D - 1) * crossprod(sums) / n
    qs <- suppressWarnings(clustinvar:::.ts_cfa_gamma_qs(W, n))
    if (is.null(qs$error)) {
        checked <- clustinvar:::.ts_cfa_check_gamma(qs$gamma, 4L)
        if (checked$ok) xs$index_qs <- crossprod(B, checked$gamma %*% B)
    }
    for (method in names(xs)) {
        out[paste0(method, c("_sb", "_ss"))] <- westhoff_adjust(raw, xs[[method]])
    }
    c(out, converged = 1, admissible = 1)
}

westhoff_verify <- function() {
    time <- cumsum(rep(c(1, 3, 2, 3, 15), 20))
    schedule <- westhoff_prepare(list(time = time, day = rep(1:20, each = 5L),
                                      scheduled = time))
    set.seed(804001)
    spec <- westhoff_design()$residual_2h
    y <- westhoff_series(time, spec)
    observed <- westhoff_fit(y, schedule, spec)
    yc <- sweep(y, 2L, colMeans(y), "-")
    n <- nrow(y)
    S <- crossprod(yc) / n
    idx <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)
    W <- sweep(yc[, idx[, 1L]] * yc[, idx[, 2L]], 2L, S[idx], "-")
    G <- crossprod(W, schedule$kernels$time_12 %*% W) / n
    direct <- clustinvar:::.ts_cfa_fit(S, n, "tsf =~ y1+y2+y3+y4", G)
    tests <- lavaan::lavInspect(direct, "test")
    stopifnot(isTRUE(all.equal(unname(observed[c("time_12_sb", "time_12_ss")]),
                               c(tests$satorra.bentler$stat, tests$scaled.shifted$stat),
                               tolerance = 1e-7)),
              min(eigen(schedule$kernels$time_12, symmetric = TRUE,
                        only.values = TRUE)$values) >= -1e-10,
              westhoff_oracle(schedule$distance, 0) == 1)
}

westhoff_run <- function(schedules, reps, cores) {
    design <- westhoff_design()
    schedules <- lapply(schedules, westhoff_prepare)
    cells <- expand.grid(schedule = seq_along(schedules), scenario = seq_along(design))
    work <- function(i) {
        schedule <- schedules[[cells$schedule[i]]]
        spec <- design[[cells$scenario[i]]]
        x <- lapply(seq_len(reps), function(r) {
            set.seed(24800000L + 100000L * i + r)
            y <- westhoff_series(schedule$time, spec)
            westhoff_fit(y, schedule, spec)
        })
        cbind(scenario = cells$scenario[i], do.call(rbind, x))
    }
    rows <- if (cores > 1L) {
        parallel::mclapply(seq_len(nrow(cells)), work, mc.cores = cores,
                          mc.set.seed = FALSE)
    } else {
        lapply(seq_len(nrow(cells)), work)
    }
    stopifnot(all(vapply(rows, is.matrix, logical(1))))
    x <- as.data.frame(do.call(rbind, rows))
    x$scenario <- names(design)[x$scenario]
    x
}

westhoff_audit <- function(schedules) {
    gaps <- function(s, within) {
        same <- diff(s$day) == 0L
        diff(s$time)[same == within]
    }
    vars <- list(
        "Answered prompts per person" = lengths(lapply(schedules, `[[`, "time")),
        "Observed study days per person" = vapply(schedules, function(s) {
            length(unique(s$day))
        }, integer(1)),
        "Within-day response gaps (h)" = unlist(lapply(schedules, gaps, within = TRUE)),
        "Between-day response gaps (h)" = unlist(lapply(schedules, gaps, within = FALSE)),
        "Response minus scheduled (h)" = unlist(lapply(schedules, `[[`, "delay")),
        "Response minus survey start (min)" = 60 * unlist(lapply(schedules, `[[`, "duration"))
    )
    q <- t(vapply(vars, stats::quantile, numeric(5), probs = c(0, .1, .5, .9, 1)))
    data.frame(quantity = rownames(q), q, row.names = NULL, check.names = FALSE)
}

westhoff_beep_means <- function(z) {
    items <- c("depressed", "anxious", "stressed", "angry")
    d <- as.data.frame(z[, c("id", "beep", items)])
    for (item in items) {
        d[[item]] <- d[[item]] - ave(d[[item]], d$id, FUN = mean)
    }
    by_person <- stats::aggregate(d[items], d[c("id", "beep")], mean)
    stats::aggregate(by_person[items], by_person["beep"], mean)
}

westhoff_summary <- function(x) {
    cutoff <- stats::qchisq(.95, 2)
    methods <- westhoff_names()
    z <- stats::qnorm(.975)
    rows <- lapply(unique(x$scenario), function(scenario) {
        d <- x[x$scenario == scenario, ]
        common <- stats::complete.cases(d[, setdiff(methods, "oracle")])
        do.call(rbind, lapply(methods, function(method) {
            if (method == "oracle" && !isTRUE(westhoff_design()[[scenario]]$oracle)) {
                return(NULL)
            }
            v <- d[[method]]
            ok <- is.finite(v)
            n <- sum(ok)
            rate <- if (n) mean(v[ok] > cutoff) else NA_real_
            center <- (rate + z^2 / (2 * n)) / (1 + z^2 / n)
            radius <- z * sqrt(rate * (1 - rate) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
            data.frame(scenario, method, usable = n,
                       unusable_pct = 100 * (1 - n / nrow(d)),
                       reject_pct = 100 * rate,
                       lo_pct = 100 * max(0, center - radius),
                       hi_pct = 100 * min(1, center + radius),
                       common_n = sum(common & ok),
                       common_pct = 100 * mean(v[common & ok] > cutoff))
        }))
    })
    do.call(rbind, rows)
}

westhoff_report <- function(schedules, x, reps, cores, path, beep_means = NULL) {
    summary <- westhoff_summary(x)
    candidates <- subset(summary, method %in% setdiff(westhoff_names(),
        c("raw", "oracle", "scheduled_12_sb", "scheduled_12_ss")))
    scoreboard <- do.call(rbind, lapply(split(candidates, candidates$method), function(d) {
        data.frame(method = d$method[1L],
                   lowest = min(d$reject_pct), highest = max(d$reject_pct),
                   outside_band = sum(d$reject_pct < 3.5 | d$reject_pct > 6.5),
                   failure_flags = sum(d$unusable_pct > 5),
                   mean_abs_error = mean(abs(d$reject_pct - 5)))
    }))
    scoreboard <- scoreboard[order(scoreboard$outside_band, scoreboard$mean_abs_error), ]
    fits <- stats::aggregate(cbind(converged, admissible) ~ scenario, x, sum)
    fits$attempted <- length(schedules) * reps
    distances <- lapply(schedules, function(s) abs(outer(s$time, s$time, "-")))
    oracle_scales <- vapply(c(2, 12), function(h) {
        vapply(distances, westhoff_oracle, numeric(1), half_life = h)
    }, numeric(length(schedules)))
    oracle_scales <- cbind(half_life_hours = c(2, 12), t(apply(oracle_scales, 2,
        stats::quantile, probs = c(0, .5, 1))))
    slow <- subset(summary, scenario == "residual_12h")
    slow_rate <- function(method) slow$reject_pct[match(method, slow$method)]
    lines <- c(
        "# Westhoff EMA: calibration of a timestamp-aware static CFA test", "",
        sprintf(paste0("R %s; lavaan %s; sandwich %s; openesm %s. ",
                       "%d schedules, %d independent replicates per schedule/scenario, %d workers."),
                getRversion(), utils::packageVersion("lavaan"), utils::packageVersion("sandwich"),
                utils::packageVersion("openesm"), length(schedules), reps, cores), "",
        paste0("Source: [Westhoff (2024), openESM dataset 0008](https://openesmdata.org/datasets/0008_westhoff/), ",
               "data and metadata versions 2.0.0. Calibration uses only schedules: ",
               "retain observations with ID, study day, and all four affect items ",
               "available. No CFA tests were run on the observed item values."), "",
        "```sh",
        sprintf(paste0("OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 WESTHOFF_REPS=%d ",
                       "WESTHOFF_CORES=%d Rscript --vanilla data-raw/sim_westhoff_ts_cfa.R"),
                reps, cores),
        "```", "",
        "## Timestamp audit", "",
        knitr::kable(westhoff_audit(schedules), digits = 2, format = "pipe"), "",
        paste0("The main clock is recorded response time. Scheduled-time HAC is a ",
               "proxy-clock sensitivity check on the same outcomes generated at response ",
               "times. The timing fields are not interchangeable; review anomalous ",
               "delays before analyzing real outcomes."), "",
        if (!is.null(beep_means)) c(
            "### Time-of-day descriptives", "",
            paste0("Mean deviation from each person's overall mean at each scheduled ",
                   "beep slot (original 0–100 scale), weighting participants equally ",
                   "within slot. These descriptives use answered prompts and are not ",
                   "tests of diurnal effects; no detrending was used in calibration."), "",
            knitr::kable(beep_means, digits = 2, format = "pipe"), ""
        ),
        "## Simulation and decision rule", "",
        paste0("The null is a four-item, one-factor lag-zero covariance model ",
               "(loadings .8; factor and residual variances 1; 2 df). Independent Gaussian ",
               "OU components use exact transitions on the observed response times. A ",
               "half-life of zero means white noise. The `iid` scenario is all white; ",
               "other scenarios use a 4-hour factor half-life. Residual half-lives are ",
               "zero for `factor_only`, common 2 or 12 hours where named, and ",
               "1, 2, 4, 12 hours for `residual_unequal`. The heavy-tailed scenario ",
               "adds independent lognormal row scales with unit second moment to the ",
               "2-hour residual scenario. It tests non-Gaussian fourth moments, not ",
               "Westhoff's observed floor effects."), "",
        paste0("The same Gaussian ML discrepancy is reused for every correction. ",
               "Elapsed-time Bartlett windows use 6, 12 or 24 hours, each with SB and ",
               "scaled-shifted (SS) references. Index QS uses the automatic Andrews ",
               "bandwidth without prewhitening. Day clustering sums centered moments ",
               "within recorded study day and uses the multiplier D/(D-1); it omits ",
               "cross-day covariance. This is a moment sandwich, not a call to ",
               "lavaan's cluster-robust estimator. The code verifies the projected ",
               "test formulas against direct lavaan NACOV fitting."), "",
        paste0("At nominal 5%, flag rejection outside 3.5–6.5% and flag >5% unusable ",
               "fits. These are screening thresholds, not formal comparisons. Averaging ",
               "over observed schedules does not establish calibration for every individual. ",
               "Replicate seeds are `24800000 + 100000 * i + r` for cell i and replicate r; ",
               "schedules are ordered by ID."), "",
        "### Method comparison", "",
        knitr::kable(scoreboard, digits = 2, format = "pipe", row.names = FALSE), "",
        paste0("Of the evaluated corrections, `", scoreboard$method[1L],
               "` had the fewest size flags (ties broken by mean absolute error from 5%). ",
               sprintf("It was outside the band in %d of %d scenarios.",
                       scoreboard$outside_band[1L], nrow(fits))), "",
        sprintf(paste0("With 12-hour residual half-lives, raw ML rejected %.1f%%, ",
                       "day SS %.1f%%, index QS–SB %.1f%%, and elapsed-time SS ",
                       "%.1f%%, %.1f%%, and %.1f%% with 6-, 12-, and 24-hour windows. ",
                       "Knowing the actual gaps does not recover the covariance ",
                       "contributions that a short window tapers or discards. ",
                       "The known-decay oracle rejected %.1f%%; even that scaling ",
                       "is not a finite-sample calibration guarantee."),
                slow_rate("raw"), slow_rate("day_ss"), slow_rate("index_qs_sb"),
                slow_rate("time_6_ss"), slow_rate("time_12_ss"),
                slow_rate("time_24_ss"), slow_rate("oracle")), "",
        paste0("Use this study to choose sensitivity analyses, not a ready-to-use ",
               "Westhoff p-value. The scenarios stress different kinds of persistence; ",
               "they do not estimate Westhoff's actual persistence. In particular, ",
               "day clustering is not justified when substantial cross-day moment ",
               "dependence remains. A timestamp-matched bootstrap under a defensible ",
               "continuous-time null would be a separate comparison if that regime ",
               "is plausible."), "",
        "### CFA fit diagnostics", "",
        knitr::kable(fits, format = "pipe"), "",
        "### Gaussian common-decay oracle scaling across schedules", "",
        knitr::kable(oracle_scales, digits = 2, format = "pipe"), "",
        "### Rejection and availability by scenario", "",
        paste0("Rates and approximate Wilson intervals are conditional on a usable test; ",
               "`common_pct` restricts to replicates usable by every non-oracle method. ",
               "The oracle uses known dynamics and is not an estimated correction."), "",
        knitr::kable(summary, digits = 2, format = "pipe"), "",
        paste0("Scope: this conditions on the observed schedules and response mask, ",
               "assuming they are exogenous in the simulations. It does not correct ",
               "informative nonresponse, time-of-day shifts, or between-person ",
               "invariance; it neither pools p-values nor changes the Westhoff vignette.")
    )
    writeLines(lines, path)
    invisible(scoreboard)
}

if (sys.nframe() == 0L) {
    devtools::load_all(".", quiet = TRUE)
    reps <- as.integer(Sys.getenv("WESTHOFF_REPS", "20"))
    cores <- as.integer(Sys.getenv("WESTHOFF_CORES", "1"))
    stopifnot(reps >= 1L, reps < 100000L, cores >= 1L)
    westhoff_verify()
    answered <- westhoff_answered()
    schedules <- westhoff_schedules(answered)
    x <- westhoff_run(schedules, reps, cores)
    scores <- westhoff_report(schedules, x, reps, cores,
                              "data-raw/sim_westhoff_ts_cfa.md",
                              westhoff_beep_means(answered))
    print(scores, row.names = FALSE)
}
