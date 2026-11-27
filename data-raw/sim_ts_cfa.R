## Calibration study for the one-series serial-dependence-corrected CFA test.
## Research code only; not part of the installed package.
##
## The correction tests whether a static one-factor model fits the lag-zero
## covariance matrix of one regularly spaced series. It does not test lagged
## relationships or measurement invariance across people.
##
##   TS_CFA_MODE=smoke TS_CFA_REPS=50  TS_CFA_CORES=2 Rscript data-raw/sim_ts_cfa.R
##   TS_CFA_MODE=pilot TS_CFA_REPS=1000 TS_CFA_CORES=4 Rscript data-raw/sim_ts_cfa.R
##   TS_CFA_MODE=full  TS_CFA_REPS=1000 TS_CFA_CORES=4 Rscript data-raw/sim_ts_cfa.R
##
## TS_CFA_DEFINE_ONLY=true sources the definitions without running the study.
ts_cfa_define_only <- identical(Sys.getenv("TS_CFA_DEFINE_ONLY"), "true")
if (!ts_cfa_define_only) {
    if (!file.exists("DESCRIPTION")) stop("Run from the package root.")
    devtools::load_all(".", quiet = TRUE)
}

ts_cfa_mode <- function() {
    mode <- Sys.getenv("TS_CFA_MODE", "smoke")
    if (!mode %in% c("smoke", "pilot", "full")) {
        stop("TS_CFA_MODE must be smoke, pilot, or full")
    }
    mode
}

ts_cfa_reps <- function(mode) {
    default <- switch(mode, smoke = "50", pilot = "1000", full = "1000")
    x <- suppressWarnings(as.numeric(Sys.getenv("TS_CFA_REPS", default)))
    if (!is.finite(x) || x < 10 || x != floor(x)) stop("Invalid TS_CFA_REPS")
    as.integer(x)
}

ts_cfa_cores <- function() {
    x <- suppressWarnings(as.numeric(Sys.getenv("TS_CFA_CORES", "1")))
    if (!is.finite(x) || x < 1 || x != floor(x)) stop("Invalid TS_CFA_CORES")
    as.integer(x)
}

ts_cfa_conditions <- function() {
    data.frame(
        condition = c("iid", "factor_ar", "resid_common", "resid_hetero",
                      "heavy_tail", "heavy_resid_ar"),
        factor_phi = c(0, .7, .7, .7, 0, .7),
        resid_phi = c(0, 0, .5, NA, 0, .5),
        resid_hetero = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
        heavy = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE),
        oracle_c = c(1, 1, 5 / 3, NA, NA, NA),
        stringsAsFactors = FALSE
    )
}

ts_cfa_power_conditions <- function() {
    data.frame(
        condition = c("power_iid", "power_resid_common"),
        factor_phi = c(0, .7),
        resid_phi = c(0, .5),
        resid_hetero = c(FALSE, FALSE),
        heavy = c(FALSE, FALSE),
        omitted = c(.3, .3),
        matched = c("iid", "resid_common"),
        stringsAsFactors = FALSE
    )
}

ts_cfa_design <- function(mode) {
    if (mode == "pilot") {
        return(list(
            null = data.frame(p = 6L, n = 100L, condition = "resid_common",
                              stringsAsFactors = FALSE),
            power = data.frame(p = integer(0), n = integer(0),
                               stringsAsFactors = FALSE)
        ))
    }
    p <- c(4L, 6L)
    n <- switch(mode, smoke = c(50L, 100L), full = c(50L, 100L, 200L))
    null_cells <- expand.grid(p = p, n = n, condition = ts_cfa_conditions()$condition,
                              stringsAsFactors = FALSE)
    if (mode == "smoke") {
        power <- expand.grid(p = c(4L), n = c(100L),
                             condition = ts_cfa_power_conditions()$condition,
                             stringsAsFactors = FALSE)
    } else {
        power <- expand.grid(p = p, n = c(100L),
                             condition = ts_cfa_power_conditions()$condition,
                             stringsAsFactors = FALSE)
    }
    list(null = null_cells, power = power)
}

## Tuning sensitivity: the Hannan taper length and the QS bandwidth are the two
## discretionary choices. Cells here are never used to pick a per-cell setting;
## they only show how far the rejection rate moves under plausible alternatives.
ts_cfa_sensitivity_cells <- function(mode) {
    variants <- data.frame(
        variant = c("hannan_lag3", "hannan_lag10", "qs_bw_half", "qs_bw_double"),
        estimator = c("hannan_bartlett", "hannan_bartlett", "hac_qs", "hac_qs"),
        lag = c(3L, 10L, NA_integer_, NA_integer_),
        bw_multiplier = c(NA_real_, NA_real_, .5, 2),
        stringsAsFactors = FALSE
    )
    conditions <- switch(mode,
        smoke = c("iid"),
        pilot = c("resid_common"),
        full = c("iid", "factor_ar", "resid_common", "resid_hetero")
    )
    p <- if (mode == "smoke") 4L else 6L
    grid <- expand.grid(condition = conditions, variant = variants$variant,
                        stringsAsFactors = FALSE)
    grid <- cbind(grid, variants[match(grid$variant, variants$variant),
                                 c("estimator", "lag", "bw_multiplier")])
    grid$p <- p
    grid$n <- 100L
    grid[, c("p", "n", "condition", "variant", "estimator", "lag",
             "bw_multiplier")]
}

ts_cfa_sens_reps <- function(mode) {
    default <- switch(mode, smoke = "25", pilot = "1000", full = "500")
    x <- suppressWarnings(as.numeric(Sys.getenv("TS_CFA_SENS_REPS", default)))
    if (!is.finite(x) || x < 10 || x != floor(x)) stop("Invalid TS_CFA_SENS_REPS")
    as.integer(x)
}

ts_cfa_heavy <- function(k) {
    (stats::rchisq(k, 1) - 1) / sqrt(2)
}

ts_cfa_series <- function(n, p, factor_phi, resid_phi, resid_hetero = FALSE,
                           heavy = FALSE, omitted = 0) {
    phi <- numeric(p + 1L)
    phi[1L] <- factor_phi
    if (resid_hetero) {
        phi[-1L] <- seq(.2, .8, length.out = p)
    } else {
        phi[-1L] <- resid_phi
    }
    theta <- diag(p)
    if (omitted != 0) {
        theta[1L, 2L] <- theta[2L, 1L] <- omitted
    }
    chol_theta <- chol(theta)
    z <- if (heavy) {
        # Burn in the non-Gaussian AR process; an innovation is not a draw
        # from the stationary marginal distribution when phi is nonzero.
        burn <- 200L
        draws <- matrix(ts_cfa_heavy((n + burn) * (p + 1L)), n + burn)
        for (t in seq_len(burn)) {
            previous <- if (t == 1L) 0 else draws[t - 1L, ]
            draws[t, ] <- phi * previous + sqrt(1 - phi^2) * draws[t, ]
        }
        draws[burn + 1L, ] <- phi * draws[burn, ] +
            sqrt(1 - phi^2) * draws[burn + 1L, ]
        draws[burn + seq_len(n), , drop = FALSE]
    } else {
        matrix(stats::rnorm(n * (p + 1L)), n, p + 1L)
    }
    for (t in 2:n) {
        z[t, ] <- phi * z[t - 1L, ] + sqrt(1 - phi^2) * z[t, ]
    }
    eps <- z[, -1L, drop = FALSE] %*% chol_theta
    y <- .8 * z[, 1L] + eps
    colnames(y) <- paste0("y", seq_len(p))
    y
}

ts_cfa_na_row <- function() {
    data.frame(
        raw = NA_real_, qs_sb = NA_real_, qs_ss = NA_real_,
        han_sb = NA_real_, han_ss = NA_real_, qs_ok = FALSE, han_ok = FALSE,
        qs_bw = NA_real_, qs_c_sb = NA_real_, qs_c_ss = NA_real_,
        han_c_sb = NA_real_, han_c_ss = NA_real_, df = NA_real_,
        converged = FALSE, admissible = FALSE, stringsAsFactors = FALSE
    )
}

ts_cfa_one <- function(p, n, condition, factor_phi, resid_phi, resid_hetero,
                         heavy, omitted = 0, seed, lag = 6L) {
    set.seed(seed)
    row <- ts_cfa_na_row()
    y <- ts_cfa_series(n, p, factor_phi, resid_phi, resid_hetero, heavy, omitted)
    time <- seq_len(n)
    qs <- tryCatch(
        clustinvar:::.ts_cfa_test(y, time, gamma = "hac_qs"),
        error = function(e) NULL
    )
    hn <- tryCatch(
        clustinvar:::.ts_cfa_test(y, time, gamma = "hannan_bartlett", lag = lag),
        error = function(e) NULL
    )
    if (!is.null(qs)) {
        row$raw <- qs$tests$chisq
        row$qs_sb <- qs$tests$chisq.sb
        row$qs_ss <- qs$tests$chisq.ss
        row$qs_ok <- identical(qs$status, "ok")
        row$qs_bw <- qs$tests$bandwidth
        row$qs_c_sb <- qs$tests$c.sb
        row$qs_c_ss <- qs$tests$c.ss
        row$df <- qs$tests$df
        row$converged <- qs$tests$converged
        row$admissible <- qs$tests$admissible
    }
    if (!is.null(hn)) {
        row$han_sb <- hn$tests$chisq.sb
        row$han_ss <- hn$tests$chisq.ss
        row$han_ok <- identical(hn$status, "ok")
        row$han_c_sb <- hn$tests$c.sb
        row$han_c_ss <- hn$tests$c.ss
        if (is.na(row$df)) row$df <- hn$tests$df
        row$converged <- row$converged && hn$tests$converged
        row$admissible <- row$admissible && hn$tests$admissible
    }
    row
}

ts_cfa_cell <- function(p, n, condition, factor_phi, resid_phi, resid_hetero,
                          heavy, omitted, reps, seed, lag = 6L) {
    rows <- lapply(seq_len(reps), function(i) {
        tryCatch(
            ts_cfa_one(p, n, condition, factor_phi, resid_phi, resid_hetero,
                       heavy, omitted, seed = seed + i, lag = lag),
            error = function(e) ts_cfa_na_row()
        )
    })
    do.call(rbind, rows)
}

ts_cfa_reject <- function(stat, df, crit = NULL) {
    stat <- stat[is.finite(stat)]
    if (!length(stat) || !is.finite(df)) return(NA_real_)
    if (is.null(crit)) {
        mean(stats::pchisq(stat, df, lower.tail = FALSE) < .05)
    } else {
        mean(stat > crit)
    }
}

ts_cfa_rate_mcse <- function(stat, df, crit = NULL) {
    stat <- stat[is.finite(stat)]
    if (length(stat) < 2L || !is.finite(df)) return(NA_real_)
    p_hat <- if (is.null(crit)) {
        mean(stats::pchisq(stat, df, lower.tail = FALSE) < .05)
    } else {
        mean(stat > crit)
    }
    sqrt(p_hat * (1 - p_hat) / length(stat))
}

ts_cfa_summarize <- function(dat, p, n, condition, reps, oracle_c = NA_real_) {
    df <- if (any(is.finite(dat$df))) {
        stats::median(dat$df[is.finite(dat$df)])
    } else {
        NA_real_
    }
    usable_raw <- is.finite(dat$raw)
    usable_qs <- is.finite(dat$qs_sb) & is.finite(dat$qs_ss)
    usable_han <- is.finite(dat$han_sb) & is.finite(dat$han_ss)
    common <- usable_raw & usable_qs & usable_han
    oracle <- if (is.finite(oracle_c)) dat$raw / oracle_c else rep(NA_real_, nrow(dat))
    rate <- function(x) ts_cfa_reject(x, df)
    rate_common <- function(x) ts_cfa_reject(x[common], df)
    mcse <- function(x) ts_cfa_rate_mcse(x, df)
    data.frame(
        condition = condition, p = p, n = n, reps = reps,
        converged = sum(dat$converged),
        admissible = sum(dat$admissible),
        usable_raw = sum(usable_raw),
        usable_qs = sum(usable_qs),
        usable_han = sum(usable_han),
        usable_common = sum(common),
        reject_raw = rate(dat$raw),
        reject_oracle = rate(oracle),
        reject_qs_sb = rate(dat$qs_sb),
        reject_qs_ss = rate(dat$qs_ss),
        reject_han_sb = rate(dat$han_sb),
        reject_han_ss = rate(dat$han_ss),
        reject_raw_common = rate_common(dat$raw),
        reject_oracle_common = rate_common(oracle),
        reject_qs_sb_common = rate_common(dat$qs_sb),
        reject_qs_ss_common = rate_common(dat$qs_ss),
        reject_han_sb_common = rate_common(dat$han_sb),
        reject_han_ss_common = rate_common(dat$han_ss),
        mcse_raw = mcse(dat$raw),
        mcse_oracle = mcse(oracle),
        mcse_qs_sb = mcse(dat$qs_sb),
        mcse_qs_ss = mcse(dat$qs_ss),
        mcse_han_sb = mcse(dat$han_sb),
        mcse_han_ss = mcse(dat$han_ss),
        mean_bw = mean(dat$qs_bw, na.rm = TRUE),
        mean_c_sb_qs = mean(dat$qs_c_sb, na.rm = TRUE),
        mean_c_ss_qs = mean(dat$qs_c_ss, na.rm = TRUE),
        mean_c_sb_han = mean(dat$han_c_sb, na.rm = TRUE),
        mean_c_ss_han = mean(dat$han_c_ss, na.rm = TRUE),
        df = df,
        stringsAsFactors = FALSE
    )
}

ts_cfa_size_matched <- function(power_summary, null_dat, power_dat) {
    crit <- function(x) {
        x <- x[is.finite(x)]
        if (length(x) < 10L) return(NA_real_)
        unname(stats::quantile(x, .95))
    }
    df <- power_dat$df[1]
    power_summary$size_matched_qs_sb <- ts_cfa_reject(
        power_dat$qs_sb, df, crit(null_dat$qs_sb)
    )
    power_summary$size_matched_qs_ss <- ts_cfa_reject(
        power_dat$qs_ss, df, crit(null_dat$qs_ss)
    )
    power_summary$size_matched_han_sb <- ts_cfa_reject(
        power_dat$han_sb, df, crit(null_dat$han_sb)
    )
    power_summary$size_matched_han_ss <- ts_cfa_reject(
        power_dat$han_ss, df, crit(null_dat$han_ss)
    )
    power_summary
}

ts_cfa_sens_na <- function() {
    data.frame(chisq = NA_real_, chisq.sb = NA_real_, chisq.ss = NA_real_,
               df = NA_real_, bandwidth = NA_real_, ok = FALSE,
               stringsAsFactors = FALSE)
}

## One replicate for a tuning-sensitivity cell. The QS bandwidth variants run the
## automatic fit first so that the multiplier is relative to the same bandwidth the
## default method would have chosen.
ts_cfa_one_sens <- function(p, n, factor_phi, resid_phi, resid_hetero, heavy,
                             estimator, lag, bw_multiplier, seed) {
    set.seed(seed)
    y <- ts_cfa_series(n, p, factor_phi, resid_phi, resid_hetero, heavy, 0)
    time <- seq_len(n)
    if (identical(estimator, "hannan_bartlett")) {
        res <- tryCatch(
            clustinvar:::.ts_cfa_test(y, time, gamma = "hannan_bartlett", lag = lag),
            error = function(e) NULL
        )
    } else {
        auto <- tryCatch(
            clustinvar:::.ts_cfa_test(y, time, gamma = "hac_qs"),
            error = function(e) NULL
        )
        if (is.null(auto) || !is.finite(auto$tests$bandwidth)) {
            return(ts_cfa_sens_na())
        }
        res <- tryCatch(
            clustinvar:::.ts_cfa_test(
                y, time, gamma = "hac_qs",
                bandwidth = auto$tests$bandwidth * bw_multiplier
            ),
            error = function(e) NULL
        )
    }
    if (is.null(res)) return(ts_cfa_sens_na())
    data.frame(
        chisq = res$tests$chisq, chisq.sb = res$tests$chisq.sb,
        chisq.ss = res$tests$chisq.ss, df = res$tests$df,
        bandwidth = res$tests$bandwidth,
        ok = identical(res$status, "ok"), stringsAsFactors = FALSE
    )
}

ts_cfa_sens_cell <- function(p, n, factor_phi, resid_phi, resid_hetero, heavy,
                              estimator, lag, bw_multiplier, reps, seed) {
    rows <- lapply(seq_len(reps), function(i) {
        tryCatch(
            ts_cfa_one_sens(p, n, factor_phi, resid_phi, resid_hetero, heavy,
                            estimator, lag, bw_multiplier, seed = seed + i),
            error = function(e) ts_cfa_sens_na()
        )
    })
    do.call(rbind, rows)
}

ts_cfa_sens_summarize <- function(dat, cell, reps) {
    df <- if (any(is.finite(dat$df))) {
        stats::median(dat$df[is.finite(dat$df)])
    } else {
        NA_real_
    }
    data.frame(
        condition = cell$condition, p = cell$p, n = cell$n,
        variant = cell$variant, reps = reps,
        usable = sum(dat$ok), df = df,
        reject_sb = ts_cfa_reject(dat$chisq.sb, df),
        reject_ss = ts_cfa_reject(dat$chisq.ss, df),
        mcse_sb = ts_cfa_rate_mcse(dat$chisq.sb, df),
        mean_bw = if (all(!is.finite(dat$bandwidth))) {
            NA_real_
        } else {
            mean(dat$bandwidth, na.rm = TRUE)
        },
        stringsAsFactors = FALSE
    )
}

ts_cfa_null_cell <- function(cell, conditions, reps, seed) {
    spec <- conditions[conditions$condition == cell$condition, ]
    dat <- ts_cfa_cell(
        p = cell$p, n = cell$n, condition = cell$condition,
        factor_phi = spec$factor_phi, resid_phi = spec$resid_phi,
        resid_hetero = spec$resid_hetero, heavy = spec$heavy,
        omitted = 0, reps = reps, seed = seed
    )
    list(
        summary = ts_cfa_summarize(
            dat, cell$p, cell$n, cell$condition, reps, spec$oracle_c
        ),
        stats = dat,
        key = paste(cell$p, cell$n, cell$condition, sep = "_")
    )
}

ts_cfa_run <- function(mode = "smoke", reps = NULL, cores = 1L, seed = 804000L,
                        sens_reps = NULL) {
    design <- ts_cfa_design(mode)
    conditions <- ts_cfa_conditions()
    power_conditions <- ts_cfa_power_conditions()
    sens_cells <- ts_cfa_sensitivity_cells(mode)
    if (is.null(reps)) reps <- ts_cfa_reps(mode)
    if (is.null(sens_reps)) sens_reps <- ts_cfa_sens_reps(mode)

    null_work <- function(i) {
        ts_cfa_null_cell(design$null[i, ], conditions, reps,
                         seed + 100000L * (i - 1L))
    }
    apply_cells <- function(x, work) {
        if (cores > 1L) parallel::mclapply(x, work, mc.cores = cores) else lapply(x, work)
    }
    null_results <- apply_cells(seq_len(nrow(design$null)), null_work)
    null_summary <- do.call(rbind, lapply(null_results, `[[`, "summary"))
    null_stats <- stats::setNames(
        lapply(null_results, `[[`, "stats"),
        vapply(null_results, `[[`, character(1), "key")
    )

    power_work <- function(i) {
        cell <- design$power[i, ]
        spec <- power_conditions[power_conditions$condition == cell$condition, ]
        dat <- ts_cfa_cell(
            p = cell$p, n = cell$n, condition = cell$condition,
            factor_phi = spec$factor_phi, resid_phi = spec$resid_phi,
            resid_hetero = spec$resid_hetero, heavy = spec$heavy,
            omitted = spec$omitted, reps = reps,
            seed = seed + 500000L + 100000L * (i - 1L)
        )
        null_key <- paste(cell$p, cell$n, spec$matched, sep = "_")
        summary <- ts_cfa_summarize(
            dat, cell$p, cell$n, cell$condition, reps, NA_real_
        )
        if (!is.null(null_stats[[null_key]])) {
            summary <- ts_cfa_size_matched(
                summary, null_stats[[null_key]], dat
            )
        }
        summary
    }
    power_summary <- if (nrow(design$power)) {
        do.call(rbind, apply_cells(seq_len(nrow(design$power)), power_work))
    } else {
        NULL
    }

    sens_work <- function(i) {
        cell <- sens_cells[i, ]
        spec <- conditions[conditions$condition == cell$condition, ]
        dat <- ts_cfa_sens_cell(
            p = cell$p, n = cell$n, factor_phi = spec$factor_phi,
            resid_phi = spec$resid_phi, resid_hetero = spec$resid_hetero,
            heavy = spec$heavy, estimator = cell$estimator, lag = cell$lag,
            bw_multiplier = cell$bw_multiplier, reps = sens_reps,
            seed = seed + 900000L + 100000L * (i - 1L)
        )
        ts_cfa_sens_summarize(dat, cell, sens_reps)
    }
    sensitivity <- if (nrow(sens_cells)) {
        do.call(rbind, apply_cells(seq_len(nrow(sens_cells)), sens_work))
    } else {
        NULL
    }

    list(
        mode = mode,
        reps = reps,
        sens_reps = sens_reps,
        cores = cores,
        seed = seed,
        design = design,
        null = null_summary,
        power = power_summary,
        sensitivity = sensitivity,
        versions = list(
            R = as.character(getRversion()),
            lavaan = as.character(utils::packageVersion("lavaan")),
            sandwich = if (requireNamespace("sandwich", quietly = TRUE)) {
                as.character(utils::packageVersion("sandwich"))
            } else {
                NA_character_
            }
        )
    )
}

ts_cfa_flag <- function(rate) {
    ifelse(!is.finite(rate), NA, rate < .035 | rate > .065)
}

ts_cfa_primary <- function(results) {
    results$n == 100L & grepl("^power_", results$condition) == FALSE
}

ts_cfa_recommendation <- function(results) {
    primary <- results[ts_cfa_primary(results), , drop = FALSE]
    methods <- c("raw", "oracle", "qs_sb", "qs_ss", "han_sb", "han_ss")
    labels <- c("Raw ML", "Oracle scale", "QS-SB", "QS shifted",
                "Hannan-SB", "Hannan shifted")
    out <- lapply(seq_along(methods), function(i) {
        method <- methods[i]
        rates <- primary[[paste0("reject_", method)]]
        usable <- primary[[switch(method,
            raw = "usable_raw", oracle = "usable_raw",
            qs_sb = "usable_qs", qs_ss = "usable_qs",
            han_sb = "usable_han", han_ss = "usable_han"
        )]]
        eligible <- method != "oracle" | is.finite(rates)
        flagged <- sum(ts_cfa_flag(rates[eligible]), na.rm = TRUE)
        failed <- sum((primary$reps - usable)[eligible] >
                      .05 * primary$reps[eligible])
        data.frame(
            method = labels[i],
            primary_cells = sum(eligible),
            flagged = flagged,
            failure_flagged = failed,
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, out)
}

ts_cfa_ci <- function(rate, mcse) {
    out <- rep(NA_character_, length(rate))
    ok <- is.finite(rate) & is.finite(mcse)
    out[ok] <- sprintf(
        "[%.3f, %.3f]",
        pmax(0, rate[ok] - 1.96 * mcse[ok]),
        pmin(1, rate[ok] + 1.96 * mcse[ok])
    )
    out
}

ts_cfa_failures <- function(null) {
    data.frame(
        condition = null$condition, p = null$p, n = null$n, reps = null$reps,
        unusable_raw = null$reps - null$usable_raw,
        unusable_qs = null$reps - null$usable_qs,
        unusable_han = null$reps - null$usable_han,
        stringsAsFactors = FALSE
    )
}

ts_cfa_regime <- function(condition) {
    ifelse(condition %in% c("iid", "factor_ar"), "white residual",
           ifelse(condition %in% c("resid_common", "resid_hetero"),
                  "autocorrelated residual", "heavy-tailed"))
}

ts_cfa_group_table <- function(results) {
    primary <- results$null[ts_cfa_primary(results$null), , drop = FALSE]
    regime <- ts_cfa_regime(primary$condition)
    groups <- c("white residual", "autocorrelated residual", "heavy-tailed")
    labels <- c(raw = "Raw ML", oracle = "Oracle scale", qs_sb = "QS-SB",
                qs_ss = "QS shifted", han_sb = "Hannan-SB",
                han_ss = "Hannan shifted")
    cell <- function(rate, flagged, cells) {
        if (!cells) return("none usable")
        sprintf("%.1f%% (%d/%d)", 100 * rate, flagged, cells)
    }
    rows <- lapply(names(labels), function(method) {
        rates <- primary[[paste0("reject_", method)]]
        values <- vapply(groups, function(g) {
            sel <- regime == g & is.finite(rates)
            cell(mean(rates[sel]), sum(ts_cfa_flag(rates[sel]), na.rm = TRUE),
                 sum(sel))
        }, character(1))
        data.frame(method = labels[[method]], white_residual = values[[1L]],
                   autocorrelated_residual = values[[2L]],
                   heavy_tailed = values[[3L]], stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

ts_cfa_findings <- function(results) {
    primary <- results$null[ts_cfa_primary(results$null), , drop = FALSE]
    labels <- c(raw = "Raw ML", oracle = "Oracle scale", qs_sb = "QS-SB",
                qs_ss = "QS shifted", han_sb = "Hannan-SB",
                han_ss = "Hannan shifted")
    lines <- character(0)
    for (method in names(labels)) {
        rates <- primary[[paste0("reject_", method)]]
        ok <- is.finite(rates)
        if (!any(ok)) {
            lines <- c(lines, sprintf("- %s: no usable primary cells.",
                                      labels[[method]]))
            next
        }
        lo <- which.min(rates)
        hi <- which.max(rates)
        lines <- c(lines, sprintf(
            paste0("- %s: %.1f%% (p%d, %s) to %.1f%% (p%d, %s) over ",
                   "%d primary cells."),
            labels[[method]], 100 * rates[lo], primary$p[lo],
            primary$condition[lo], 100 * rates[hi], primary$p[hi],
            primary$condition[hi], sum(ok)
        ))
    }
    c("### Summary by method", "", lines, "",
      "### Calibration by dynamic regime", "",
      paste0("Mean rejection rate over the T = 100 primary cells, with the ",
             "number of flagged cells out of the cells in that regime."),
      "",
      knitr::kable(ts_cfa_group_table(results), format = "pipe"),
      "")
}

ts_cfa_conclusion <- function(results) {
    primary <- results$null[ts_cfa_primary(results$null), , drop = FALSE]
    methods <- c(qs_sb = "QS-SB", qs_ss = "QS shifted",
                 han_sb = "Hannan-SB", han_ss = "Hannan shifted")
    detail <- lapply(names(methods), function(method) {
        rates <- primary[[paste0("reject_", method)]]
        usable <- primary[[if (grepl("^qs", method)) "usable_qs" else "usable_han"]]
        flagged <- which(ts_cfa_flag(rates))
        list(
            label = methods[[method]],
            flagged = flagged,
            conservative = sum(rates < .035, na.rm = TRUE),
            liberal = sum(rates > .065, na.rm = TRUE),
            failed = sum(primary$reps - usable > .05 * primary$reps)
        )
    })
    lines <- vapply(detail, function(d) {
        where <- if (length(d$flagged)) {
            paste(sprintf("p%d/%s", primary$p[d$flagged],
                          primary$condition[d$flagged]), collapse = ", ")
        } else {
            "none"
        }
        sprintf(
            paste0("- %s: flagged in %d of %d primary cells (%d conservative, ",
                   "%d liberal: %s); failure flags %d."),
            d$label, length(d$flagged), nrow(primary), d$conservative,
            d$liberal, where, d$failed
        )
    }, character(1))
    counts <- vapply(detail, function(d) length(d$flagged), integer(1))
    best <- which.min(counts)
    verdict <- if (counts[[best]] == 0L) {
        sprintf(
            paste0("%s had no size flags in this run. That alone does not ",
                   "establish acceptable failure rates, tuning robustness, or ",
                   "a case for a public option."),
            detail[[best]]$label
        )
    } else {
        sprintf(
            paste0("The closest method is %s with %d of %d primary cells ",
                   "flagged (%d conservative, %d liberal), so no method is ",
                   "calibrated across the primary conditions and the correction ",
                   "stays experimental."),
            detail[[best]]$label, counts[[best]], nrow(primary),
            detail[[best]]$conservative, detail[[best]]$liberal
        )
    }
    c(lines, "", verdict)
}

ts_cfa_design_lines <- function(results) {
    conditions <- ts_cfa_conditions()
    conditions <- conditions[conditions$condition %in% results$design$null$condition, ]
    conditions$resid_phi <- ifelse(
        conditions$resid_hetero, "seq(.2, .8, length.out = p)", conditions$resid_phi
    )
    conditions$innovations <- ifelse(conditions$heavy, "standardized chi-square(1)", "Gaussian")
    conditions$oracle_scale <- ifelse(is.finite(conditions$oracle_c),
                                      format(conditions$oracle_c), "not available")
    conditions <- conditions[, c("condition", "factor_phi", "resid_phi",
                                "innovations", "oracle_scale")]
    null_cells <- results$design$null
    power_cells <- results$design$power
    c(
        "## Design",
        "",
        paste0(
            "Each replicate draws a ", "(p + 1)-column matrix of independent ",
            "innovations, initializes the process with its first row, and ",
            "updates every later row with `phi * previous + sqrt(1 - phi^2) * ",
            "current`. The factor is column 1 and the loadings are .8. The ",
            "Gaussian null starts in stationarity with unit residual variances. ",
            "The heavy-tailed innovations are independent `(chi-square(1) - 1) / ",
            "sqrt(2)` draws, with finite fourth moments. The heavy-tailed AR ",
            "process uses a 200-step burn-in to approximate stationarity."
        ),
        "",
        knitr::kable(conditions, digits = 4, format = "pipe"),
        "",
        sprintf(
            paste0("Null cells: %d (p in {%s}, T in {%s}), %d replicates each. ",
                   "Power cells: %d (T = 100, omitted residual covariance .3). ",
                   "Tuning cells: %d (%d replicates each). Seeds are the base ",
                   "seed plus `100000 * (i - 1) + r` for cell i and replicate r, ",
                   "with offsets of 500000 for power and 900000 for tuning."),
            nrow(null_cells), paste(sort(unique(null_cells$p)), collapse = ", "),
            paste(sort(unique(null_cells$n)), collapse = ", "), results$reps,
            nrow(power_cells), nrow(ts_cfa_sensitivity_cells(results$mode)),
            results$sens_reps
        ),
        ""
    )
}

ts_cfa_report <- function(results, path) {
    version_line <- sprintf(
        paste0("R %s, lavaan %s, sandwich %s; mode %s, %d replicates (%d for ",
               "tuning sensitivity), %d workers, seed %d."),
        results$versions$R, results$versions$lavaan, results$versions$sandwich,
        results$mode, results$reps, results$sens_reps, results$cores,
        results$seed
    )
    null_table <- results$null[, c(
        "condition", "p", "n", "reps", "converged", "admissible",
        "usable_raw", "usable_qs", "usable_han", "usable_common",
        "reject_raw", "reject_oracle", "reject_qs_sb", "reject_qs_ss",
        "reject_han_sb", "reject_han_ss", "mean_bw", "mean_c_sb_qs",
        "mean_c_ss_qs", "mean_c_sb_han", "mean_c_ss_han"
    )]
    intervals <- null_table[, c("condition", "p", "n")]
    for (method in c("raw", "oracle", "qs_sb", "qs_ss", "han_sb", "han_ss")) {
        intervals[[method]] <- ts_cfa_ci(results$null[[paste0("reject_", method)]],
                                        results$null[[paste0("mcse_", method)]])
    }
    common_table <- results$null[, c(
        "condition", "p", "n", "usable_common",
        "reject_raw_common", "reject_oracle_common", "reject_qs_sb_common",
        "reject_qs_ss_common", "reject_han_sb_common", "reject_han_ss_common"
    )]
    lines <- c(
        "# Serial-dependence correction for one-series CFA: calibration study",
        "",
        paste0("Generated by `data-raw/sim_ts_cfa.R`. ", version_line),
        "",
        paste0(
            "The hypothesis is a one-factor model for the lag-zero covariance ",
            "matrix of one complete, regularly spaced series. Raw ML is the ",
            "uncorrected statistic; Oracle is raw divided by the known theoretical ",
            "Gaussian scale where one exists. QS uses the quadratic-spectral HAC ",
            "long-run covariance; Hannan uses the Gaussian Hannan estimator with a ",
            "Bartlett taper and lag 6. SB is mean-adjusted; shifted is ",
            "scaled-shifted. Rates are at the nominal 5% level."
        ),
        "",
        "## Reproduction",
        "",
        "```sh",
        "TS_CFA_MODE=smoke TS_CFA_REPS=24 TS_CFA_SENS_REPS=12 TS_CFA_CORES=4 Rscript --vanilla data-raw/sim_ts_cfa.R",
        "TS_CFA_MODE=pilot TS_CFA_REPS=1000 TS_CFA_CORES=4 Rscript --vanilla data-raw/sim_ts_cfa.R",
        "TS_CFA_MODE=full TS_CFA_REPS=1000 TS_CFA_CORES=8 Rscript --vanilla data-raw/sim_ts_cfa.R",
        "```",
        "",
        paste0(
            "`TS_CFA_SENS_REPS` sets the replicates for the tuning-sensitivity ",
            "cells (default 500 in the full run)."
        ),
        "",
        ts_cfa_design_lines(results),
        "## Null calibration",
        "",
        knitr::kable(null_table, digits = 4, format = "pipe"),
        "",
        "## Monte Carlo uncertainty",
        "",
        "Approximate 95% Wald intervals for null rejection rates conditional on usable replicates. Wald intervals may be too narrow near zero.",
        "",
        knitr::kable(intervals, format = "pipe"),
        "",
        "## Common-cohort comparison",
        "",
        paste0(
            "Restricted to replicates where the raw fit and both corrected tests are ",
            "all usable, so the methods are compared on the same series."
        ),
        "",
        knitr::kable(common_table, digits = 4, format = "pipe"),
        "",
        "## Unusable replicates",
        "",
        "Counts are relative to the attempted replicates. QS and Hannan count a replicate as usable here only when both corrections are available.",
        "",
        knitr::kable(ts_cfa_failures(results$null), digits = 4, format = "pipe"),
        ""
    )
    if (!is.null(results$power)) {
        power_table <- results$power[, c(
            "condition", "p", "n", "reps", "usable_common",
            "reject_raw", "reject_qs_sb", "reject_qs_ss",
            "reject_han_sb", "reject_han_ss",
            "size_matched_qs_sb", "size_matched_qs_ss",
            "size_matched_han_sb", "size_matched_han_ss"
        )]
        lines <- c(lines,
            "## Power",
            "",
            paste0(
                "An omitted contemporaneous residual covariance of .3 is added to ",
                "the matched null dynamics. Nominal power uses the nominal ",
                "chi-square reference. Size-matched power uses each method's empirical ",
                "95th percentile from the matched null cell at the same p, n, and ",
                "dynamics; the null and power samples are independent replicate sets, ",
                "so a liberal test cannot win on nominal power alone."
            ),
            "",
            knitr::kable(power_table, digits = 4, format = "pipe"),
            ""
        )
    }
    if (!is.null(results$sensitivity)) {
        lines <- c(lines,
            "## Tuning sensitivity",
            "",
            paste0(
                "Each tuning cell uses its own seed block. Comparisons with the ",
                "main lag-6 and automatic-bandwidth results are not paired and ",
                "include Monte Carlo variation. No per-cell tuning is used."
            ),
            "",
            knitr::kable(results$sensitivity, digits = 4, format = "pipe"),
            ""
        )
    }
    recommendation <- ts_cfa_recommendation(results$null)
    lines <- c(lines,
        "## Primary-cell flags",
        "",
        paste0(
            "Primary cells are the T = 100 null cells. A cell is flagged when ",
            "its rejection rate is outside 3.5-6.5% at a nominal 5%, or when more ",
            "than 5% of its replicates are unusable."
        ),
        "",
        knitr::kable(recommendation, digits = 4, format = "pipe"),
        "",
        ts_cfa_findings(results),
        "## Recommendation",
        "",
        ts_cfa_conclusion(results),
        "",
        paste0(
            "This study does not cover irregular sampling schedules, missing ",
            "occasions, lagged dynamics, parameter inference, or measurement ",
            "invariance across people, and it does not establish a default for ",
            "`cluster_fit()`."
        ),
        ""
    )
    writeLines(lines, path)
    invisible(results)
}

if (!identical(Sys.getenv("TS_CFA_DEFINE_ONLY"), "true")) {
    ts_cfa_mode_value <- ts_cfa_mode()
    ts_cfa_results <- ts_cfa_run(
        mode = ts_cfa_mode_value,
        reps = ts_cfa_reps(ts_cfa_mode_value),
        cores = ts_cfa_cores(),
        sens_reps = ts_cfa_sens_reps(ts_cfa_mode_value)
    )
    print(ts_cfa_results$null, digits = 4)
    if (!is.null(ts_cfa_results$power)) print(ts_cfa_results$power, digits = 4)
    if (!is.null(ts_cfa_results$sensitivity)) {
        print(ts_cfa_results$sensitivity, digits = 4)
    }
    saveRDS(ts_cfa_results, "data-raw/sim_ts_cfa.rds")
    ts_cfa_report(ts_cfa_results, "data-raw/sim_ts_cfa.md")
}
