## Nested calibration for timestamp-matched bootstrap; run from package root.
## WESTHOFF_VALIDATION_MODE=pilot WESTHOFF_VALIDATION_CORES=8 \
##   Rscript --vanilla data-raw/sim_westhoff_ts_validation.R

westhoff_validation_design <- function(include_moderate = FALSE) {
    design <- westhoff_design()
    design$power_iid <- c(design$iid, list(omitted = .3, matched = "iid"))
    design$power_residual_2h <- c(design$residual_2h,
                                 list(omitted = .3, matched = "residual_2h"))
    if (include_moderate) {
        design$residual_6h <- list(factor = 4, residual = rep(6, 4), oracle = TRUE)
    }
    design
}

westhoff_validation_schedules <- function(schedules, n) {
    order_n <- order(lengths(lapply(schedules, `[[`, "time")))
    stopifnot(n >= 3L, n <= length(order_n))
    indices <- order_n[round(seq(1L, length(order_n), length.out = n))]
    lapply(indices, function(i) {
        s <- westhoff_prepare(schedules[[i]])
        s$schedule <- i
        s$coverage <- c("shorter", "middle", "longer")[
            ceiling(3 * match(i, order_n) / length(order_n))]
        s
    })
}

westhoff_validation_map <- function(ids, work, cores) {
    out <- if (cores > 1L) {
        parallel::mclapply(ids, work, mc.cores = cores, mc.set.seed = FALSE)
    } else {
        lapply(ids, work)
    }
    stopifnot(all(vapply(out, is.data.frame, logical(1))))
    do.call(rbind, out)
}

westhoff_validation_tie_cutoff <- function(u, alpha = .05) {
    if (!length(u)) return(c(cutoff = NA_real_, weight = NA_real_))
    at <- sort(u)[ceiling(alpha * length(u))]
    c(cutoff = at, weight = (alpha * length(u) - sum(u < at)) / sum(u == at))
}

westhoff_validation_verify <- function() {
    x <- c(rep(.025, 2), rep(.05, 8), rep(1, 90))
    tied <- westhoff_validation_tie_cutoff(x)
    stopifnot(tied[["cutoff"]] == .05, tied[["weight"]] == 3 / 8)
    s <- westhoff_validation_design()
    set.seed(2123)
    y <- westhoff_series(1:100, s$iid)
    set.seed(2123)
    alt <- westhoff_series(1:100, s$power_iid)
    # The alternative changes only indicator 2 given the same component draws.
    stopifnot(identical(y[, -2L], alt[, -2L]), !identical(y[, 2L], alt[, 2L]))
}

westhoff_validation_run <- function(schedules, ns, reps, B, cores) {
    selected <- westhoff_validation_schedules(schedules, ns)
    design <- westhoff_validation_design(include_moderate = B > 0L)
    cells <- expand.grid(schedule = seq_along(selected), scenario = names(design),
                         stringsAsFactors = FALSE)
    work <- function(i) {
        cell <- cells[i, ]
        s <- selected[[cell$schedule]]
        spec <- design[[cell$scenario]]
        rows <- lapply(seq_len(reps), function(r) {
            seed <- 230000L + 10000L * i + r
            set.seed(seed)
            y <- westhoff_series(s$time, spec)
            static <- westhoff_fit(y, s, spec)
            boot <- if (B == 0L) {
                list(pvalue = NA_real_, status = "not_requested")
            } else if (static[["admissible"]] == 1) {
                westhoff_ct_bootstrap(y, s$time, B, seed = seed + 15000000L)
            } else {
                list(pvalue = NA_real_, status = "static_unusable")
            }
            p <- stats::pchisq(static[westhoff_names()], 2, lower.tail = FALSE)
            optional <- function(key, index = 1L) {
                value <- boot[[key]]
                if (length(value) >= index) unname(value[[index]]) else NA_real_
            }
            if (is.finite(optional("raw"))) {
                stopifnot(isTRUE(all.equal(optional("raw"), static[["raw"]],
                                           tolerance = 1e-8)))
            }
            data.frame(scenario = cell$scenario, schedule = s$schedule,
                       coverage = s$coverage, n = length(s$time),
                       as.list(stats::setNames(c(p, boot$pvalue),
                           paste0("p.", c(names(p), "bootstrap")))),
                       bootstrap_status = boot$status,
                       boot_attempted = optional("n_attempted"),
                       boot_valid = optional("n_valid"),
                       boot_lower = optional("pvalue_bounds"),
                       boot_upper = optional("pvalue_bounds", 2L),
                       boot_factor_hours = optional("half_life"),
                       boot_residual_hours = optional("half_life", 2L),
                       check.names = FALSE)
        })
        do.call(rbind, rows)
    }
    westhoff_validation_map(seq_len(nrow(cells)), work, cores)
}

westhoff_validation_methods <- function(x) {
    base <- c("raw", "oracle", "day_ss", "index_qs_sb", "time_6_ss",
              "time_12_ss", "time_24_ss")
    if (any(x$bootstrap_status != "not_requested")) base <- c(base, "bootstrap")
    paste0("p.", base)
}

westhoff_validation_rates <- function(x, strata = FALSE) {
    methods <- westhoff_validation_methods(x)
    split_on <- if (strata) interaction(x$scenario, x$coverage, drop = TRUE) else x$scenario
    rows <- lapply(split(x, split_on), function(d) {
        common <- stats::complete.cases(d[, setdiff(methods, "p.oracle")])
        do.call(rbind, lapply(methods, function(method) {
            if (method == "p.oracle" && all(is.na(d[[method]]))) return(NULL)
            available <- is.finite(d[[method]])
            n <- sum(available)
            k <- sum(d[[method]][available] <= .05)
            ci <- if (n) stats::binom.test(k, n)$conf.int else rep(NA_real_, 2L)
            data.frame(scenario = d$scenario[1L],
                       coverage = if (strata) d$coverage[1L] else "all",
                       method = sub("^p\\.", "", method), attempted = nrow(d),
                       usable = n, unusable_pct = 100 * (1 - n / nrow(d)),
                       reject_pct = if (n) 100 * k / n else NA_real_,
                       lo_pct = 100 * ci[1L], hi_pct = 100 * ci[2L],
                       common_n = sum(common),
                       common_pct = 100 * mean(d[[method]][common] <= .05))
        }))
    })
    do.call(rbind, rows)
}

westhoff_validation_power <- function(x) {
    design <- westhoff_validation_design()
    power <- x[grepl("^power_", x$scenario), ]
    if (!nrow(power)) return(NULL)
    do.call(rbind, lapply(split(power, power$scenario), function(d) {
        matched <- x[x$scenario == design[[d$scenario[1L]]]$matched, ]
        do.call(rbind, lapply(setdiff(westhoff_validation_methods(x), "p.oracle"),
                            function(m) {
            u <- matched[[m]][is.finite(matched[[m]])]
            v <- d[[m]][is.finite(d[[m]])]
            # Randomize only at the cutoff to handle the bootstrap's
            # discrete p-values. Compute rejection probabilities directly.
            tied <- westhoff_validation_tie_cutoff(u)
            at <- tied[["cutoff"]]
            fraction <- tied[["weight"]]
            power_reject <- if (length(v) && is.finite(at)) {
                100 * mean((v < at) + fraction * (v == at))
            } else {
                NA_real_
            }
            data.frame(scenario = d$scenario[1L], method = sub("^p\\.", "", m),
                       null_usable = length(u), power_usable = length(v),
                       cutoff = at, tie_weight = fraction,
                       nominal_pct = if (length(v)) 100 * mean(v <= .05) else NA_real_,
                       size_matched_pct = power_reject)
        }))
    }))
}

westhoff_validation_report <- function(x, ns, reps, B, cores, mode, path) {
    null <- x[!grepl("^power_", x$scenario), ]
    overall <- westhoff_validation_rates(null)
    power <- westhoff_validation_power(x)
    strata <- westhoff_validation_rates(null, strata = TRUE)
    failures <- as.data.frame(table(scenario = null$scenario,
                                    status = null$bootstrap_status))
    bootstrap_draws <- if (B > 0L) do.call(rbind, lapply(split(null, null$scenario), function(d) {
        tested <- is.finite(d$p.bootstrap)
        data.frame(scenario = d$scenario[1L],
                   attempted_draws = sum(d$boot_attempted, na.rm = TRUE),
                   valid_draws = sum(d$boot_valid, na.rm = TRUE),
                   usable_outer = sum(tested),
                   bounds_straddle_5pct = sum(tested & d$boot_lower <= .05 &
                                              d$boot_upper > .05, na.rm = TRUE),
                   median_factor_hours = stats::median(d$boot_factor_hours, na.rm = TRUE),
                   median_residual_hours = stats::median(d$boot_residual_hours, na.rm = TRUE))
    }))
    stress <- overall[overall$scenario == "residual_12h", ]
    stress_rate <- function(method) stress$reject_pct[match(method, stress$method)]
    screen <- do.call(rbind, lapply(split(overall, overall$method), function(d) {
        data.frame(method = d$method[1L], scenarios = nrow(d),
                   outside_band = sum(d$reject_pct < 3.5 | d$reject_pct > 6.5,
                                      na.rm = TRUE),
                   no_rate = sum(!is.finite(d$reject_pct)),
                   failure_flags = sum(d$unusable_pct > 5))
    }))
    tab <- function(d) knitr::kable(d, digits = 2, format = "pipe", row.names = FALSE)
    lines <- c(
        "# Westhoff EMA: extended timestamp-aware CFA validation", "",
        sprintf("Mode `%s`: %d schedules, %d replicates per schedule/scenario, %d bootstrap draws, %d workers.",
                mode, ns, reps, B, cores), "",
        sprintf("R %s; lavaan %s; sandwich %s; openesm %s.", getRversion(),
                utils::packageVersion("lavaan"), utils::packageVersion("sandwich"),
                utils::packageVersion("openesm")), "",
        "The target is the static lag-zero, four-item, one-factor covariance null (2 df) across answered prompts. No metric, scalar, or pooled tests are evaluated.", "",
        "```sh",
        sprintf(paste0("OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 WESTHOFF_VALIDATION_MODE=%s ",
                       "WESTHOFF_VALIDATION_SCHEDULES=%d WESTHOFF_VALIDATION_REPS=%d ",
                       "WESTHOFF_VALIDATION_DRAWS=%d WESTHOFF_VALIDATION_CORES=%d \\"),
                mode, ns, reps, B, cores),
        "  Rscript --vanilla data-raw/sim_westhoff_ts_validation.R",
        "```", "",
        paste0("Data and metadata are pinned to openESM Westhoff 2.0.0. Schedules ",
               "are selected at evenly spaced ranks of answered-prompt counts. Coverage ",
               "strata are thirds of that ordering (including ranks tied on prompt count). ",
               "All methods use the same replicates within a cell. The six nulls match ",
               "the [first study](sim_westhoff_ts_cfa.md). Power alternatives omit ",
               "a residual covariance of .3 between the first two items. Nested ",
               "runs additionally include a common 6-hour residual half-life."), "",
        if (B > 0L) paste0(
            "Bootstrap nuisance parameters are re-estimated on every usable outer ",
            "replicate. An OU likelihood in the residual-only directions estimates a ",
            "single shared residual half-life; a pairwise likelihood in the mixed ",
            "factor direction estimates the factor half-life. Both include a white ",
            "noise option. Inner series are generated at the exact outer timestamps ",
            "under the fitted Gaussian null, with fresh static CFA fits. A +1 tail ",
            "probability is available only with at least 95% usable inner draws. ",
            "Bounds count all failed inner fits first as non-exceedances and then ",
            "as exceedances. The outer analysis checks the procedure, not an oracle ",
            "supplied with the true dynamics."
        ) else "This run evaluates only the non-bootstrap benchmarks.", "",
        if (mode == "pilot") paste0(
            "**Pilot only.** The outer sample is too small for the 3.5–6.5% screening ",
            "rule to establish calibration; the inner draw count is also coarse."
        ), "",
        "## Calibration screening", "",
        paste0("Flag size outside 3.5–6.5% at nominal 5% and unusable fits above 5%. ",
               "Rates condition on a usable test. Approximate Monte Carlo uncertainty ",
               "is summarized with binomial intervals; schedules are held fixed. ",
               "`common_pct` restricts to replicates usable by all non-oracle methods."), "",
        tab(screen), "",
        if (mode == "benchmarks") c(sprintf(paste0(
            "With 12-hour residual half-lives, day clustered scaled-shifted rejected ",
            "%.1f%% and index QS–SB rejected %.1f%% at nominal 5%%. This scenario ",
            "is a sensitivity check, not an estimate of persistence in the observed ",
            "Westhoff outcomes."),
            stress_rate("day_ss"), stress_rate("index_qs_sb")), ""),
        "## Null results", "", tab(overall), "",
        "## Non-null results", "",
        paste0("Size-matched power uses the matched null's empirical p-value cutoff. ",
               "Ties at the cutoff are assigned fractional rejection probability ",
               "to calibrate to 5% on that simulated null. Pilot cutoffs are unstable."), "",
        tab(power), "",
        if (B > 0L) c("## Bootstrap outcomes", "", tab(subset(failures, Freq > 0)), "",
                      tab(bootstrap_draws), "",
                      if (mode == "pilot") {
                          boot <- overall[overall$method == "bootstrap", ]
                          sprintf(paste0(
                              "The current bootstrap missed the availability target in ",
                              "%d of %d null scenarios (%.1f–%.1f%% unusable). ",
                              "Rates among usable fits do not validate the procedure. ",
                              "Before a larger rate study, diagnose the inner CFA ",
                              "failures and evaluate one prespecified boundary-handling ",
                              "policy applied identically to observed and simulated fits."
                          ), sum(boot$unusable_pct > 5), nrow(boot),
                          min(boot$unusable_pct), max(boot$unusable_pct))
                      }, ""),
        "## Calibration by coverage", "", tab(strata), "",
        "This study conditions on the observed response mask. It does not model informative nonresponse, compare day- versus time-of-day-adjusted measurement models, or supply revised pooled Westhoff p-values."
    )
    writeLines(lines, path)
    invisible(screen)
}

westhoff_validation_setting <- function(key, default, min, max = .Machine$integer.max) {
    x <- suppressWarnings(as.numeric(Sys.getenv(key, as.character(default))))
    if (!is.finite(x) || x != floor(x) || x < min || x > max) {
        stop("Invalid setting: ", key, call. = FALSE)
    }
    as.integer(x)
}

if (sys.nframe() == 0L) {
    devtools::load_all(".", quiet = TRUE)
    source("data-raw/sim_westhoff_ts_cfa.R")
    westhoff_validation_verify()
    mode <- match.arg(Sys.getenv("WESTHOFF_VALIDATION_MODE", "pilot"),
                      c("pilot", "benchmarks", "full"))
    defaults <- switch(mode, pilot = c(9, 4, 39), benchmarks = c(113, 20, 0),
                       full = c(36, 60, 199))
    ns <- westhoff_validation_setting("WESTHOFF_VALIDATION_SCHEDULES", defaults[1L], 3)
    reps <- westhoff_validation_setting("WESTHOFF_VALIDATION_REPS", defaults[2L], 1, 9999)
    B <- westhoff_validation_setting("WESTHOFF_VALIDATION_DRAWS", defaults[3L], 0)
    if (B > 0L) source("data-raw/westhoff_ct_bootstrap.R")
    cores <- westhoff_validation_setting("WESTHOFF_VALIDATION_CORES", 1, 1)
    schedules <- westhoff_schedules()
    x <- westhoff_validation_run(schedules, ns, reps, B, cores)
    stem <- paste0("data-raw/sim_westhoff_ts_validation_", mode)
    saveRDS(x, paste0(stem, ".rds"))
    print(westhoff_validation_report(x, ns, reps, B, cores, mode,
                                     paste0(stem, ".md")), row.names = FALSE)
}
