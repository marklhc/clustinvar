## Observed sensitivity analysis only; no validated tests or pooling.
## Rscript --vanilla data-raw/westhoff_observed_diagnostics.R

westhoff_observed_series <- function(x) {
    x <- x[order(x$response_time), ]
    time <- as.numeric(x$response_time) / 3600
    start <- as.numeric(x$start_date) / 3600
    scheduled <- as.numeric(x$scheduled_time) / 3600
    y <- as.matrix(x[, c("depressed", "anxious", "stressed", "angry")]) / 20
    colnames(y) <- paste0("y", 1:4)
    list(y = y, time = time, start = start, scheduled = scheduled, day = x$day)
}

westhoff_observed_mlr <- function(y, expected_raw) {
    if (!is.finite(expected_raw)) return(NA_real_)
    fit <- tryCatch(suppressWarnings(lavaan::cfa(
        "tsf =~ y1 + y2 + y3 + y4", data = as.data.frame(y),
        estimator = "MLR", likelihood = "normal", std.lv = TRUE,
        meanstructure = FALSE, baseline = FALSE
    )), error = function(e) NULL)
    if (is.null(fit) || !lavaan::lavInspect(fit, "converged") ||
        !suppressWarnings(lavaan::lavInspect(fit, "post.check"))) return(NA_real_)
    tests <- lavaan::lavInspect(fit, "test")
    k <- tests$yuan.bentler.mplus
    if (isTRUE(all.equal(tests$standard$stat, expected_raw, tolerance = 1e-6)) &&
        isTRUE(is.finite(k$scaling.factor) && k$scaling.factor > 0)) k$stat else NA_real_
}

westhoff_observed_moments <- function(y, raw, time, day) {
    if (!is.finite(raw)) return(NULL)
    n <- nrow(y)
    yc <- sweep(y, 2L, colMeans(y), "-")
    S <- crossprod(yc) / n
    fit <- suppressWarnings(clustinvar:::.ts_cfa_fit(S, n, "tsf =~ y1+y2+y3+y4"))
    B <- tryCatch(westhoff_projection(fit), error = function(e) NULL)
    if (is.null(B)) return(NULL)
    idx <- clustinvar:::.ts_cfa_vech_index(4L)
    W <- sweep(yc[, idx[, 1L]] * yc[, idx[, 2L]], 2L, S[idx], "-")
    Z <- W %*% B
    products <- tcrossprod(Z)
    mean0 <- sum(diag(products)) / n
    if (!is.finite(mean0) || mean0 <= 0) return(NULL)
    tri <- lower.tri(products)
    hours <- abs(outer(time, time, "-"))[tri]
    bins <- cut(hours, breaks = c(0, 3, 6, 12, 24, 48, Inf), right = FALSE)
    relation <- ifelse(outer(day, day, "==")[tri], "same day", "different days")
    df <- data.frame(relation, bin = bins, dot = products[tri] / mean0)
    pairs <- stats::aggregate(dot ~ relation + bin, df, function(v) c(n = length(v), mean = mean(v)))
    data.frame(relation = pairs$relation, bin = pairs$bin,
               pairs = pairs$dot[, "n"], mean_dot = pairs$dot[, "mean"])
}

westhoff_observed <- function(z = westhoff_answered()) {
    groups <- unname(split(z, z$id))
    methods <- c("raw", "mlr", "day_ss", "index_qs_sb", "time_6_ss",
                 "time_12_ss", "time_24_ss", "scheduled_12_ss", "start_12_ss")
    one <- function(x) {
        a <- westhoff_observed_series(x)
        s <- westhoff_prepare(a)
        s$kernels$start_12 <- pmax(1 - abs(outer(a$start, a$start, "-")) / 12, 0)
        st <- westhoff_fit(a$y, s, list())
        st["mlr"] <- westhoff_observed_mlr(a$y, st[["raw"]])
        score <- stats::setNames(as.numeric(st[methods]), methods)
        list(score = score, n = nrow(a$y), converged = st[["converged"]],
             admissible = st[["admissible"]],
             clock = c(response_before_start = any(a$time < a$start),
                       response_before_scheduled = any(a$time < a$scheduled),
                       start_nonincreasing_in_response_order = any(diff(a$start) <= 0),
                       scheduled_nonincreasing_in_response_order = any(diff(a$scheduled) <= 0)),
             moments = westhoff_observed_moments(a$y, st[["raw"]], a$time, a$day))
    }
    res <- lapply(groups, one)
    scores <- do.call(rbind, lapply(res, `[[`, "score"))
    cut <- stats::qchisq(.95, 2L)
    eligible <- is.finite(scores)
    common <- apply(eligible, 1L, all)
    time_common <- apply(eligible[, methods != "mlr", drop = FALSE], 1L, all)
    flag <- scores > cut
    comparisons <- data.frame(
        method = methods, usable = colSums(eligible),
        above_nominal_5pct_cutoff = colSums(flag, na.rm = TRUE),
        time_common_above_cutoff = ifelse(methods == "mlr", NA_integer_,
            colSums(flag[time_common, , drop = FALSE], na.rm = TRUE)),
        common_usable = sum(common), common_above_cutoff = colSums(flag[common, , drop = FALSE]),
        above_only_for_raw = colSums(!flag[common, , drop = FALSE] & flag[common, "raw"]),
        above_only_for_method = colSums(flag[common, , drop = FALSE] & !flag[common, "raw"]),
        row.names = NULL
    )
    clock <- colSums(do.call(rbind, lapply(res, `[[`, "clock")))
    moments <- do.call(rbind, lapply(res, `[[`, "moments"))
    dependence <- do.call(rbind, lapply(split(moments, list(moments$relation, moments$bin),
                                             drop = TRUE), function(d) {
        data.frame(relation = d$relation[1L], response_gap_hours = d$bin[1L],
                   people = nrow(d), pairs = sum(d$pairs),
                   median = stats::median(d$mean_dot),
                   q25 = unname(stats::quantile(d$mean_dot, .25)),
                   q75 = unname(stats::quantile(d$mean_dot, .75)))
    }))
    n <- vapply(res, `[[`, numeric(1), "n")
    coverage <- do.call(rbind, lapply(split(seq_along(n), cut(n, c(0, 89, 99, Inf))),
                                      function(i) {
        data.frame(min_prompts = min(n[i]), max_prompts = max(n[i]), people = length(i),
                   common_usable = sum(common[i]), raw_above = sum(flag[i[common[i]], "raw"]),
                   day_above = sum(flag[i[common[i]], "day_ss"]),
                   index_above = sum(flag[i[common[i]], "index_qs_sb"]))
    }))
    list(comparisons = comparisons, dependence = dependence, coverage = coverage,
         clock_flags = data.frame(flag = names(clock), people = unname(clock)),
         fit_counts = c(attempted = length(groups),
                        converged = sum(vapply(res, `[[`, numeric(1), "converged")),
                        admissible = sum(vapply(res, `[[`, numeric(1), "admissible")),
                        time_common = sum(time_common)),
         clock_quantiles = westhoff_audit(westhoff_schedules(z)),
         beep_means = westhoff_beep_means(z))
}

westhoff_observed_report <- function(x, path) {
    tab <- function(d) knitr::kable(d, digits = 3, row.names = FALSE, format = "pipe")
    lines <- c(
        "# Westhoff observed outcomes: descriptive time-series sensitivity", "",
        "**Exploratory comparisons, not calibrated Westhoff inference.** No pooled or invariance tests were run.", "",
        paste0("The [openESM Westhoff 2.0.0 dataset](https://openesmdata.org/datasets/0008_westhoff/) ",
               "uses five semi-random prompts per day across 21 days. We fit the vignette's ",
               "four-item one-factor configural covariance model (2 df) separately to each ",
               "participant's complete rows. No person identifiers are reported."), "",
        "```sh", "Rscript --vanilla data-raw/westhoff_observed_diagnostics.R", "```", "",
        "## Same-participant comparison", "",
        sprintf("%d attempted; %d converged; %d converged and admissible.",
                x$fit_counts[["attempted"]], x$fit_counts[["converged"]],
                x$fit_counts[["admissible"]]), "",
        paste0("The cutoff is the nominal 5% chi-square threshold, not a validated ",
               "decision rule for these data. The time-series common cohort has ",
               x$fit_counts[["time_common"]], " participants and excludes MLR. ",
               "The other common columns use the intersection across all methods ",
               "including MLR; the last two columns ",
               "show changes in either direction against raw ML. MLR is a fresh ",
               "complete-row, independence-based comparator, not a serial correction ",
               "or a reproduction of all FIML/Swain and screening choices in the vignette."), "",
        tab(x$comparisons), "",
        "### Common cohort by prompt coverage", "", tab(x$coverage), "",
        "## Dependence in CFA discrepancy directions", "",
        paste0("For each admissible fit, project centered sample-covariance moments ",
               "into the two expected-information discrepancy directions. Estimate ",
               "the mean signed dot product for each gap/day bin, divided by that ",
               "participant's lag-zero trace. Summarize the resulting ratios across ",
               "participants with available pairs. These are descriptive; centering ",
               "and estimating the CFA from short series can bias them. Signed ",
               "averages can hide persistent variance in particular directions or ",
               "participants and do not prove cross-day independence."), "",
        tab(x$dependence), "",
        "## Clock and diurnal audit", "",
        paste0("Response time is primary, with 12-hour start- and scheduled-time ",
               "alternatives for Bartlett scaled-shifted. The same item rows are ",
               "retained. Alternative-clock kernels depend on pairwise distances, ",
               "so they do not require reordering the responses."), "",
        tab(x$clock_quantiles), "", tab(x$clock_flags), "",
        "Mean deviations from each participant's overall mean by scheduled beep (original 0–100 scale). No detrending was used.", "",
        tab(x$beep_means), "",
        "Different nominal flags show sensitivity to the reference distribution, not changes in the fitted static model or evidence for measurement invariance."
    )
    writeLines(lines, path)
    invisible(x)
}

if (sys.nframe() == 0L) {
    devtools::load_all(".", quiet = TRUE)
    source("data-raw/sim_westhoff_ts_cfa.R")
    westhoff_observed_report(westhoff_observed(), "data-raw/westhoff_observed_diagnostics.md")
}
