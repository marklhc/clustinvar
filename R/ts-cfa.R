#' Serial-dependence-corrected chi-square test for a single time series
#'
#' Tests whether a one-factor model fits the contemporaneous (lag-zero)
#' covariance matrix of one complete, regularly spaced multivariate time series.
#' The ordinary normal-theory chi-square is replaced by a Satorra--Bentler or
#' scaled-shifted statistic that uses a long-run covariance matrix of the sample
#' covariance moments instead of the independent-observation covariance.
#'
#' @param y A numeric matrix or data frame of continuous indicators, with one row
#'   per occasion and one column per indicator. At least four uniquely named
#'   indicators are required. Missing and non-finite values are rejected.
#' @param time A numeric vector with one strictly increasing, consecutive
#'   integer occasion value per row of `y`. Gaps, duplicates, and unsorted rows
#'   are rejected. This must be the actual occasion index on a regular schedule,
#'   not ranks assigned to retained rows.
#' @param gamma Character string selecting the long-run covariance estimator.
#'   `"hac_qs"` uses a quadratic-spectral kernel HAC estimator (requires the
#'   \pkg{sandwich} package). `"hannan_bartlett"` uses the Gaussian Hannan
#'   estimator with a Bartlett taper.
#' @param bandwidth Optional positive numeric bandwidth for `"hac_qs"`. When
#'   `NULL`, the Andrews bandwidth is computed and returned. Supplying a
#'   bandwidth with `"hannan_bartlett"` is an error.
#' @param lag Optional nonnegative integer lag for `"hannan_bartlett"`.
#'   When `NULL`, `min(6, T - 1)` is used. Supplying a lag with `"hac_qs"` is an
#'   error.
#' @param return_lavaan Logical; retain the fitted lavaan object.
#'
#' @return A list with `status`, `message`, `tests`, `gamma`, `ugamma`, and
#'   `fit`. `tests` is a one-row data frame containing the raw ML statistic,
#'   the Satorra--Bentler statistic, and the scaled-shifted statistic with
#'   their reference degrees of freedom, p-values, scaling factors, shift, and
#'   available trace moments. `status` is `"ok"` when both corrections are
#'   available, `"correction_unavailable"` when the raw fit is usable but a
#'   correction is not, `"inadmissible"` when the fitted solution fails
#'   lavaan's post-check, and `"fit_error"` when no usable fit was obtained.
#'   A correction that cannot be validated is reported as `NA`, never as a
#'   nominal corrected p-value. If the projected long-run covariance fails
#'   validation, both corrections are withheld. `gamma` is the long-run
#'   covariance matrix supplied as `NACOV` to the final fit, and is `NULL`
#'   when the final fit did not use `NACOV` (including raw ML fallback) or
#'   no fit object was obtained. A non-`NULL` `gamma` does not imply that a
#'   correction was reportable. `ugamma` is lavaan's projected long-run
#'   covariance, or `NULL` when unavailable. `fit` is `NULL` unless
#'   `return_lavaan = TRUE`.
#'
#' @details The statistic tests the lag-zero covariance structure only. It does
#'   not test lagged relationships, and it does not establish measurement
#'   invariance across people. The long-run covariance is estimated from the
#'   centered row-wise cross-products. The quadratic-spectral estimator does not
#'   assume Gaussian fourth moments but can be noisy at short series lengths.
#'   The Hannan estimator
#'   drops fourth-order dependence and is therefore a Gaussian approximation.
#'   Neither estimator repairs structural misspecification of the lag-zero model.
#' @keywords internal
.ts_cfa_test <- function(y, time, gamma = c("hac_qs", "hannan_bartlett"),
                          bandwidth = NULL, lag = NULL,
                          return_lavaan = FALSE) {
    gamma <- match.arg(gamma)
    if (!is.logical(return_lavaan) || length(return_lavaan) != 1L ||
        is.na(return_lavaan)) {
        stop("`return_lavaan` must be TRUE or FALSE.", call. = FALSE)
    }
    validated <- .ts_cfa_data(y, time)
    yc <- validated$y
    Tn <- nrow(yc)
    p <- ncol(yc)
    ov.names <- validated$names
    S <- validated$S
    dimnames(S) <- list(ov.names, ov.names)

    if (!is.null(bandwidth) && !identical(gamma, "hac_qs")) {
        stop("`bandwidth` is only used with `gamma = \"hac_qs\"`.", call. = FALSE)
    }
    if (!is.null(lag) && !identical(gamma, "hannan_bartlett")) {
        stop("`lag` is only used with `gamma = \"hannan_bartlett\"`.", call. = FALSE)
    }
    if (!is.null(bandwidth)) {
        if (!is.numeric(bandwidth) || length(bandwidth) != 1L ||
            !is.finite(bandwidth) || bandwidth <= 0) {
            stop("`bandwidth` must be a single finite positive number.",
                 call. = FALSE)
        }
        bandwidth <- as.numeric(bandwidth)
    }
    if (!is.null(lag)) {
        if (!is.numeric(lag) || length(lag) != 1L || !is.finite(lag) ||
            lag != floor(lag) || lag < 0 || lag > Tn - 1L) {
            stop("`lag` must be a single integer between 0 and T - 1.",
                 call. = FALSE)
        }
        lag <- as.integer(lag)
    }

    idx <- .ts_cfa_vech_index(p)
    factor_name <- "tsf"
    while (factor_name %in% ov.names) factor_name <- paste0(factor_name, "_")
    model <- paste(factor_name, "=~", paste(ov.names, collapse = " + "))

    cov_note <- NULL
    if (identical(gamma, "hac_qs")) {
        W <- sweep(yc[, idx[, 1L], drop = FALSE] * yc[, idx[, 2L], drop = FALSE],
                   2L, S[idx], "-")
        estimated <- .ts_cfa_gamma_qs(W, Tn, bandwidth)
        bandwidth <- estimated$bandwidth
        lag <- NA_integer_
        Gamma <- estimated$gamma
        cov_note <- estimated$error
    } else {
        if (is.null(lag)) lag <- min(6L, Tn - 1L)
        bandwidth <- NA_real_
        Gamma <- .ts_cfa_gamma_hannan(yc, lag, idx)
    }

    gamma_ok <- FALSE
    if (is.null(cov_note)) {
        checked <- .ts_cfa_check_gamma(Gamma, p)
        gamma_ok <- checked$ok
        if (gamma_ok) {
            Gamma <- checked$gamma
        } else {
            cov_note <- checked$note
        }
    }

    fit <- NULL
    corrected <- FALSE
    if (gamma_ok) {
        fit <- .ts_cfa_fit(S, Tn, model, Gamma)
        if (inherits(fit, "error")) {
            cov_note <- "corrected CFA fit failed"
            fit <- NULL
        } else {
            corrected <- TRUE
        }
    }
    if (is.null(fit)) {
        fit <- .ts_cfa_fit(S, Tn, model, NULL)
        if (inherits(fit, "error")) {
            return(.ts_cfa_result(
                tests = .ts_cfa_empty_row(Tn, p, gamma, bandwidth, lag,
                                          "fit_error", "CFA fit failed"),
                gamma = NULL, ugamma = NULL, fit = NULL
            ))
        }
    }

    tests <- tryCatch(lavaan::lavInspect(fit, "test"), error = function(e) list())
    converged <- isTRUE(tryCatch(lavaan::lavInspect(fit, "converged"),
                                error = function(e) FALSE))
    admissible <- isTRUE(tryCatch(suppressWarnings(lavaan::lavInspect(fit, "post.check")),
                                 error = function(e) FALSE))
    df <- .ts_cfa_number(tests[["standard"]], "df")
    ugamma <- NULL
    if (corrected) {
        ugamma <- tryCatch(lavaan::lavInspect(fit, "ugamma"),
                           error = function(e) NULL)
    }

    row <- .ts_cfa_row(
        tests = tests, n = Tn, p = p, df = df, gamma = gamma,
        bandwidth = bandwidth, lag = lag, converged = converged,
        admissible = admissible, ugamma = ugamma, corrected = corrected,
        cov_note = cov_note
    )
    .ts_cfa_result(tests = row, gamma = if (corrected) Gamma else NULL,
                    ugamma = ugamma,
                    fit = if (return_lavaan) fit else NULL)
}

.ts_cfa_result <- function(tests, gamma, ugamma, fit) {
    list(
        status = tests$status[[1L]],
        message = tests$note[[1L]],
        tests = tests,
        gamma = gamma,
        ugamma = ugamma,
        fit = fit
    )
}

.ts_cfa_data <- function(y, time) {
    if (is.data.frame(y)) {
        if (!ncol(y) || !all(vapply(y, is.numeric, logical(1)))) {
            stop("`y` must contain only numeric indicator columns.", call. = FALSE)
        }
        y <- as.matrix(y)
    } else if (is.matrix(y)) {
        if (!is.numeric(y)) stop("`y` must be numeric.", call. = FALSE)
    } else {
        stop("`y` must be a numeric matrix or data frame.", call. = FALSE)
    }
    storage.mode(y) <- "double"
    p <- ncol(y)
    if (p < 4L) stop("`y` must contain at least four indicators.", call. = FALSE)
    ov.names <- colnames(y)
    if (is.null(ov.names) || anyNA(ov.names) || any(!nzchar(ov.names))) {
        stop("`y` must have non-empty column names for every indicator.",
             call. = FALSE)
    }
    if (anyDuplicated(ov.names)) {
        stop("Indicator names in `y` must be unique.", call. = FALSE)
    }
    if (any(make.names(ov.names) != ov.names) ||
        any(!grepl("^[A-Za-z.][A-Za-z0-9._]*$", ov.names)) ||
        any(ov.names == ".")) {
        stop("Indicator names must be valid, unambiguous lavaan identifiers.",
             call. = FALSE)
    }
    if (!is.numeric(time) || !is.null(dim(time)) || length(time) != nrow(y)) {
        stop("`time` must be a numeric vector with one value per row of `y`.",
             call. = FALSE)
    }
    if (anyNA(time) || any(!is.finite(time))) {
        stop("`time` must contain only finite values.", call. = FALSE)
    }
    if (any(time != round(time))) {
        stop("`time` must contain integer occasion values.", call. = FALSE)
    }
    if (nrow(y) <= p) {
        stop("`y` must have more occasions than indicators.", call. = FALSE)
    }
    if (any(!is.finite(y))) {
        stop("`y` must contain only finite values; missing data are not supported.",
             call. = FALSE)
    }
    if (any(diff(time) != 1)) {
        stop(paste0("`time` must be a strictly increasing consecutive integer ",
                    "index with one value per row of `y`; gaps, duplicates, ",
                    "and unsorted rows are not supported."), call. = FALSE)
    }
    yc <- sweep(y, 2L, colMeans(y), "-")
    S <- crossprod(yc) / nrow(yc)
    eig <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
    if (min(eig) <= sqrt(.Machine$double.eps) * max(1, max(eig))) {
        stop("The sample covariance matrix of `y` is not positive definite.",
             call. = FALSE)
    }
    list(y = yc, S = S, names = ov.names)
}

.ts_cfa_vech_index <- function(p) {
    which(lower.tri(matrix(0, p, p), diag = TRUE), arr.ind = TRUE)
}

.ts_cfa_gamma_qs <- function(W, Tn, bandwidth = NULL) {
    if (!requireNamespace("sandwich", quietly = TRUE)) {
        stop("`gamma = \"hac_qs\"` requires the `sandwich` package.",
             call. = FALSE)
    }
    if (is.null(bandwidth)) {
        bandwidth <- tryCatch(
            sandwich::bwAndrews(W, kernel = "Quadratic Spectral",
                                prewhite = 0L, approx = "AR(1)"),
            error = function(e) e
        )
        if (inherits(bandwidth, "error") || !is.numeric(bandwidth) ||
            length(bandwidth) != 1L || !is.finite(bandwidth) ||
            bandwidth <= 0) {
            return(list(gamma = NULL, bandwidth = NA_real_,
                        error = "automatic bandwidth estimation failed"))
        }
        bandwidth <- as.numeric(bandwidth)
    }
    Gamma <- tryCatch(
        Tn * sandwich::lrvar(
            W, type = "Andrews", kernel = "Quadratic Spectral",
            prewhite = FALSE, adjust = TRUE, bw = bandwidth
        ),
        error = function(e) e
    )
    if (inherits(Gamma, "error")) {
        return(list(gamma = NULL, bandwidth = bandwidth,
                    error = "long-run covariance estimation failed"))
    }
    list(gamma = Gamma, bandwidth = bandwidth, error = NULL)
}

.ts_cfa_gamma_hannan <- function(yc, lag, idx) {
    Tn <- nrow(yc)
    moment_pairs <- function(C) {
        C[idx[, 1L], idx[, 1L]] * C[idx[, 2L], idx[, 2L]] +
            C[idx[, 1L], idx[, 2L]] * C[idx[, 2L], idx[, 1L]]
    }
    Gamma <- moment_pairs(crossprod(yc) / Tn)
    if (lag > 0L) {
        for (h in seq_len(lag)) {
            Ch <- crossprod(yc[(h + 1L):Tn, , drop = FALSE],
                            yc[seq_len(Tn - h), , drop = FALSE]) / Tn
            Bh <- moment_pairs(Ch)
            Gamma <- Gamma + (1 - h / (lag + 1)) * (Bh + t(Bh))
        }
    }
    Gamma
}

.ts_cfa_check_gamma <- function(Gamma, p) {
    m <- p * (p + 1L) / 2L
    if (!is.matrix(Gamma) || !is.numeric(Gamma) ||
        any(dim(Gamma) != m)) {
        return(list(ok = FALSE, gamma = NULL,
                    note = "long-run covariance has the wrong dimensions"))
    }
    if (any(!is.finite(Gamma))) {
        return(list(ok = FALSE, gamma = NULL,
                    note = "long-run covariance contains non-finite values"))
    }
    scale <- max(1, max(abs(Gamma)))
    if (max(abs(Gamma - t(Gamma))) > 1e-8 * scale) {
        return(list(ok = FALSE, gamma = NULL,
                    note = "long-run covariance is materially asymmetric"))
    }
    Gamma <- (Gamma + t(Gamma)) / 2
    eig <- eigen(Gamma, symmetric = TRUE, only.values = TRUE)$values
    if (min(eig) < -1e-8 * max(1, max(abs(eig)))) {
        return(list(ok = FALSE, gamma = NULL,
                    note = "long-run covariance is materially indefinite"))
    }
    list(ok = TRUE, gamma = Gamma, note = "")
}

.ts_cfa_fit <- function(S, n, model, Gamma = NULL) {
    args <- list(
        model = model, sample.cov = S, sample.nobs = n,
        sample.cov.rescale = FALSE, estimator = "ML",
        likelihood = "normal", meanstructure = FALSE, std.lv = TRUE,
        information = "expected", se = "none", baseline = FALSE
    )
    if (is.null(Gamma)) {
        args$test <- "standard"
    } else {
        args$test <- c("satorra.bentler", "scaled.shifted")
        args$NACOV <- Gamma
    }
    tryCatch({
        fit <- do.call(lavaan::cfa, args)
        if (!identical(lavaan::lavNames(fit, "ov"), rownames(S))) {
            stop("lavaan indicator order differs from sample covariance order")
        }
        fit
    }, error = function(e) e)
}

.ts_cfa_number <- function(entry, key) {
    value <- entry[[key]]
    if (is.numeric(value) && length(value) == 1L && is.finite(value)) {
        as.numeric(value)
    } else {
        NA_real_
    }
}

.ts_cfa_row <- function(tests, n, p, df, gamma, bandwidth, lag, converged,
                         admissible, ugamma, corrected, cov_note) {
    standard <- tests[["standard"]]
    sb <- tests[["satorra.bentler"]]
    ss <- tests[["scaled.shifted"]]

    raw <- .ts_cfa_number(standard, "stat")
    raw_df <- .ts_cfa_number(standard, "df")
    if (!is.finite(raw_df)) raw_df <- df

    usable_fit <- converged && admissible
    if (!usable_fit) {
        raw <- NA_real_
        raw_df <- NA_real_
    }

    rank_ok <- FALSE
    weights_ok <- FALSE
    projected_note <- ""
    if (corrected) {
        if (!is.finite(df)) {
            projected_note <- "model df is unavailable"
        } else if (!is.matrix(ugamma)) {
            projected_note <- "projected long-run covariance is unavailable"
        } else if (any(dim(ugamma) != p * (p + 1L) / 2L)) {
            projected_note <- "projected long-run covariance has the wrong dimensions"
        } else {
            eig <- tryCatch(
                eigen(ugamma, symmetric = FALSE, only.values = TRUE)$values,
                error = function(e) NULL
            )
            if (is.null(eig)) {
                projected_note <- "projected long-run covariance could not be decomposed"
            } else {
                scale <- max(1, max(abs(eig)))
                rank <- sum(abs(eig) > 1e-8 * scale)
                rank_ok <- rank == df
                if (!rank_ok) {
                    projected_note <- sprintf(
                        "projected long-run covariance has rank %d but model df is %s",
                        rank, format(df)
                    )
                } else if (min(Re(eig)) < -1e-8 * scale) {
                    projected_note <- "projected long-run covariance is materially indefinite"
                } else if (max(abs(Im(eig))) > 1e-8 * scale) {
                    projected_note <- "projected long-run covariance has complex weights"
                } else {
                    weights_ok <- TRUE
                }
            }
        }
    }

    sb_ok <- FALSE
    ss_ok <- FALSE
    if (usable_fit && corrected && rank_ok && weights_ok) {
        sb_ok <- is.finite(.ts_cfa_number(sb, "stat")) &&
            is.finite(.ts_cfa_number(sb, "df")) &&
            is.finite(.ts_cfa_number(sb, "scaling.factor")) &&
            .ts_cfa_number(sb, "scaling.factor") > 0
        ss_ok <- is.finite(.ts_cfa_number(ss, "stat")) &&
            is.finite(.ts_cfa_number(ss, "df")) &&
            is.finite(.ts_cfa_number(ss, "scaling.factor")) &&
            .ts_cfa_number(ss, "scaling.factor") > 0 &&
            is.finite(.ts_cfa_number(ss, "shift.parameter"))
    }

    chisq_sb <- if (sb_ok) .ts_cfa_number(sb, "stat") else NA_real_
    df_sb <- if (sb_ok) .ts_cfa_number(sb, "df") else NA_real_
    chisq_ss <- if (ss_ok) .ts_cfa_number(ss, "stat") else NA_real_
    df_ss <- if (ss_ok) .ts_cfa_number(ss, "df") else NA_real_

    ok <- usable_fit && corrected && sb_ok && ss_ok
    status <- if (!converged) {
        "fit_error"
    } else if (!admissible) {
        "inadmissible"
    } else if (ok) {
        "ok"
    } else {
        "correction_unavailable"
    }
    note <- if (!converged) {
        "fit did not converge"
    } else if (!admissible) {
        "solution is inadmissible"
    } else if (!corrected) {
        if (is.null(cov_note) || !nzchar(cov_note)) {
            "correction unavailable"
        } else {
            cov_note
        }
    } else if (!rank_ok || !weights_ok) {
        projected_note
    } else if (!sb_ok) {
        "Satorra-Bentler correction unavailable"
    } else if (!ss_ok) {
        "scaled-shifted correction unavailable"
    } else {
        ""
    }

    data.frame(
        n = n, p = p, gamma = gamma, bandwidth = bandwidth, lag = lag,
        df = if (is.finite(raw_df)) raw_df else df,
        chisq = raw,
        pvalue = if (is.finite(raw) && is.finite(raw_df)) {
            stats::pchisq(raw, raw_df, lower.tail = FALSE)
        } else {
            NA_real_
        },
        chisq.sb = chisq_sb,
        pvalue.sb = if (is.finite(chisq_sb) && is.finite(df_sb)) {
            stats::pchisq(chisq_sb, df_sb, lower.tail = FALSE)
        } else {
            NA_real_
        },
        c.sb = if (sb_ok) .ts_cfa_number(sb, "scaling.factor") else NA_real_,
        trace.ugamma.sb = if (sb_ok) .ts_cfa_number(sb, "trace.UGamma") else NA_real_,
        chisq.ss = chisq_ss,
        pvalue.ss = if (is.finite(chisq_ss) && is.finite(df_ss)) {
            stats::pchisq(chisq_ss, df_ss, lower.tail = FALSE)
        } else {
            NA_real_
        },
        c.ss = if (ss_ok) .ts_cfa_number(ss, "scaling.factor") else NA_real_,
        shift.ss = if (ss_ok) .ts_cfa_number(ss, "shift.parameter") else NA_real_,
        trace.ugamma.ss = if (ss_ok) .ts_cfa_number(ss, "trace.UGamma") else NA_real_,
        trace.ugamma2.ss = if (ss_ok) .ts_cfa_number(ss, "trace.UGamma2") else NA_real_,
        converged = converged, admissible = admissible,
        status = status, note = note, stringsAsFactors = FALSE
    )
}

.ts_cfa_empty_row <- function(n, p, gamma, bandwidth, lag, status, note) {
    data.frame(
        n = n, p = p, gamma = gamma, bandwidth = bandwidth, lag = lag,
        df = NA_real_, chisq = NA_real_, pvalue = NA_real_,
        chisq.sb = NA_real_, pvalue.sb = NA_real_, c.sb = NA_real_,
        trace.ugamma.sb = NA_real_,
        chisq.ss = NA_real_, pvalue.ss = NA_real_, c.ss = NA_real_,
        shift.ss = NA_real_, trace.ugamma.ss = NA_real_,
        trace.ugamma2.ss = NA_real_,
        converged = FALSE, admissible = FALSE,
        status = status, note = note, stringsAsFactors = FALSE
    )
}
