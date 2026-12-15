#' Bartlett (1950) small-sample correction factor for chi-square statistics
#'
#' Computes the Bartlett correction factor used as the reference point for
#' Yuan's (2005) correction. For a covariance structure model with `k` latent
#' variables, `p` observed variables, and `n` effective observations, the factor
#' is `1 - (4k + 2p + 5) / (6n)`.
#'
#' Yuan (2005) replaced the coefficient `4k` by `2k` on the grounds that an
#' ordinary covariance structure model estimates fewer parameters than an
#' exploratory factor model with the same number of factors. The two factors
#' therefore coincide when `k = 1` and satisfy `b < y` when `k > 1`.
#'
#' @param df Numeric vector of degrees of freedom (recycled against `n`, `p`,
#'   and `k`).
#' @param n Numeric vector of sample sizes (recycled against `df`, `p`, and `k`).
#' @param p Numeric vector giving the number of observed variables (recycled
#'   against `df`, `n`, and `k`).
#' @param k Numeric vector giving the number of latent variables (recycled
#'   against `df`, `n`, and `p`).
#' @param n_minus Logical. If `TRUE`, the effective sample size is `n - 1`
#'   instead of `n` in the denominator. Use `TRUE` when the chi-square
#'   statistic is based on the Wishart likelihood (`likelihood = "wishart"`),
#'   whose chi-square multiplier is `n_j - 1`.
#'
#' @return Numeric vector of correction factors, with length equal to the
#'   longest of `df`, `n`, `p`, and `k`. Returns `NA` for nonfinite inputs,
#'   negative latent-variable counts, nonpositive effective sample sizes or
#'   factors, or df outside `(0, p * (p + 1) / 2]`.
#' @keywords internal
.bartlett_correction_factor <- function(df, n, p, k, n_minus = FALSE) {
    .yuan2005_family_correction(df, n, p, k, n_minus = n_minus,
                            coefficient = 4, constant = 5)
}

#' Yuan (2005) small-sample correction factor for chi-square statistics
#'
#' Computes the "ad hoc" Yuan 2005 correction factor for a covariance structure
#' model with `k` latent variables, `p` observed variables, and `n` effective
#' observations: `1 - (2k + 2p + 7) / (6n)`. The derivation is reported by
#' Herzog and Boomsma (2009, Equation 10) alongside Bartlett's and Swain's
#' corrections.
#'
#' For a model with one latent variable the Yuan 2005 factor equals the Bartlett
#' factor exactly. For `k > 1` it is less corrective than Bartlett. Its
#' ordering relative to Swain's factor depends on the model dimensions and
#' degrees of freedom; neither factor is uniformly more corrective.
#'
#' @inheritParams .bartlett_correction_factor
#'
#' @return Numeric vector of correction factors, with the same recycling and
#'   missing-value rules as [.bartlett_correction_factor()].
#' @keywords internal
.yuan2005_correction_factor <- function(df, n, p, k, n_minus = FALSE) {
    .yuan2005_family_correction(df, n, p, k, n_minus = n_minus,
                            coefficient = 2, constant = 7)
}

# Shared implementation for the Bartlett and Yuan 2005 correction factors. The only
# difference between the two families is the coefficient of k: Bartlett uses 4k,
# Yuan 2005 uses 2k. Validation, recycling, and NA rules are kept identical so the
# two factors can be compared on the same rows.
.yuan2005_family_correction <- function(df, n, p, k, n_minus = FALSE, coefficient,
                                   constant) {
    len <- max(length(df), length(n), length(p), length(k))
    df <- rep_len(df, len)
    n <- rep_len(n, len)
    p <- rep_len(p, len)
    k <- rep_len(k, len)

    factor <- rep(NA_real_, len)
    n_eff_full <- if (isTRUE(n_minus)) n - 1 else n
    valid <- is.finite(df) & df > 0 & is.finite(n_eff_full) & n_eff_full > 0 &
        is.finite(p) & p > 0 & is.finite(k) & k >= 0 &
        df <= p * (p + 1) / 2

    factor[valid] <- 1 -
        (coefficient * k[valid] + 2 * p[valid] + constant) / (6 * n_eff_full[valid])
    factor[!is.finite(factor) | factor <= 0] <- NA_real_

    factor
}

# Reject retired column names instead of letting data.frame's `$` partially
# match one of the two correction families.
.reject_unversioned_yuan_columns <- function(columns) {
    if (!is.character(columns)) return(invisible(NULL))
    retired <- unique(grep("\\.yuan(\\.adj)?$", columns, value = TRUE))
    if (!length(retired)) return(invisible(NULL))
    replacements <- sub("\\.yuan(?=\\.|$)", ".yuan2005", retired, perl = TRUE)
    stop("Retired Yuan column name(s): ", paste(retired, collapse = ", "),
         ". Use ", paste(replacements, collapse = ", "),
         " for the legacy Yuan 2005 correction, or the corresponding ",
         "`.yuan2015` columns where available for Yuan 2015.",
         call. = FALSE)
}

# Check saved objects before a consumer can silently fall back to raw statistics.
.reject_unversioned_yuan_result <- function(x) {
    columns <- c(names(x), attr(x, "chisq_col", exact = TRUE),
                 attr(x, "chisq_source", exact = TRUE))
    if (!is.null(attr(x, "yuan_correction", exact = TRUE)) ||
        any(grepl("\\.yuan(\\.adj)?$", columns))) {
        stop("Retired Yuan correction in a saved result. Refit with ",
             "`small_sample_correction = \"yuan2005\"` to reproduce the legacy ",
             "correction, or use `\"yuan2015\"` for Yuan 2015.",
             call. = FALSE)
    }
}

# Yuan, Tian & Yanagihara (2015), Table 3: T_e / T_Wishart. This arithmetic
# helper deliberately does not impose the paper's sample-size guidance.
# The study excluded inadmissible fits; applying the factor to them is an
# extrapolation not covered by the calibration evidence.
# Fractional df is accepted for the heuristic scaled extension.
.yuan2015_correction_factor <- function(df, n, p, k = 0, n_minus = TRUE) {
    len <- max(length(df), length(n), length(p))
    df <- rep_len(df, len)
    n <- rep_len(n, len)
    p <- rep_len(p, len)
    moments <- p * (p + 1) / 2
    q <- moments - df
    factor <- rep(NA_real_, len)
    valid <- is.finite(df) & df > 0 & is.finite(moments) &
        df <= moments & is.finite(p) & p > 0 & p == trunc(p) &
        is.finite(n) & n == trunc(n) & n > 1
    factor[valid] <- (n[valid] - (2.381 + 0.367 * p[valid] +
        0.003 * (q[valid] - 2 * p[valid]))) / (n[valid] - as.integer(n_minus))
    factor[!is.finite(factor) | factor <= 0] <- NA_real_
    factor
}

.yuan2015_fit_info <- function(fit, provenance, admissible, data = NULL,
                               sample.cov = NULL, input_n = NULL, sb_fiml = FALSE,
                               complete_data = NA) {
    unavailable <- function(reason) list(issue = paste("Yuan2015 unavailable:", reason))
    wishart <- identical(provenance$likelihood, "wishart")
    fiml <- identical(provenance$missing, "ml") && identical(provenance$likelihood, "normal")
    if (!isTRUE(provenance$estimator %in% c("ML", "MLR", "MLM", "MLMV", "MLMVS")) ||
        !identical(provenance$estimator.effective, "ML") ||
        !isTRUE(provenance$likelihood %in% c("wishart", "normal")) ||
        !(identical(provenance$missing, "listwise") || fiml) ||
        !identical(provenance$categorical, "FALSE")) {
        return(unavailable("requires continuous listwise ML-family or normal ML-family FIML fits"))
    }
    if (!identical(provenance$unbounded, "TRUE")) {
        return(unavailable("inequality constraints or parameter bounds"))
    }
    if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
        return(unavailable("requires a converged fit"))
    }
    opts <- lavaan::lavInspect(fit, "options")
    if (!identical(provenance$std.ov, "FALSE") ||
        (identical(fit@Data@data.type, "moment") && !identical(opts$sample.cov.rescale, FALSE))) {
        return(unavailable("requires unstandardized data or unrescaled sample covariances"))
    }
    vars <- lavaan::lavNames(fit, "ov")
    P <- length(vars)
    n <- lavaan::lavInspect(fit, "nobs")
    if (!identical(opts$ridge, FALSE)) {
        return(unavailable("requires an unmodified sample covariance (ridge is unsupported)"))
    }
    issue <- .ordinary_swain_issue(fit, verify_covariance_rank = TRUE)
    if (nzchar(issue)) return(unavailable(sub("^Swain unavailable: ", "", issue)))
    if (fiml) {
        if (!isTRUE(opts$h1) || !isTRUE(opts$meanstructure)) {
            return(unavailable("requires a saturated H1 and a mean structure"))
        }
        h1_issue <- tryCatch({
            .verify_fiml_h1(fit, opts)
            ""
        }, error = conditionMessage)
        if (nzchar(h1_issue)) return(unavailable(h1_issue))
        retained <- lavaan::lavInspect(fit, "data")
        input <- if (!is.null(data)) data[, vars, drop = FALSE]
        complete <- isTRUE(complete_data) && is.matrix(retained) && ncol(retained) == P &&
            isTRUE(nrow(retained) == n) && all(is.finite(retained)) &&
            !is.null(input) && nrow(input) == n && all(stats::complete.cases(input))
        mode <- if (sb_fiml) {
            "sb_fiml_sensitivity"
        } else if (complete) {
            "complete_fiml"
        } else if (identical(complete_data, FALSE) || anyNA(retained)) {
            "incomplete_fiml_sensitivity"
        } else {
            return(unavailable("original FIML completeness could not be verified"))
        }
        return(list(issue = "", mode = mode, admissible = isTRUE(admissible)))
    }
    # Inspecting sampstat alone cannot detect a covariance that lavaan or a
    # custom fitter changed before computing the standard test.
    S <- tryCatch({
        if (!is.null(data)) {
            z <- data[, vars, drop = FALSE]
            z <- z[stats::complete.cases(z), , drop = FALSE]
            input_n <- nrow(z)
            sample.cov <- stats::cov(z)
        }
        if (!isTRUE(input_n == n)) stop("Retained sample size does not match")
        S <- sample.cov[vars, vars, drop = FALSE]
        if (!wishart) S <- S * ((n - 1) / n)
        sd_outer <- tcrossprod(sqrt(diag(S)))
        fitted_S <- lavaan::lavInspect(fit, "sampstat")$cov
        if (!identical(dim(fitted_S), dim(S)) ||
            !isTRUE(all(abs((fitted_S - S) / sd_outer) <= 1e-10))) {
            stop("Covariance does not match")
        }
        S
    }, error = function(e) NULL)
    if (is.null(S)) {
        return(unavailable("could not verify the unmodified retained sample covariance"))
    }
    # Verify the ordinary component against its actual likelihood convention.
    test <- lavaan::lavInspect(fit, "test")$standard
    discrepancy <- tryCatch({
        # Use common standardized coordinates for both matrices to avoid
        # numerical dependence of the discrepancy check on observed units.
        sd_outer <- tcrossprod(sqrt(diag(S)))
        Sigma <- lavaan::lavInspect(fit, "cov.ov") / sd_outer
        S <- S / sd_outer
        R <- chol(Sigma)
        Fml <- sum(diag(chol2inv(R) %*% S)) - P +
            2 * (sum(log(diag(R))) - sum(log(diag(chol(S)))))
        (n - as.integer(wishart)) * Fml
    }, error = function(e) NA_real_)
    tol <- 100 * .Machine$double.eps * n * P + 1e-8 * abs(discrepancy)
    if (!isTRUE(is.finite(test$stat) && test$stat >= -tol && is.finite(discrepancy) &&
                abs(test$stat - discrepancy) <= tol)) {
        return(unavailable("standard chi-square could not be verified against the covariance discrepancy"))
    }
    list(issue = "", mode = "listwise_ml", chisq = test$stat, df = test$df,
         admissible = isTRUE(admissible))
}

.apply_yuan2015 <- function(results, info, family, P, n_minus, provenance) {
    issue <- vapply(info, function(row) row$issue %||%
        "Yuan2015 unavailable: no verified cluster fit", character(1))
    mode <- vapply(info, function(row) row$mode %||% "unavailable", character(1))
    if (all(c("chisq", "df") %in% names(results))) {
        mismatched <- vapply(seq_along(info), function(i) {
            row <- info[[i]]
            !is.null(row$chisq) &&
                !isTRUE(results$chisq[i] == row$chisq && results$df[i] == row$df)
        }, logical(1))
        issue[mismatched] <- "Yuan2015 unavailable: extracted statistic does not match the verified test"
    }
    if (!is.null(provenance)) {
        provenance <- Map(function(p, m) { p$correction_mode <- m; p }, provenance, mode)
    }
    sb_fiml <- identical(family$family, "fiml.sb")
    results <- .apply_correction_columns(
        results, family, P, k = 0, n_minus = n_minus, eligible = !nzchar(issue),
        configural_provenance = provenance, suffix = "yuan2015",
        factor_fun = .yuan2015_correction_factor, include_unscaled = !sb_fiml
    )
    if (is.null(results$c.yuan2015)) return(results)
    df <- results[[family$df]]
    unavailable <- which(!nzchar(issue) & !is.finite(results$c.yuan2015))
    issue[unavailable] <- ifelse(df[unavailable] %in% 0,
        "Yuan2015 unavailable: no local correction for df = 0",
        "Yuan2015 unavailable: invalid df or nonpositive correction factor")
    inadmissible <- vapply(info, function(row) identical(row$admissible, FALSE), logical(1))
    issue[inadmissible & !nzchar(issue)] <-
        "Yuan2015 computed for an inadmissible fit; correction is an extrapolation"
    sensitivity <- mode %in% c("incomplete_fiml_sensitivity", "sb_fiml_sensitivity")
    issue[sensitivity] <- .append_fit_note(issue[sensitivity], rep(
        "Yuan2015 retained-N sensitivity: nominal p-value and descriptive RMSEA", sum(sensitivity)))
    if (identical(family$family, "scaled")) {
        idx <- which(is.finite(results$c.yuan2015))
        issue[idx] <- .append_fit_note(issue[idx], rep(
            "Yuan2015 scaled statistic: heuristic extension; nominal p-value", length(idx)))
    }
    small_n <- which(is.finite(results$n_j) & results$n_j < max(50, 2 * P))
    small_p <- isTRUE(P < 6L)
    if (length(small_n)) issue[small_n] <- .append_fit_note(issue[small_n], rep(
        "Yuan2015 extrapolation: retained N is below max(50, 2p)", length(small_n)))
    if (small_p) issue <- .append_fit_note(issue, rep(
        "Yuan2015 extrapolation: calibration models had p >= 6", length(issue)))
    affected <- if (small_p) seq_len(nrow(results)) else small_n
    if (length(affected)) {
        ids <- .pool_cluster_ids(results)[affected]
        shown <- if (length(ids) > 10L) c(ids[1:10], sprintf("... (%d total)", length(ids))) else ids
        warning("Yuan2015 extrapolation for ", length(affected), " cluster(s) (IDs: ",
            paste(shown, collapse = ", "),
            "): guidance is retained N >= max(50, 2p) and p >= 6.",
            call. = FALSE)
    }
    results$note <- .append_fit_note(results$note, issue)
    stat <- intersect(c("chisq", "chisq.scaled", "chisq.sb.fiml"), names(results))
    stat <- stat[paste0(stat, ".yuan2015") %in% names(results)]
    records <- lapply(seq_len(nrow(results)), function(i) {
        values <- unlist(results[i, intersect(c("n_j", "df", "df.scaled", stat,
            paste0(stat, ".yuan2015"), "chisq.scaling.factor", "admissible"),
            names(results)), drop = FALSE], use.names = TRUE)
        list(values = values, mode = mode[i])
    })
    attr(results, "yuan2015_records") <- stats::setNames(records,
        .pool_cluster_ids(results))
    results
}

.verify_yuan2015_pool <- function(results, pool_col, df_col, scaling) {
    records <- attr(results, "yuan2015_records", exact = TRUE)
    if (!inherits(results, "cluster_fit") || !is.list(records)) {
        stop("Yuan2015 pooling requires verified cluster_fit results.",
             call. = FALSE)
    }
    ids <- .pool_cluster_ids(results)
    raw_col <- sub("\\.yuan2015$", "", pool_col)
    needed <- c(pool_col, df_col, "n_j", raw_col, "admissible",
                if (!is.null(scaling)) "chisq.scaling.factor")
    fields <- intersect(needed, names(results))
    same <- function(x, y) identical(as.double(x), as.double(y))
    if (!"n_j" %in% names(results) ||
        length(ids) != nrow(results) || anyNA(ids) || any(!nzchar(ids)) ||
        anyDuplicated(ids) || length(records) != length(ids) ||
        (length(ids) && (anyDuplicated(names(records)) || !setequal(names(records), ids))) ||
        !all(vapply(seq_along(ids), function(i) {
            row <- .yuan2015_record(records[[ids[i]]])
            is.list(row) && is.numeric(row$values) &&
                all(needed %in% names(row$values)) &&
                all(vapply(fields, function(field) {
                    value <- results[[field]]
                    numeric_field <- field != "admissible"
                    (if (numeric_field) is.numeric(value) else is.logical(value)) &&
                        !is.complex(value) &&
                        is.null(dim(value)) && same(value[i], row$values[[field]])
                }, logical(1))) &&
                (identical(row$values[[pool_col]], NA_real_) ||
                    isTRUE(row$values[["admissible"]] %in% c(0, 1) && row$values[[df_col]] > 0 &&
                        row$values[["n_j"]] > 0))
        }, logical(1)))) {
        stop("Yuan2015 contributors must have unique IDs and match their verified statistics, df, and sample sizes.",
             call. = FALSE)
    }
    raw <- vapply(records[ids], function(row) .yuan2015_record(row)$values[[raw_col]], numeric(1))
    .pool_chisq_cohort(raw, results[[df_col]], scaling)$valid
}

.yuan2015_record <- function(row) {
    # The original Wishart-only results may be stored in an RDS. Their keyed
    # numeric records verify the same fields, with different element names.
    if (is.numeric(row) &&
        identical(names(row), c("chisq", "df", "n", "raw", "admissible"))) {
        names(row) <- c("chisq.yuan2015", "df", "n_j", "chisq", "admissible")
        return(list(values = row, mode = "listwise_ml"))
    }
    if (is.list(row)) row
}

.yuan2015_modes <- function(results) {
    records <- attr(results, "yuan2015_records", exact = TRUE)
    vapply(.pool_cluster_ids(results), function(id) {
        .yuan2015_record(records[[id]])$mode %||% "unknown"
    }, character(1))
}

# Adapt the Swain factor to the shared correction interface. Swain does not
# use the number of latent variables, so `k` is accepted and ignored.
.swain_factor_k <- function(df, n, p, k, n_minus = FALSE) {
    .swain_correction_factor(df, n, p, n_minus = n_minus)
}

#' Apply a multiplicative small-sample correction to fit measures
#'
#' Vectorized post-loop step that adds corrected versions of the chi-square,
#' p-value, and RMSEA columns as new columns with a `<suffix>` (e.g. `chisq`
#' gains a `chisq.yuan2005` counterpart). The base columns are never overwritten
#' or renamed, so uncorrected statistics remain available alongside their
#' corrected values.
#'
#' @param results Data frame with one row per cluster, containing the base
#'   lavaan fit-measure columns.
#' @param chisq_family List as returned by `.detect_chisq_family()`, indicating
#'   which chi-square family is active and the raw names.
#' @param P Number of observed variables.
#' @param k Number of latent variables in the model.
#' @param n_minus Logical. If `TRUE`, the correction and the corrected
#'   RMSEA use `n_j - 1` as the effective sample size instead of `n_j`.
#' @param eligible Logical vector indicating verified covariance-only rows.
#' @param configural_provenance Optional per-row fit provenance for verifying
#'   saturated zero contributions in configural fits.
#' @param suffix Column suffix for the correction family (`"swain"` or
#'   `"yuan2005"` or `"yuan2015"`).
#' @param factor_fun Function computing the correction factor with signature
#'   `(df, n, p, k, n_minus)`.
#' @param include_unscaled Whether a nonstandard family should also correct
#'   the ordinary statistic, if present.
#'
#' @return Data frame with the base columns unchanged and new columns added:
#'   * `<chisq>.<suffix>`: corrected chi-square
#'   * `<pvalue>.<suffix>`: p-value recomputed from the corrected chi-square
#'   * `<rmsea>.<suffix>`: corrected RMSEA (`c_hat = 1`)
#'   * `<rmsea.robust>.<suffix>`: corrected robust RMSEA (using the scaling
#'     factor as `c_hat`), only when the base robust RMSEA is finite and the
#'     scaled statistic is verified to use pure scaling
#'   * `c.<suffix>`: the correction factor
#'   * When the family is `"scaled"` and the unscaled `"chisq"` and `"df"`
#'     columns are also present, the unscaled statistics are corrected
#'     separately using the unscaled degrees of freedom. `c.<suffix>` continues
#'     to record the active family's factor.
#' @keywords internal
#' @importFrom stats pchisq
.apply_correction_columns <- function(results, chisq_family, P, k, n_minus = FALSE,
                                     eligible = rep(TRUE, nrow(results)),
                                     configural_provenance = NULL, suffix,
                                     factor_fun, include_unscaled = TRUE) {
    chisq_raw <- chisq_family$chisq
    df_raw <- chisq_family$df

    if (is.null(chisq_raw) || is.null(df_raw)) {
        return(results)
    }
    if (!(chisq_raw %in% names(results)) || !(df_raw %in% names(results))) {
        return(results)
    }

    chisq_vec <- results[[chisq_raw]]
    df_vec <- results[[df_raw]]
    n_vec <- results[["n_j"]]

    eligible_df <- replace(df_vec, !eligible, NA_real_)
    factor_vec <- factor_fun(eligible_df, n_vec, P, k, n_minus = n_minus)
    chisq_corrected_vec <- chisq_vec * factor_vec

    results[[paste0(chisq_raw, ".", suffix)]] <- chisq_corrected_vec
    results[[paste0("c.", suffix)]] <- factor_vec

    if (!is.null(chisq_family$pvalue) && chisq_family$pvalue %in% names(results)) {
        results[[paste0(chisq_family$pvalue, ".", suffix)]] <- pchisq(
            chisq_corrected_vec,
            df = df_vec,
            lower.tail = FALSE
        )
    }

    if (!is.null(chisq_family$rmsea) && chisq_family$rmsea %in% names(results)) {
        results[[paste0(chisq_family$rmsea, ".", suffix)]] <- .swain_rmsea(
            chisq_corrected_vec,
            df_vec,
            n_vec,
            c_hat = 1,
            n_minus = n_minus
        )
    }

    if (
        !is.null(chisq_family$rmsea.robust) &&
            chisq_family$rmsea.robust %in% names(results) &&
            !is.null(chisq_family$scaling.factor) &&
            chisq_family$scaling.factor %in% names(results)
    ) {
        c_hat_vec <- results[[chisq_family$scaling.factor]]
        # The formula below is only valid if the scaled test preserves df
        # and multiplying by its scaling factor recovers ordinary chi-square.
        recovered <- chisq_vec * c_hat_vec
        unscaled <- results[["chisq"]] %||% rep(NA_real_, nrow(results))
        df_unscaled <- results[["df"]] %||% rep(NA_real_, nrow(results))
        verified <- which(is.finite(results[[chisq_family$rmsea.robust]]) &
            is.finite(recovered) & is.finite(unscaled) & df_vec == df_unscaled &
            abs(recovered - unscaled) <= sqrt(.Machine$double.eps) *
                pmax(1, abs(unscaled)))
        corrected <- .swain_rmsea(
            chisq_corrected_vec * c_hat_vec,
            df_vec,
            n_vec,
            c_hat = c_hat_vec,
            n_minus = n_minus
        )
        unavailable <- setdiff(seq_len(nrow(results)), verified)
        corrected[unavailable] <- NA_real_
        name <- paste0(chisq_family$rmsea.robust, ".", suffix)
        results[[name]] <- corrected
        if ("note" %in% names(results)) {
            idx <- unavailable[is.finite(chisq_corrected_vec[unavailable])]
            results$note[idx] <- .append_fit_note(results$note[idx], rep(
                paste0(name, " unavailable: requires finite base robust RMSEA and a pure scaling test"),
                length(idx)))
        }
    }

    # Keep corrected unscaled statistics available when both families are requested.
    corrected_unscaled <- paste0("chisq.", suffix)
    if (
        include_unscaled &&
        "chisq" %in% names(results) &&
        "df" %in% names(results) &&
        chisq_raw != "chisq" &&
        !corrected_unscaled %in% names(results)
    ) {
        chisq_unscaled_vec <- results[["chisq"]]
        df_unscaled_vec <- results[["df"]]
        eligible_df <- replace(df_unscaled_vec, !eligible, NA_real_)
        factor_unscaled <- factor_fun(eligible_df, n_vec, P, k, n_minus = n_minus)
        chisq_unscaled_corrected <- chisq_unscaled_vec * factor_unscaled
        results[[corrected_unscaled]] <- chisq_unscaled_corrected

        if ("pvalue" %in% names(results)) {
            results[[paste0("pvalue.", suffix)]] <- pchisq(
                chisq_unscaled_corrected,
                df = df_unscaled_vec,
                lower.tail = FALSE
            )
        }

        if ("rmsea" %in% names(results)) {
            results[[paste0("rmsea.", suffix)]] <- .swain_rmsea(
                chisq_unscaled_corrected,
                df_unscaled_vec,
                n_vec,
                c_hat = 1,
                n_minus = n_minus
            )
        }
    }

    # A saturated block has no factor or local test. Carry its zero
    # discrepancy into absolute-fit pooling without changing local indices.
    if (chisq_raw == "chisq" && df_raw == "df" && !is.null(configural_provenance)) {
        n_eff <- if (n_minus) n_vec - 1 else n_vec
        roundoff <- 100 * .Machine$double.eps * pmax(1, P) * n_eff
        # Optional fit-measure diagnostics do not invalidate the standard test.
        candidates <- which(eligible & results$admissible &
            df_vec == 0 & is.finite(chisq_vec) & is.finite(n_eff) & n_eff > 0 &
            abs(chisq_vec) <= roundoff)
        verified <- vapply(configural_provenance[candidates], function(p) {
            tests <- .provenance_test_parts(p)
            identical(p$estimator, "ML") && identical(p$estimator.effective, "ML") &&
                identical(tests, "standard") &&
                isTRUE(p$likelihood %in% c("normal", "wishart")) &&
                (identical(p$missing, "listwise") ||
                    (suffix %in% c("yuan2005", "yuan2015") &&
                        identical(p$correction_mode, "complete_fiml"))) &&
                identical(p$unbounded, "TRUE")
        }, logical(1))
        saturated <- candidates[verified]
        if (length(saturated)) {
            if (suffix != "yuan2015") results[[paste0("chisq.", suffix)]][saturated] <- 0
            attr(results, paste0(suffix, "_saturated")) <- stats::setNames(
                rep(list(TRUE), length(saturated)), .pool_cluster_ids(results)[saturated]
            )
        }
    }

    results
}

#' Apply Yuan 2005 correction to fit measures for all clusters
#'
#' Vectorized post-loop step that adds Yuan 2005-corrected versions of the
#' chi-square, p-value, and RMSEA columns as new columns with a `.yuan2005`
#' suffix. The base columns are never overwritten or renamed, so uncorrected
#' statistics remain available alongside their corrected values.
#'
#' The correction factor is applied to each cluster's statistic using the same
#' degrees of freedom, sample size, and observed-variable count as the Swain
#' correction. The number of latent variables is supplied by the caller because
#' it is a property of the fitted model rather than of the cluster row.
#'
#' @inheritParams .apply_correction_columns
#' @param k Number of latent variables in the fitted model.
#'
#' @return Data frame with the base columns unchanged and the Yuan 2005 columns
#'   added, following the same contract as [.apply_swain_correction()].
#' @keywords internal
.apply_yuan2005_correction <- function(results, chisq_family, P, k, n_minus = FALSE,
                                   eligible = rep(TRUE, nrow(results)),
                                   configural_provenance = NULL) {
    .apply_correction_columns(
        results, chisq_family, P, k, n_minus = n_minus, eligible = eligible,
        configural_provenance = configural_provenance, suffix = "yuan2005",
        factor_fun = .yuan2005_correction_factor
    )
}

.collect_yuan2005_info <- function(rows, constraint) {
    if (constraint == "none") return(lapply(rows, `[[`, "yuan2005_info"))
    rep(list(list(issue = 'Yuan 2005 unavailable: requires independent configural fits (`constraint = "none"`)')),
        length(rows))
}

# Classify the effective local fit, not its requested estimator/missing mode.
.yuan2005_fit_info <- function(fit, provenance, is_wishart, verify_zero_df,
                           complete_data = NA, input_n = NA_integer_,
                           fm = NULL, sb_fiml = FALSE) {
    likelihood <- if (is_wishart) "wishart" else "normal"
    fiml <- identical(provenance$missing, "ml") && likelihood == "normal"
    if (!identical(provenance$estimator, "ML") ||
        !identical(provenance$estimator.effective, "ML") ||
        !identical(.provenance_test_parts(if (sb_fiml) {
            .fit_provenance(fit, NULL, is_wishart)
        } else provenance), "standard") ||
        !identical(provenance$likelihood, likelihood) ||
        !(identical(provenance$missing, "listwise") || fiml) ||
        !identical(provenance$categorical, "FALSE")) {
        return(list(issue = paste("Yuan 2005 unavailable: requires ordinary continuous",
                                  "listwise ML or normal ML FIML (standard test)")))
    }
    pt <- lavaan::partable(fit)
    free <- pt$free > 0L
    # Inequalities and bounds can put the optimum on a boundary, where the
    # ordinary chi-square reference need not hold.
    if (any(pt$op %in% c("<", ">")) || any(is.finite(pt$lower[free])) ||
        any(is.finite(pt$upper[free]))) {
        return(list(issue = "Yuan 2005 unavailable: inequality constraints or parameter bounds"))
    }
    issue <- .ordinary_swain_issue(fit, verify_zero_df = verify_zero_df)
    if (nzchar(issue)) return(list(issue = sub("^Swain", "Yuan 2005", issue)))
    P <- length(lavaan::lavNames(fit, "ov"))
    mode <- "listwise_ml"
    if (fiml) {
        opts <- lavaan::lavInspect(fit, "options")
        if (!isTRUE(opts$h1) || !isTRUE(opts$meanstructure) || isTRUE(opts$std.ov)) {
            return(list(issue = paste("Yuan 2005 unavailable: requires a saturated H1,",
                                      "a mean structure, and unstandardized FIML data")))
        }
        retained <- lavaan::lavInspect(fit, "data")
        complete <- isTRUE(complete_data) && is.matrix(retained) &&
            isTRUE(nrow(retained) == input_n) &&
            isTRUE(lavaan::lavInspect(fit, "nobs") == input_n) && ncol(retained) == P &&
            all(is.finite(retained))
        if (sb_fiml) {
            mode <- "sb_fiml_sensitivity"
        } else if (complete) {
            mode <- "complete_fiml"
        } else if (identical(complete_data, FALSE) || anyNA(retained)) {
            h1_issue <- tryCatch({
                .verify_fiml_h1(fit, opts)
                ""
            }, error = conditionMessage)
            if (nzchar(h1_issue)) return(list(issue = paste("Yuan 2005 unavailable:", h1_issue)))
            mode <- "incomplete_fiml_sensitivity"
        } else {
            return(list(issue = "Yuan 2005 unavailable: original FIML completeness could not be verified"))
        }
    }
    baseline <- if (mode %in% .yuan2005_incremental_modes) .yuan2005_baseline(fit, fm, P)
    list(issue = "", P = P, k = length(lavaan::lavNames(fit, "lv")),
         mode = mode, baseline = baseline)
}

.yuan2005_incremental_modes <- c("listwise_ml", "complete_fiml")
.yuan2005_index_method <- "Experimental target-only Yuan 2005; uncorrected ordinary ML independence baseline"

# Verify that the extracted baseline is the local fit's own ordinary
# independence test. A matching pair of column names alone is not provenance.
.yuan2005_baseline <- function(fit, fm, P) {
    if (!all(c("baseline.chisq", "baseline.df") %in% names(fm))) return(NULL)
    base <- fit@baseline$test$standard
    pt <- fit@baseline$partable
    observed <- lavaan::lavNames(fit, "ov")
    variance <- pt$op %in% "~~"
    if (!isTRUE(lavaan::lavInspect(fit, "options")$baseline) ||
        !isTRUE(base$df == choose(P, 2L)) ||
        !identical(base$test, "standard") ||
        !setequal(pt$lhs[variance], observed) ||
        any(pt$lhs[variance] != pt$rhs[variance]) ||
        !isTRUE(base$stat == unname(fm["baseline.chisq"])) ||
        !isTRUE(base$df == unname(fm["baseline.df"])) ||
        !is.finite(base$stat) || base$stat < 0 || base$df <= 0) {
        return(NULL)
    }
    c(chisq = base$stat, df = base$df)
}

.apply_public_yuan2005 <- function(results, info, n_minus, configural_provenance,
                               sb_fiml = FALSE, requested_indices = character()) {
    issue <- vapply(info, function(row) {
        row$issue %||% "Yuan 2005 unavailable: no verified cluster fit"
    }, character(1))
    P <- vapply(info, function(row) row$P %||% NA_integer_, integer(1))
    k <- vapply(info, function(row) row$k %||% NA_integer_, integer(1))
    mode <- vapply(info, function(row) row$mode %||% "unavailable", character(1))
    suffix <- if (sb_fiml) ".sb.fiml" else ""
    family <- list(chisq = paste0("chisq", suffix), df = "df",
                   pvalue = paste0("pvalue", suffix), rmsea = paste0("rmsea", suffix))
    base <- results[[family$chisq]]
    eligible <- !nzchar(issue) & is.finite(base) & base >= 0 &
        is.finite(results$df) & results$df > 0
    # For a verified df-zero model, the saturation check below accepts tiny
    # negative roundoff as well as tiny positive roundoff.
    eligible <- ifelse(results$df %in% 0, !nzchar(issue) & mode %in% .yuan2005_incremental_modes,
                       eligible)
    if (!is.null(configural_provenance)) {
        configural_provenance <- Map(function(p, m) {
            p$correction_mode <- m
            p
        }, configural_provenance, mode)
    }
    results <- .apply_correction_columns(
        results, family, P, k, n_minus, eligible, configural_provenance,
        suffix = "yuan2005", factor_fun = .yuan2005_correction_factor, include_unscaled = !sb_fiml
    )
    corrected <- results[[paste0(family$chisq, ".yuan2005")]]
    unavailable <- !is.finite(corrected)
    issue[unavailable & !nzchar(issue)] <-
        "Yuan 2005 unavailable: no valid statistic or correction factor"
    issue[!unavailable & mode %in% c("incomplete_fiml_sensitivity", "sb_fiml_sensitivity")] <-
        paste0("Empirical Yuan 2005 sensitivity on ", if (sb_fiml) "custom SB-FIML" else "incomplete FIML",
               " using retained N; nominal p-value and descriptive RMSEA")
    results$note <- .append_fit_note(results$note, issue)
    if (length(requested_indices)) {
        index_values <- lapply(seq_along(info), function(i) {
            base <- info[[i]]$baseline
            if (is.null(base) || unavailable[i]) {
                return(list(cfi = NA_real_, tli = NA_real_))
            }
            if (results$df[i] == 0) return(list(cfi = 1, tli = NA_real_))
            .pooled_cfi_tli(corrected[i], results$df[i], base[["chisq"]], base[["df"]])
        })
        for (idx in requested_indices) {
            results[[idx]] <- vapply(index_values, `[[`, numeric(1), sub("\\.yuan2005$", "", idx))
        }
        missing_baseline <- !unavailable & vapply(info, function(row) is.null(row$baseline), logical(1))
        results$note[missing_baseline] <- .append_fit_note(results$note[missing_baseline],
            "Yuan 2005 CFI/TLI unavailable: requires a verified matching ordinary independence baseline for complete/listwise ML")
    }
    for (i in which(!unavailable)) {
        info[[i]]$target <- c(chisq = corrected[i], df = results$df[i])
    }
    attr(results, "yuan2005_info") <- stats::setNames(info, .pool_cluster_ids(results))
    results
}

# A record lookup for the current row order, including projected/subset fits.
.yuan2005_records <- function(results) {
    records <- attr(results, "yuan2005_info", exact = TRUE)
    ids <- .pool_cluster_ids(results)
    if (length(ids) != nrow(results)) return(vector("list", nrow(results)))
    lapply(ids, function(id) if (!is.na(id)) records[[id]])
}

.report_pooled_yuan2005 <- function(pooled, contributors, sb_fiml) {
    ids <- .pool_cluster_ids(contributors)
    mode <- vapply(.yuan2005_records(contributors),
                   function(row) row$mode %||% "unknown", character(1))
    if (sb_fiml) mode[] <- "sb_fiml_sensitivity"
    if (any(mode != "unknown")) {
        attr(pooled, "yuan2005_contributor_modes") <- if (is.null(ids)) mode else stats::setNames(mode, ids)
    }
    sensitivity <- mode %in% c("incomplete_fiml_sensitivity", "sb_fiml_sensitivity")
    if (any(sensitivity)) {
        family <- if (sb_fiml) "custom SB-FIML" else "includes incomplete FIML"
        attr(pooled, "yuan2005_sensitivity_clusters") <- ids[sensitivity]
        attr(pooled, "p_value_note") <- paste0("nominal p-value, empirical Yuan 2005 sensitivity (",
            family, "; retained N), not a calibrated joint test")
        attr(pooled, "rmsea_note") <- paste0("Descriptive RMSEA from empirical Yuan 2005 sensitivity (",
            family, "; retained N).")
    }
    pooled
}

.pool_yuan2005_indices <- function(results, omnibus, target_col, use_swain, n_constrained) {
    unavailable <- function(reason) list(reason = paste("Pooled Yuan 2005 CFI/TLI unavailable:", reason))
    if (use_swain || !target_col %in% c("chisq", "chisq.yuan2005")) {
        return(unavailable('select ordinary uncorrected or Yuan 2005 chi-square with `use_swain = FALSE`.'))
    }
    if (!identical(attr(results, "constraint"), "none")) {
        return(unavailable("requires independent configural fits."))
    }
    required <- c("chisq.yuan2005", "df", "baseline.chisq", "baseline.df")
    if (!all(required %in% names(results))) {
        return(unavailable(paste0("retain the corrected target and ordinary independence baseline; ",
            'request `cfi.yuan2005` in `cluster_fit()` with `small_sample_correction = "yuan2005"`.')))
    }
    ids <- .pool_cluster_ids(results)[omnibus]
    if (length(ids) != sum(omnibus) || anyNA(ids) || anyDuplicated(ids) ||
        any(!nzchar(trimws(ids)))) {
        return(unavailable("requires unique known IDs for the contributing clusters."))
    }
    cohort <- results[omnibus, , drop = FALSE]
    info <- .yuan2005_records(cohort)
    mode <- vapply(info, function(row) row$mode %||% "unknown", character(1))
    if (!all(mode %in% .yuan2005_incremental_modes)) {
        return(unavailable("requires verified complete/listwise ordinary ML for every omnibus contributor."))
    }
    supported <- vapply(seq_along(info), function(i) {
        base <- info[[i]]$baseline
        isTRUE(base[["chisq"]] == cohort$baseline.chisq[i]) &&
            isTRUE(base[["df"]] == cohort$baseline.df[i])
    }, logical(1))
    target_matches <- vapply(seq_along(info), function(i) {
        target <- info[[i]]$target
        isTRUE(target[["chisq"]] == cohort$chisq.yuan2005[i]) &&
            isTRUE(target[["df"]] == cohort$df[i])
    }, logical(1))
    target_ok <- target_matches & is.finite(cohort$chisq.yuan2005) & cohort$chisq.yuan2005 >= 0 &
        is.finite(cohort$df) & (cohort$df > 0 |
            .retained_correction_saturated(cohort, "chisq.yuan2005"))
    if (!all(supported & target_ok)) {
        return(unavailable(paste0("every contributing cluster needs a valid corrected target ",
            "and its verified ordinary independence baseline (missing or incompatible for ",
            paste(ids[!(supported & target_ok)], collapse = ", "), ").")))
    }
    target_df <- sum(cohort$df) - n_constrained
    if (target_df <= 0) return(unavailable("requires positive pooled target degrees of freedom."))
    list(values = .pooled_cfi_tli(
        sum(cohort$chisq.yuan2005), target_df,
        sum(cohort$baseline.chisq), sum(cohort$baseline.df)
    ))
}

# A verified saturation record is keyed by cluster ID and survives column
# projection. Consumers check the current statistic and df separately.
.verified_correction_saturation <- function(results, suffix) {
    records <- attr(results, paste0(suffix, "_saturated"), exact = TRUE)
    ids <- .pool_cluster_ids(results)
    if (!nzchar(suffix) || length(ids) != nrow(results) ||
        !is.list(records) || is.null(names(records))) {
        return(rep(FALSE, nrow(results)))
    }
    verified <- names(records)[vapply(records, isTRUE, logical(1))]
    !is.na(ids) & ids %in% verified
}

#' Add a Yuan 2005 correction to a cluster_fit object
#'
#' Convenience wrapper around [.apply_yuan2005_correction()] for adding `.yuan2005`
#' columns to an existing `cluster_fit` object without refitting. The number
#' of observed variables, the active chi-square family, and the likelihood are
#' read from the object's attributes; `k` is supplied by the caller.
#'
#' @param results A `cluster_fit` object.
#' @param k Number of latent variables in the fitted model.
#' @param eligible Optional logical vector of rows eligible for the correction.
#'   Defaults to the verified covariance-only verdict recorded when ordinary
#'   Swain was enabled; retained lavaan fits are used when the verdict is
#'   absent. A saturated zero contribution requires a keyed, verified Swain
#'   saturation record or a new verification using a retained fit. A record
#'   can be reused after dropping the Swain columns if the base chi-square and
#'   df are retained. An explicit mask alone does not verify saturation.
#'   Rows that fail verification are left uncorrected. Admissibility remains
#'   visible in the base columns and does not by itself remove a correction.
#'
#' @return A `cluster_fit` object with the Yuan 2005 columns added and a
#'   `yuan2005_correction` attribute set to `TRUE`.
#' @keywords internal
.with_yuan2005_correction <- function(results, k, eligible = NULL) {
    .with_correction(results, k, eligible = eligible, suffix = "yuan2005",
                    factor_fun = .yuan2005_correction_factor)
}

#' Apply Bartlett correction to fit measures for all clusters
#'
#' Vectorized post-loop step that adds Bartlett-corrected versions of the
#' chi-square, p-value, and RMSEA columns as new columns with a `.bartlett`
#' suffix. The base columns are never overwritten or renamed.
#'
#' @inheritParams .apply_correction_columns
#' @param k Number of latent variables in the fitted model.
#'
#' @return Data frame with the base columns unchanged and the Bartlett columns
#'   added, following the same contract as [.apply_swain_correction()].
#' @keywords internal
.apply_bartlett_correction <- function(results, chisq_family, P, k, n_minus = FALSE,
                                      eligible = rep(TRUE, nrow(results)),
                                      configural_provenance = NULL) {
    .apply_correction_columns(
        results, chisq_family, P, k, n_minus = n_minus, eligible = eligible,
        configural_provenance = configural_provenance, suffix = "bartlett",
        factor_fun = .bartlett_correction_factor
    )
}

#' Add a Bartlett correction to a cluster_fit object
#'
#' Convenience wrapper around [.apply_correction_columns()] for adding
#' `.bartlett` columns to an existing `cluster_fit` object without refitting.
#' Bartlett's correction is the reference point for the Yuan (2005) correction and is
#' included for comparison; it is not a recommended applied correction.
#'
#' @inheritParams .with_yuan2005_correction
#'
#' @return A `cluster_fit` object with the Bartlett columns added and a
#'   `bartlett_correction` attribute set to `TRUE`.
#' @keywords internal
.with_bartlett_correction <- function(results, k, eligible = NULL) {
    .with_correction(results, k, eligible = eligible, suffix = "bartlett",
                    factor_fun = .bartlett_correction_factor)
}

# Shared implementation for the post-hoc correction wrappers. The correction
# family is encoded by `suffix`, and `factor_fun` supplies its factor.
.with_correction <- function(results, k, eligible, suffix, factor_fun) {
    if (!inherits(results, "cluster_fit")) {
        stop("`results` must be a cluster_fit object.", call. = FALSE)
    }
    P <- attr(results, "P")
    chisq_family <- attr(results, "chisq_family")
    if (is.null(P) || is.null(chisq_family)) {
        stop("`results` lacks the P or chisq_family metadata needed for the correction.",
             call. = FALSE)
    }
    configural <- identical(attr(results, "constraint"), "none")
    verify_zero_df <- configural && identical(chisq_family$chisq, "chisq")
    issue <- if (isTRUE(attr(results, "swain_correction", exact = TRUE)) &&
                 !identical(chisq_family$family, "fiml.sb")) {
        attr(results, "swain_issue", exact = TRUE)
    }
    if (length(issue) != nrow(results)) issue <- NULL
    checked_retained_fits <- FALSE
    if (is.null(issue) && (is.null(eligible) || verify_zero_df)) {
        fits <- attr(results, "lavaan_fits", exact = TRUE)
        if (is.list(fits)) {
            fits <- .correction_row_records(results, fits)
            checked_retained_fits <- TRUE
            issue <- vapply(fits, function(fit) {
                if (inherits(fit, "lavaan")) {
                    .ordinary_swain_issue(fit, verify_zero_df = verify_zero_df)
                } else NA_character_
            }, character(1))
        }
    }
    verified <- if (is.null(issue)) rep(FALSE, nrow(results)) else
        !is.na(issue) & !nzchar(issue)
    if (is.null(eligible)) {
        if (is.null(issue)) {
            stop("Cannot verify covariance-only eligibility for this correction. ",
                 "Use `cluster_fit(..., swain_correction = TRUE)` to record it, ",
                 "retain lavaan fits, or pass `eligible` explicitly.", call. = FALSE)
        }
        eligible <- verified
    }
    if (length(eligible) != nrow(results)) {
        stop("`eligible` must have one element per cluster row.", call. = FALSE)
    }
    n_minus <- identical(attr(results, "likelihood"), "wishart")
    configural_provenance <- if (verify_zero_df) {
        # A stored covariance-only verdict is not itself evidence of a
        # full-rank saturated fit. Reuse recorded saturation, or the fresh
        # full-rank check on retained fits.
        saturated <- if (checked_retained_fits) verified else
            verified & .verified_correction_saturation(results, "swain")
        records <- .correction_row_records(results, attr(results, "provenance"))
        records[!saturated] <- list(NULL)
        records
    }
    out <- .apply_correction_columns(
        results, chisq_family, P, k, n_minus = n_minus,
        eligible = eligible, configural_provenance = configural_provenance,
        suffix = suffix, factor_fun = factor_fun
    )
    attr(out, paste0(suffix, "_correction")) <- TRUE
    out
}

.correction_row_records <- function(results, records) {
    if (!is.list(records)) return(rep(list(NULL), nrow(results)))
    keys <- names(records)
    if (is.null(keys) && length(records) == nrow(results)) return(records)
    ids <- .cluster_row_ids(results)
    if (is.null(keys) || is.null(ids)) return(rep(list(NULL), nrow(results)))
    records[match(ids, keys)]
}
