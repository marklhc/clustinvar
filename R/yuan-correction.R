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
    .yuan_family_correction(df, n, p, k, n_minus = n_minus,
                            coefficient = 4, constant = 5)
}

#' Yuan (2005) small-sample correction factor for chi-square statistics
#'
#' Computes the "ad hoc" Yuan correction factor for a covariance structure
#' model with `k` latent variables, `p` observed variables, and `n` effective
#' observations: `1 - (2k + 2p + 7) / (6n)`. The derivation is reported by
#' Herzog and Boomsma (2009, Equation 10) alongside Bartlett's and Swain's
#' corrections.
#'
#' For a model with one latent variable the Yuan factor equals the Bartlett
#' factor exactly. For `k > 1` it is less corrective than Bartlett and more
#' corrective than Swain's factor for covariance structure models.
#'
#' @inheritParams .bartlett_correction_factor
#'
#' @return Numeric vector of correction factors, with the same recycling and
#'   missing-value rules as [.bartlett_correction_factor()].
#' @keywords internal
.yuan_correction_factor <- function(df, n, p, k, n_minus = FALSE) {
    .yuan_family_correction(df, n, p, k, n_minus = n_minus,
                            coefficient = 2, constant = 7)
}

# Shared implementation for the Bartlett and Yuan correction factors. The only
# difference between the two families is the coefficient of k: Bartlett uses 4k,
# Yuan uses 2k. Validation, recycling, and NA rules are kept identical so the
# two factors can be compared on the same rows.
.yuan_family_correction <- function(df, n, p, k, n_minus = FALSE, coefficient,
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

# Adapt the Swain factor to the shared correction interface. Swain does not
# use the number of latent variables, so `k` is accepted and ignored.
.swain_factor_k <- function(df, n, p, k, n_minus = FALSE) {
    .swain_correction_factor(df, n, p, n_minus = n_minus)
}

#' Apply a multiplicative small-sample correction to fit measures
#'
#' Vectorized post-loop step that adds corrected versions of the chi-square,
#' p-value, and RMSEA columns as new columns with a `<suffix>` (e.g. `chisq`
#' gains a `chisq.yuan` counterpart). The base columns are never overwritten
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
#'   `"yuan"`).
#' @param factor_fun Function computing the correction factor with signature
#'   `(df, n, p, k, n_minus)`.
#'
#' @return Data frame with the base columns unchanged and new columns added:
#'   * `<chisq>.<suffix>`: corrected chi-square
#'   * `<pvalue>.<suffix>`: p-value recomputed from the corrected chi-square
#'   * `<rmsea>.<suffix>`: corrected RMSEA (`c_hat = 1`)
#'   * `<rmsea.robust>.<suffix>`: corrected robust RMSEA (using the scaling
#'     factor as `c_hat`), when robust RMSEA and the scaling factor are
#'     available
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
                                     factor_fun) {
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
        # Robust RMSEA uses the unscaled statistic.
        chisq_std_corrected_vec <- chisq_corrected_vec * c_hat_vec
        results[[paste0(chisq_family$rmsea.robust, ".", suffix)]] <- .swain_rmsea(
            chisq_std_corrected_vec,
            df_vec,
            n_vec,
            c_hat = c_hat_vec,
            n_minus = n_minus
        )
    }

    # Keep corrected unscaled statistics available when both families are requested.
    corrected_unscaled <- paste0("chisq.", suffix)
    if (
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
                identical(p$missing, "listwise") && identical(p$unbounded, "TRUE")
        }, logical(1))
        saturated <- candidates[verified]
        if (length(saturated)) {
            results[[paste0("chisq.", suffix)]][saturated] <- 0
            attr(results, paste0(suffix, "_saturated")) <- stats::setNames(
                rep(list(TRUE), length(saturated)), as.character(results$cluster[saturated])
            )
        }
    }

    results
}

#' Apply Yuan correction to fit measures for all clusters
#'
#' Vectorized post-loop step that adds Yuan-corrected versions of the
#' chi-square, p-value, and RMSEA columns as new columns with a `.yuan`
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
#' @return Data frame with the base columns unchanged and the Yuan columns
#'   added, following the same contract as [.apply_swain_correction()].
#' @keywords internal
.apply_yuan_correction <- function(results, chisq_family, P, k, n_minus = FALSE,
                                   eligible = rep(TRUE, nrow(results)),
                                   configural_provenance = NULL) {
    .apply_correction_columns(
        results, chisq_family, P, k, n_minus = n_minus, eligible = eligible,
        configural_provenance = configural_provenance, suffix = "yuan",
        factor_fun = .yuan_correction_factor
    )
}

#' Add a Yuan correction to a cluster_fit object
#'
#' Convenience wrapper around [.apply_yuan_correction()] for adding `.yuan`
#' columns to an existing `cluster_fit` object without refitting. The number
#' of observed variables, the active chi-square family, and the likelihood are
#' read from the object's attributes; `k` is supplied by the caller.
#'
#' @param results A `cluster_fit` object.
#' @param k Number of latent variables in the fitted model.
#' @param eligible Optional logical vector of rows eligible for the correction.
#'   Defaults to the covariance-only verdict recorded by
#'   `cluster_fit(..., swain_correction = TRUE)`; retained lavaan fits are
#'   used when the verdict is absent. Rows that fail verification are left
#'   uncorrected. Admissibility remains visible in the base columns and does
#'   not by itself remove a correction.
#'
#' @return A `cluster_fit` object with the Yuan columns added and a
#'   `yuan_correction` attribute set to `TRUE`.
#' @keywords internal
.with_yuan_correction <- function(results, k, eligible = NULL) {
    .with_correction(results, k, eligible = eligible, suffix = "yuan",
                    factor_fun = .yuan_correction_factor)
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
#' Bartlett's correction is the reference point for Yuan's correction and is
#' included for comparison; it is not a recommended applied correction.
#'
#' @inheritParams .with_yuan_correction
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
    if (is.null(eligible)) {
        issue <- attr(results, "swain_issue", exact = TRUE)
        if (is.null(issue)) {
            fits <- attr(results, "lavaan_fits", exact = TRUE)
            if (is.list(fits) && length(fits) == nrow(results)) {
                issue <- vapply(fits, function(fit) {
                    if (is.null(fit)) "covariance-only eligibility unavailable" else
                        .ordinary_swain_issue(fit)
                }, character(1))
            }
        }
        if (is.null(issue)) {
            stop("Cannot verify covariance-only eligibility for this correction. ",
                 "Use `cluster_fit(..., swain_correction = TRUE)` to record it, ",
                 "or pass `eligible` explicitly.", call. = FALSE)
        }
        eligible <- !nzchar(issue)
    }
    if (length(eligible) != nrow(results)) {
        stop("`eligible` must have one element per cluster row.", call. = FALSE)
    }
    n_minus <- identical(attr(results, "likelihood"), "wishart")
    configural_provenance <- if (identical(attr(results, "constraint"), "none")) {
        attr(results, "provenance")
    } else {
        NULL
    }
    out <- .apply_correction_columns(
        results, chisq_family, P, k, n_minus = n_minus,
        eligible = eligible, configural_provenance = configural_provenance,
        suffix = suffix, factor_fun = factor_fun
    )
    attr(out, paste0(suffix, "_correction")) <- TRUE
    out
}
