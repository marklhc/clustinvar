#' Swain (1975) small-sample correction factor for chi-square statistics
#'
#' Computes the correction factor `c_swain` used to adjust a chi-square
#' statistic for the finite-sample bias that arises when testing hypotheses
#' about a covariance structure with a small sample size. The factor depends
#' only on the degrees of freedom, sample size, and number of observed
#' variables; it does not depend on the chi-square value itself.
#'
#' @param df Numeric vector of degrees of freedom (recycled against `n`
#'   and `p`).
#' @param n Numeric vector of sample sizes (recycled against `df` and `p`).
#' @param p Numeric vector giving the number of observed variables (recycled
#'   against `df` and `n`).
#' @param n_minus Logical. If `TRUE`, the effective sample size is `n - 1`
#'   instead of `n` in the denominator. Use `TRUE` when the chi-square
#'   statistic is based on the Wishart likelihood (`likelihood = "wishart"`),
#'   whose chi-square multiplier is `n_j - 1`.
#'
#' @return Numeric vector of correction factors, with length equal to the
#'   longest of `df`, `n`, and `p`. Returns `NA` for nonfinite inputs,
#'   nonpositive effective sample sizes or factors, or df outside
#'   `(0, p * (p + 1) / 2]`.
#'
#' @keywords internal
.swain_correction_factor <- function(df, n, p, n_minus = FALSE) {
    len <- max(length(df), length(n), length(p))
    df <- rep_len(df, len)
    n <- rep_len(n, len)
    p <- rep_len(p, len)

    c_swain <- rep(NA_real_, len)
    n_eff_full <- if (isTRUE(n_minus)) n - 1 else n
    valid <- is.finite(df) & df > 0 & is.finite(n_eff_full) & n_eff_full > 0 &
        is.finite(p) & p > 0 & df <= p * (p + 1) / 2

    cov_moments <- p[valid] * (p[valid] + 1) / 2
    q_cov <- cov_moments - df[valid]
    h_q <- (sqrt(1 + 8 * q_cov) - 1) / 2

    num_term_p <- p[valid] * (2 * p[valid]^2 + 3 * p[valid] - 1)
    num_term_q <- h_q * (2 * h_q^2 + 3 * h_q - 1)

    c_swain[valid] <- 1 - (num_term_p - num_term_q) / (12 * df[valid] * n_eff_full[valid])
    c_swain[!is.finite(c_swain) | c_swain <= 0] <- NA_real_

    c_swain
}

#' Compute standard RMSEA from chi-square, degrees of freedom, and sample size
#'
#' Applies the standard RMSEA formula. When `c_hat != 1`, the corrected
#' chi-square is divided by `c_hat` first (e.g., for robust estimators).
#' When `n_groups > 1`, a multigroup-style normalization is applied: the
#' excess discrepancy `chisq/c_hat - df` is multiplied by `n_groups`
#' (equivalently, the denominator uses the average group df `df / n_groups`).
#' This matches lavaan's multigroup RMSEA convention when the pooled
#' statistic is a sum across `n_groups` independent groups.
#'
#' @param chisq Numeric. Chi-square statistic (may be Swain-corrected or pooled).
#' @param df Numeric. Degrees of freedom.
#' @param n Numeric. Total sample size.
#' @param c_hat Numeric. Scaling/correction factor. Default `1` gives standard
#'   RMSEA; for robust estimators, use the scaling factor.
#' @param n_groups Numeric. Number of independent groups whose statistics were
#'   summed into `chisq`. Must be a single finite positive integer; the
#'   default `1` reproduces the single-group formula. Invalid values raise an
#'   error, even when the other inputs are invalid.
#'
#' @return Numeric RMSEA value (single value or NA if inputs are invalid).
#' @keywords internal
.pooled_rmsea <- function(chisq, df, n, c_hat = 1, n_groups = 1) {
    if (!is.numeric(n_groups) || length(n_groups) != 1L ||
        !is.finite(n_groups) || n_groups <= 0 || n_groups != floor(n_groups)) {
        stop("n_groups must be a single finite positive integer.")
    }
    if (!all(c(
        is.numeric(chisq),
        is.numeric(df),
        is.numeric(n),
        is.numeric(c_hat)
    )) || any(lengths(list(chisq, df, n, c_hat)) != 1L) ||
        any(!is.finite(c(chisq, df, n, c_hat)))) {
        return(NA_real_)
    }
    if (df <= 0 || n <= 0 || c_hat <= 0 || chisq < 0) {
        return(NA_real_)
    }

    sqrt(pmax(0, n_groups * (chisq / c_hat - df) / (df * n)))
}

#' Compute Swain-corrected RMSEA
#'
#' The Swain correction adjusts chi-square for small samples; this function
#' computes the corresponding RMSEA value. The formula is
#' `sqrt(max(0, (chi2 - df * c_hat) / (df * N)))`, which matches lavaan's
#' `rmsea` when `c_hat = 1` and `rmsea.robust` when `c_hat` is the scaling
#' factor. In the robust case (`c_hat != 1`), `chi2` must be the *unscaled*
#' (standard) chi-square, since `rmsea.robust` is defined in terms of the
#' unscaled statistic. With `c_hat = 1` the chi-square is used as-is.
#'
#' @param chisq_swain Numeric vector of Swain-corrected chi-square values.
#'   When `c_hat != 1`, this must be the *unscaled* (not scaled) chi-square;
#'   when `c_hat = 1` the value is used as-is.
#' @param df Numeric vector of degrees of freedom.
#' @param n Numeric vector of sample sizes.
#' @param c_hat Correction factor. Default `1` gives standard RMSEA; for robust
#'   estimators, pass the scaling factor (e.g., `chisq.scaling.factor`) to
#'   compute a Swain-corrected *robust* RMSEA, matching lavaan's `rmsea.robust`.
#' @param n_minus Logical. If `TRUE`, the effective sample size is `n - 1`
#'   instead of `n` in the RMSEA denominator. Use `TRUE` when the chi-square
#'   statistic is based on the Wishart likelihood (`likelihood = "wishart"`),
#'   whose chi-square multiplier is `n_j - 1`.
#'
#' @return Numeric vector of Swain-corrected RMSEA values.
#' @keywords internal
.swain_rmsea <- function(chisq_swain, df, n, c_hat = 1, n_minus = FALSE) {
    len <- max(length(chisq_swain), length(df), length(n), length(c_hat))
    chisq_swain <- rep_len(chisq_swain, len)
    df <- rep_len(df, len)
    n <- rep_len(n, len)
    c_hat <- rep_len(c_hat, len)

    res <- rep(NA_real_, len)
    n_eff_full <- if (isTRUE(n_minus)) n - 1 else n
    valid <- is.finite(df) & df > 0 & is.finite(chisq_swain) & chisq_swain >= 0 &
        is.finite(n_eff_full) & n_eff_full > 0 & is.finite(c_hat) & c_hat > 0
    n_eff <- n_eff_full[valid]
    res[valid] <- sqrt(pmax(
        0,
        (chisq_swain[valid] - df[valid] * c_hat[valid]) / (df[valid] * n_eff)
    ))

    res
}

#' Apply Swain correction to fit measures for all clusters
#'
#' Vectorized post-loop step that adds Swain-corrected versions of the
#' chi-square, p-value, and RMSEA columns as new columns with a `.swain`
#' suffix (e.g., `chisq` gains a `chisq.swain` counterpart). The base
#' columns are never overwritten or renamed, so uncorrected statistics
#' remain available alongside their corrected values.
#'
#' @param results Data frame with one row per cluster, containing the base
#'   lavaan fit-measure columns.
#' @param chisq_family List as returned by `.detect_chisq_family()`, indicating
#'   which chi-square family is active (`"ml"` or `"scaled"`) and the raw names.
#' @param P Number of observed variables.
#' @param n_minus Logical. If `TRUE`, the Swain correction and the corrected
#'   RMSEA use `n_j - 1` as the effective sample size instead of `n_j`. Use
#'   `TRUE` when the per-cluster fits used the Wishart likelihood
#'   (`likelihood = "wishart"`), so the correction is coherent with the
#'   `(n_j - 1)`-based reference chi-square.
#'
#' @return Data frame with the base columns unchanged and new columns added:
#'   * `<chisq>.swain`: Swain-corrected chi-square
#'   * `<pvalue>.swain`: p-value recomputed from the corrected chi-square
#'   * `<rmsea>.swain`: Swain-corrected RMSEA (`c_hat = 1`)
#'   * `<rmsea.robust>.swain`: Swain-corrected robust RMSEA (using the
#'     scaling factor as `c_hat`), when robust RMSEA and the scaling factor
#'     are available
#'   * `c.swain`: the correction factor
#'   * When the family is `"scaled"` and an unscaled `"chisq"` column is also
#'     present: `chisq.swain`, `pvalue.swain`, and `rmsea.swain` are
#'     additionally stored (using the same `c.swain` factor).
#' @keywords internal
#' @importFrom stats pchisq
.apply_swain_correction <- function(results, chisq_family, P, n_minus = FALSE) {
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

    c_swain_vec <- .swain_correction_factor(df_vec, n_vec, P, n_minus = n_minus)
    chisq_swain_vec <- chisq_vec * c_swain_vec

    results[[paste0(chisq_raw, ".swain")]] <- chisq_swain_vec
    results[["c.swain"]] <- c_swain_vec

    if (!is.null(chisq_family$pvalue) && chisq_family$pvalue %in% names(results)) {
        results[[paste0(chisq_family$pvalue, ".swain")]] <- pchisq(
            chisq_swain_vec,
            df = df_vec,
            lower.tail = FALSE
        )
    }

    if (!is.null(chisq_family$rmsea) && chisq_family$rmsea %in% names(results)) {
        results[[paste0(chisq_family$rmsea, ".swain")]] <- .swain_rmsea(
            chisq_swain_vec,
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
        chisq_std_swain_vec <- chisq_swain_vec * c_hat_vec
        results[[paste0(chisq_family$rmsea.robust, ".swain")]] <- .swain_rmsea(
            chisq_std_swain_vec,
            df_vec,
            n_vec,
            c_hat = c_hat_vec,
            n_minus = n_minus
        )
    }

    # Keep corrected unscaled statistics available when both families are requested.
    if (
        "chisq" %in% names(results) &&
        chisq_raw != "chisq" &&
        !"chisq.swain" %in% names(results)
    ) {
        chisq_unscaled_vec <- results[["chisq"]]
        chisq_unscaled_swain <- chisq_unscaled_vec * c_swain_vec

        if (!"df" %in% names(results)) {
            results[["chisq.swain"]] <- chisq_unscaled_swain
            return(results)
        }

        df_unscaled_vec <- results[["df"]]
        results[["chisq.swain"]] <- chisq_unscaled_swain

        if ("pvalue" %in% names(results)) {
            results[["pvalue.swain"]] <- pchisq(
                chisq_unscaled_swain,
                df = df_unscaled_vec,
                lower.tail = FALSE
            )
        }

        if ("rmsea" %in% names(results)) {
            results[["rmsea.swain"]] <- .swain_rmsea(
                chisq_unscaled_swain,
                df_unscaled_vec,
                n_vec,
                c_hat = 1,
                n_minus = n_minus
            )
        }
    }

    results
}
