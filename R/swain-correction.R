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
#' Computes `sqrt(n_groups * max(chisq / c_hat - df, 0) / (df * n))`.
#' The group count follows the multigroup RMSEA convention. Using `c_hat`
#' scales the chi-square; it does not compute robust RMSEA.
#'
#' @param chisq Numeric. Chi-square statistic (may be Swain-corrected or pooled).
#' @param df Numeric. Degrees of freedom.
#' @param n Numeric. Effective sample size: `N - J` under Wishart or `N` under
#'   normal likelihood, for total sample size `N` and cluster count `J`.
#' @param c_hat Numeric. Chi-square scaling factor. Default `1` leaves the
#'   supplied statistic unchanged.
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
#' @param eligible Logical vector indicating verified covariance-only rows.
#' @param configural_provenance Optional per-row fit provenance for verifying
#'   saturated zero contributions in configural fits.
#'
#' @return Data frame with the base columns unchanged and new columns added:
#'   * `<chisq>.swain`: Swain-corrected chi-square
#'   * `<pvalue>.swain`: p-value recomputed from the corrected chi-square
#'   * `<rmsea>.swain`: Swain-corrected RMSEA (`c_hat = 1`)
#'   * `<rmsea.robust>.swain`: Swain-corrected robust RMSEA (using the
#'     scaling factor as `c_hat`), only when base robust RMSEA is finite and
#'     the scaled statistic is verified to use pure scaling
#'   * `c.swain`: the correction factor
#'   * When the family is `"scaled"` and the unscaled `"chisq"` and `"df"`
#'     columns are also present, the unscaled statistics are corrected
#'     separately using the unscaled degrees of freedom. `c.swain` continues
#'     to record the active family's factor.
#' @keywords internal
#' @importFrom stats pchisq
.apply_swain_correction <- function(results, chisq_family, P, n_minus = FALSE,
                                    eligible = rep(TRUE, nrow(results)),
                                    configural_provenance = NULL) {
    .apply_correction_columns(
        results, chisq_family, P, k = 0, n_minus = n_minus,
        eligible = eligible, configural_provenance = configural_provenance,
        suffix = "swain", factor_fun = .swain_factor_k
    )
}

# Verify the local modeled moment space, not the number of free intercepts.
# In a continuous joint model Delta orders observed means before vech(Sigma).
# The mean rank at fixed covariance is rank(Delta) - rank(Delta_cov), both on
# the equality-constrained tangent. Compare model df with the joint rank as a
# guard against unidentified/nonregular models and incompatible Jacobians.
.ordinary_swain_issue <- function(fit, verify_zero_df = FALSE,
                                  verify_covariance_rank = FALSE) {
    unverified <- "Swain unavailable: covariance-only degrees of freedom could not be verified"
    tryCatch({
        opts <- lavaan::lavInspect(fit, "options")
        if (lavaan::lavInspect(fit, "ngroups") != 1L ||
            lavaan::lavInspect(fit, "nlevels") != 1L ||
            .lavaan_has_sampling_weights(fit) ||
            length(lavaan::lavNames(fit, "ov.ord")) ||
            any(vapply(opts[c("conditional.x", "correlation", "group.w.free")],
                       isTRUE, logical(1))) ||
            (isTRUE(opts$fixed.x) && length(lavaan::lavNames(fit, "ov.x")))) {
            return(unverified)
        }
        has_means <- isTRUE(opts$meanstructure)
        if (!has_means && !verify_zero_df && !verify_covariance_rank) return("")
        df <- lavaan::lavInspect(fit, "test")$standard$df
        if (!has_means && !isTRUE(df == 0) && !verify_covariance_rank) return("")

        pt <- lavaan::partable(fit)
        free <- pt$free > 0L
        if (length(fit@Model@ceq.nonlinear.idx) ||
            any(pt$op %in% c("<", ">")) ||
            any(is.finite(pt$lower[free])) || any(is.finite(pt$upper[free]))) {
            return(unverified)
        }
        p <- length(lavaan::lavNames(fit, "ov"))
        delta <- lavaan::lavInspect(fit, "delta")
        eq <- lavaan::lavInspect(fit, "constraints")$ceq.jac
        n_moments <- p * (p + 1) / 2 + if (has_means) p else 0L
        if (!is.matrix(delta) || nrow(delta) != n_moments ||
            any(!is.finite(delta)) || !is.matrix(eq) || any(!is.finite(eq)) ||
            length(df) != 1L || !is.finite(df)) {
            return(unverified)
        }
        if (nrow(eq) && ncol(eq) != ncol(delta)) return(unverified)
        if ((verify_covariance_rank || (verify_zero_df && df == 0)) && ncol(delta)) {
            # Balance the moment and parameter bases before measuring rank.
            # The equality Jacobian acts on the same parameter coordinates.
            if (verify_covariance_rank) {
                # Yuan2015 needs unit-free moments: row maxima can inherit
                # the units of whichever parameter dominates that row.
                sd <- sqrt(diag(lavaan::lavInspect(fit, "sampstat")$cov))
                sd_outer <- tcrossprod(sd)
                row_scale <- c(if (has_means) sd,
                               sd_outer[lower.tri(sd_outer, diag = TRUE)])
                if (length(row_scale) != nrow(delta) ||
                    any(!is.finite(row_scale) | row_scale <= 0)) return(unverified)
            } else {
                row_scale <- apply(abs(delta), 1L, max)
                row_scale[row_scale == 0] <- 1
            }
            delta <- delta / row_scale
            col_scale <- apply(abs(delta), 2L, max)
            if (nrow(eq)) {
                eq_col_scale <- apply(abs(eq), 2L, max)
                if (verify_covariance_rank) {
                    # An equality can identify a parameter whose moment
                    # derivative vanishes. Only then use its equality scale.
                    zero <- col_scale == 0
                    col_scale[zero] <- eq_col_scale[zero]
                } else {
                    col_scale <- pmax(col_scale, eq_col_scale)
                }
            }
            col_scale[col_scale == 0] <- 1
            delta <- sweep(delta, 2L, col_scale, "/")
            if (nrow(eq)) {
                eq <- sweep(eq, 2L, col_scale, "/")
                eq_scale <- apply(abs(eq), 1L, max)
                eq_scale[eq_scale == 0] <- 1
                eq <- eq / eq_scale
            }
        }
        tol <- max(dim(delta)) * max(1, abs(delta)) * sqrt(.Machine$double.eps)
        if (nrow(eq)) {
            q <- qr(t(eq))
            # The complete basis spans the free-parameter space, including
            # directions beyond the number of equality rows.
            tangent <- seq_len(ncol(delta)) > q$rank
            delta <- delta %*% qr.Q(q, complete = TRUE)[, tangent, drop = FALSE]
        }
        rank <- function(x) if (!ncol(x)) 0L else sum(svd(x, nu = 0L, nv = 0L)$d > tol)
        r_joint <- rank(delta)
        if (nrow(delta) - r_joint != df ||
            (verify_covariance_rank && r_joint != ncol(delta))) return(unverified)
        if (!has_means) return("")
        r_cov <- rank(delta[-seq_len(p), , drop = FALSE])
        if (r_joint - r_cov == p) "" else
            "Swain unavailable: the test includes restrictions on the observed means"
    }, error = function(e) unverified)
}

.append_fit_note <- function(note, more) {
    ifelse(!nzchar(more), note, ifelse(nzchar(note), paste(note, more, sep = "; "), more))
}
