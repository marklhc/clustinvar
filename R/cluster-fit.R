#' Check if a cluster fit is valid for Swain correction
#'
#' A fit is valid if it converges, has no errors, and for scaled estimators,
#' the scaling factor is present and non-missing.
#'
#' @param fit A fitted lavaan object or "try-error".
#' @param is_scaled Logical. If `TRUE`, also check that the scaling factor
#'   is present and valid.
#'
#' @return Logical indicating whether the fit is valid.
#' @keywords internal
.is_valid_cluster_fit <- function(fit, is_scaled) {
    if (
        inherits(fit, "try-error") ||
            !lavaan::lavInspect(fit, "converged")
    ) {
        return(FALSE)
    }

    if (is_scaled) {
        c_hat <- try(
            lavaan::fitMeasures(fit, "chisq.scaling.factor"),
            silent = TRUE
        )
        if (
            inherits(c_hat, "try-error") ||
                (is.numeric(c_hat) && is.na(c_hat))
        ) {
            return(FALSE)
        }
    }

    TRUE
}

#' Fit model for a single cluster
#'
#' Fits the MCFA model to one cluster's data with the prepared parameter table
#' and options. Handles FIML intercept injection bypass and expected-information
#' fallback.
#'
#' @param data_j Data frame for this cluster (only the observed variables).
#' @param pta_within Prepared within-level parameter table from
#'   `.prepare_within_partable()`.
#' @param lav_opts Cleaned lavaan options from `.clean_lavaan_options()` plus
#'   fast-fit options.
#' @param run_do_fit Logical. If `FALSE`, evaluate at MCFA estimates without
#'   re-fitting (`do.fit = FALSE`).
#' @param int_idx Indices of intercept parameters (for FIML bypass).
#' @param is_scaled Logical indicating if estimator is robust/scaled.
#' @param fit_measures Character vector of requested fit measure names.
#' @param P Number of observed variables in the model (used for the small
#'   cluster size check `n_j <= P`).
#'
#' @return A list with:
#'   * `fm`: Named numeric vector of fit measures (or `NULL` if fitting failed).
#'   * `note`: Character string describing any issues, or empty string if none.
#' @keywords internal
.fit_one_cluster <- function(
    data_j,
    pta_within,
    lav_opts,
    run_do_fit,
    int_idx,
    is_scaled,
    fit_measures,
    P
) {
    n_j <- nrow(data_j)

    # Small cluster check
    if (n_j <= P) {
        return(list(fm = NULL, note = "n_j <= P"))
    }

    # FIML intercept injection bypass for evaluate-only fits
    if (!run_do_fit && length(int_idx) > 0) {
        if (
            !is.null(lav_opts$missing) &&
                lav_opts$missing %in% c("fiml", "ml", "direct")
        ) {
            h1_args <- list(
                model = pta_within,
                data = data_j,
                h1 = TRUE,
                do.fit = FALSE,
                missing = lav_opts$missing,
                estimator = lav_opts$estimator,
                se = "none",
                warn = FALSE
            )
            h1_fit <- try(do.call(lavaan::lavaan, h1_args), silent = TRUE)
            if (inherits(h1_fit, "try-error")) {
                return(list(fm = NULL, note = "H1 fit failed"))
            }
            pta_within$start[int_idx] <- lavaan::lavInspect(
                h1_fit,
                "sampstat"
            )$mean[pta_within$lhs[int_idx]]
        } else {
            pta_within$start[int_idx] <- colMeans(
                data_j,
                na.rm = TRUE
            )[pta_within$lhs[int_idx]]
        }
    }

    cluster_args <- lav_opts
    cluster_args$model <- pta_within
    cluster_args$data <- data_j
    cluster_args$do.fit <- run_do_fit
    cluster_args$optim.force.converged <- TRUE

    cluster_fit <- try(do.call(lavaan::lavaan, cluster_args), silent = TRUE)

    # Fallback to expected information if MLR fit fails
    fallback_triggered <- FALSE
    if (!.is_valid_cluster_fit(cluster_fit, is_scaled)) {
        cluster_args$information <- "expected"
        cluster_fit <- try(
            do.call(lavaan::lavaan, cluster_args),
            silent = TRUE
        )
        fallback_triggered <- TRUE
    }

    # Final validation
    if (!.is_valid_cluster_fit(cluster_fit, is_scaled)) {
        return(list(
            fm = NULL,
            note = "Fit failed (Singular information matrices)"
        ))
    }

    # Extract fit measures
    fm <- try(lavaan::fitMeasures(cluster_fit, fit_measures), silent = TRUE)

    if (inherits(fm, "try-error")) {
        return(list(fm = NULL, note = "fitMeasures failed"))
    }

    # Build note about fallback
    note <- ""
    if (fallback_triggered) {
        note <- "FIML: Fallback to Expected Info"
    }

    list(fm = fm[fit_measures], note = note)
}
