#' Unwrap a fitted lavaan object from an `efaList`
#'
#' `lavaan::efa()` does not return a `lavaan` object directly; it returns an
#' `"efaList"` (a list with one `lavaan`-classed element per requested number
#' of factors, plus a `loadings` element). Since `cluster_fit()` fits a single
#' EFA solution per cluster, this extracts that one `lavaan` fit. If `fit` is
#' not an `"efaList"`, it is returned unchanged (e.g., for `cfa`/`sem`/`lavaan`
#' fit functions, or a `"try-error"` from a failed fit).
#'
#' @param fit A fitted object, possibly of class `"efaList"`.
#'
#' @return A `lavaan` object (or the original `fit` if not an `"efaList"`).
#' @keywords internal
.unwrap_efa_fit <- function(fit) {
    if (!inherits(fit, "efaList")) {
        return(fit)
    }

    is_lav <- vapply(fit, inherits, logical(1), what = "lavaan")
    if (sum(is_lav) != 1) {
        stop(
            "lavaan::efa() returned ", sum(is_lav), " factor-number solutions; ",
            "cluster_fit() requires exactly one. Specify a single 'nfactors' ",
            "value via 'fit_function_args'."
        )
    }

    fit[[which(is_lav)]]
}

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
#' Fits the model to one cluster's data with the prepared model input and
#' options. Handles FIML intercept injection bypass and expected-information
#' fallback. Generalized to work with any lavaan fitting function (e.g.,
#' `lavaan::cfa`, `lavaan::sem`, `lavaan::efa`).
#'
#' @param data_j Data frame for this cluster (only the observed variables).
#' @param model_input Model specification: a parameter table (for constraint
#'   `"loadings"` or `"all"`) or original model syntax/partable (for
#'   constraint `"none"`).
#' @param lav_opts Cleaned lavaan options from `.clean_lavaan_options()` plus
#'   fast-fit options.
#' @param run_do_fit Logical. If `FALSE`, evaluate at reference estimates
#'   without re-fitting (`do.fit = FALSE`).
#' @param int_idx Indices of intercept parameters (for FIML bypass). May be
#'   empty or `NULL` when not needed.
#' @param is_scaled Logical indicating if estimator is robust/scaled.
#' @param fit_measures Character vector of requested fit measure names.
#' @param P Number of observed variables in the model (used for the small
#'   cluster size check `n_j <= P`).
#' @param fit_function The lavaan fitting function to call. Defaults to
#'   `lavaan::lavaan`. Set to other functions like `lavaan::cfa` or
#'   `lavaan::efa` for non-standard model types.
#' @param fit_function_args Named list of additional arguments passed to
#'   `fit_function` for each cluster (e.g., `nfactors` and `rotation` for
#'   `lavaan::efa`). Defaults to an empty list.
#'
#' @return A list with:
#'   * `fm`: Named numeric vector of fit measures (or `NULL` if fitting failed).
#'   * `fit`: The fitted lavaan object (or `NULL` if fitting failed).
#'   * `note`: Character string describing any issues, or empty string if none.
#' @keywords internal
.fit_one_cluster <- function(
    data_j,
    model_input,
    lav_opts,
    run_do_fit,
    int_idx,
    is_scaled,
    fit_measures,
    P,
    fit_function = lavaan::lavaan,
    fit_function_args = list()
) {
    n_j <- nrow(data_j)

    # Small cluster check
    if (n_j <= P) {
        return(list(fm = NULL, fit = NULL, note = "n_j <= P (covariance matrix would be singular)"))
    }

    # FIML intercept injection bypass for evaluate-only fits
    # Only applies when model_input is a parameter table (constraint != "none")
    if (!run_do_fit && length(int_idx) > 0) {
        if (
            !is.null(lav_opts$missing) &&
                lav_opts$missing %in% c("fiml", "ml", "direct")
        ) {
            h1_args <- list(
                model = model_input,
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
                return(list(fm = NULL, fit = NULL, note = "H1 fit failed"))
            }
            model_input$start[int_idx] <- lavaan::lavInspect(
                h1_fit,
                "sampstat"
            )$mean[model_input$lhs[int_idx]]
        } else {
            model_input$start[int_idx] <- colMeans(
                data_j,
                na.rm = TRUE
            )[model_input$lhs[int_idx]]
        }
        model_input$est[int_idx] <- model_input$start[int_idx]
        model_input$free[model_input$op %in% c("=~", "~~")] <- 0
    }

    cluster_args <- c(lav_opts, fit_function_args)
    cluster_args$model <- model_input
    cluster_args$data <- data_j
    cluster_args$do.fit <- run_do_fit
    cluster_args$optim.force.converged <- TRUE

    cluster_result <- try(
        .unwrap_efa_fit(do.call(fit_function, cluster_args)),
        silent = TRUE
    )

    # Fallback to expected information if fit fails
    fallback_triggered <- FALSE
    if (!.is_valid_cluster_fit(cluster_result, is_scaled)) {
        cluster_args$information <- "expected"
        cluster_result <- try(
            .unwrap_efa_fit(do.call(fit_function, cluster_args)),
            silent = TRUE
        )
        fallback_triggered <- TRUE
    }

    # Final validation
    if (!.is_valid_cluster_fit(cluster_result, is_scaled)) {
        return(list(
            fm = NULL,
            fit = NULL,
            note = "Fit failed (Singular information matrices)"
        ))
    }

    # Extract fit measures
    fm <- try(lavaan::fitMeasures(cluster_result, fit_measures), silent = TRUE)

    if (inherits(fm, "try-error")) {
        return(list(fm = NULL, fit = NULL, note = "fitMeasures failed"))
    }

    # Build note about fallback
    note <- ""
    if (fallback_triggered) {
        note <- "FIML: Fallback to Expected Info"
    }

    list(fm = fm[fit_measures], fit = cluster_result, note = note)
}
