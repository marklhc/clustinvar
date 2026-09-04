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

#' Evaluate cluster admissibility and return structured diagnostics
#'
#' Determines whether a cluster fit is structurally admissible for downstream
#' pooling and filtering. Admissibility captures structural validity — the fit
#' must have converged, passed lavaan's post-fit checks (no Heywood cases or
#' negative variances), produced fit measures, and returned non-missing chi-square
#' and df values needed for pooling. Severe misfit (e.g., very small p-values
#' or high RMSEA) does not affect admissibility; those are handled separately
#' via [filter_clusters()].
#'
#' @param fit A fitted lavaan object or `try-error`, or `NULL` if fitting failed.
#' @param fm Named numeric vector of fit measures, or `NULL` if extraction failed.
#' @param is_scaled Logical. If `TRUE`, also check that the scaling factor
#'   is present and non-missing.
#' @param chisq_family Named list with `chisq` and `df` element names used
#'   to determine which columns are required for pooling. May be `NULL`.
#'
#' @return A list with:
#'   * `admissible`: Logical. `TRUE` if the cluster is structurally valid.
#'   * `reason`: Character string explaining why inadmissible, or `""` if admissible.
#' @keywords internal
.cluster_admissibility <- function(fit, fm, is_scaled, chisq_family = NULL) {
    # Check 1: fit object must exist and not be try-error
    if (is.null(fit)) {
        return(list(admissible = FALSE, reason = "No fit object"))
    }

    if (inherits(fit, "try-error")) {
        msg <- attr(fit, "condition")
        if (!is.null(msg) && inherits(msg, "message") || !is.null(msg) && inherits(msg, "error")) {
            return(list(admissible = FALSE, reason = paste0("Fit failed: ", conditionMessage(msg))))
        }
        return(list(admissible = FALSE, reason = "Fit failed (try-error)"))
    }

    # Check 2: convergence
    converged <- try(lavaan::lavInspect(fit, "converged"), silent = TRUE)
    if (inherits(converged, "try-error") || !isTRUE(converged)) {
        return(list(admissible = FALSE, reason = "Did not converge"))
    }

    # Check 3: fit measures must be available
    if (is.null(fm)) {
        return(list(admissible = FALSE, reason = "Fit measures unavailable"))
    }

    # Check 4: required chi-square and df columns must be present and
    # non-NA for pooling. Note that lavaan::fitMeasures() may silently omit
    # measures that are unavailable for a given fit (e.g., scaled measures
    # from an unscaled `do.fit = FALSE` fit), so the column names themselves
    # must be verified before subsetting.
    if (!is.null(chisq_family) && !is.null(chisq_family$chisq) && !is.null(chisq_family$df)) {
        if (
            !chisq_family$chisq %in% names(fm) ||
                !chisq_family$df %in% names(fm)
        ) {
            return(list(admissible = FALSE, reason = "Chi-square or df is missing"))
        }
        chisq_val <- fm[[chisq_family$chisq]]
        df_val <- fm[[chisq_family$df]]

        if (is.na(chisq_val) || is.na(df_val)) {
            return(list(admissible = FALSE, reason = "Chi-square or df is missing"))
        }
    }

    # Check 5: for scaled estimators, scaling factor must be present
    if (is_scaled) {
        c_hat <- if (!is.null(fm) && "chisq.scaling.factor" %in% names(fm)) {
            fm[["chisq.scaling.factor"]]
        } else {
            try(
                lavaan::fitMeasures(fit, "chisq.scaling.factor"),
                silent = TRUE
            )
        }
        if (
            inherits(c_hat, "try-error") ||
                (is.numeric(c_hat) && is.na(c_hat))
        ) {
            return(list(admissible = FALSE, reason = "Missing scaling factor"))
        }
    }

    # Check 6: lavaan post-check for Heywood cases and negative variances
    # lavInspect("post.check") returns a scalar TRUE/FALSE. When FALSE, it prints
    # warnings with details about the failures. We suppress those warnings here
    # since they're not actionable in the cluster-fit context.
    postcheck <- try(suppressWarnings(
        lavaan::lavInspect(fit, "post.check")
    ), silent = TRUE)
    if (inherits(postcheck, "try-error")) {
        return(list(admissible = FALSE, reason = "Post-check failed"))
    }

    if (!isTRUE(postcheck)) {
        return(list(
            admissible = FALSE,
            reason = "Post-check failed (negative variance or Heywood case)"
        ))
    }

    list(admissible = TRUE, reason = "")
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
#' @param chisq_family Named list with `chisq` and `df` element names, or `NULL`.
#'   Used by the admissibility check to verify required pooling columns are present.
#'
#' @return A list with:
#'   * `fm`: Named numeric vector of fit measures (or `NULL` if fitting failed).
#'   * `fit`: The fitted lavaan object (or `NULL` if fitting failed).
#'   * `note`: Character string describing any issues, or empty string if none.
#'   * `admissible`: Logical. `TRUE` if the cluster fit is structurally valid.
#'   * `admissibility_note`: Character string explaining why inadmissible, or
#'     empty string if admissible.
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
    fit_function_args = list(),
    chisq_family = NULL
) {
    n_j <- nrow(data_j)

    # Small cluster check
    if (n_j <= P) {
        return(list(
            fm = NULL,
            fit = NULL,
            note = "n_j <= P (covariance matrix would be singular)",
            admissible = FALSE,
            admissibility_note = "n_j <= P (covariance matrix would be singular)"
        ))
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
                return(list(
                    fm = NULL,
                    fit = NULL,
                    note = "H1 fit failed",
                    admissible = FALSE,
                    admissibility_note = "H1 fit failed"
                ))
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
            note = "Fit failed (Singular information matrices)",
            admissible = FALSE,
            admissibility_note = "Fit failed"
        ))
    }

    # Extract fit measures
    fm <- try(lavaan::fitMeasures(cluster_result, fit_measures), silent = TRUE)

    if (inherits(fm, "try-error")) {
        return(list(
            fm = NULL,
            fit = NULL,
            note = "fitMeasures failed",
            admissible = FALSE,
            admissibility_note = "Fit measures unavailable"
        ))
    }

    # lavaan::fitMeasures() returns only the measures it could compute (as a
    # lavaan.vector), silently omitting unavailable ones (e.g., scaled measures
    # from an unscaled `do.fit = FALSE` fit). Re-align to the full requested
    # set so unavailable measures become explicit NAs with proper names.
    fm <- stats::setNames(as.numeric(fm[fit_measures]), fit_measures)

    # Evaluate admissibility from the successful fit
    adm <- .cluster_admissibility(
        fit = cluster_result,
        fm = fm,
        is_scaled = is_scaled,
        chisq_family = chisq_family
    )

    # Build note about fallback
    note <- ""
    if (fallback_triggered) {
        note <- "FIML: Fallback to Expected Info"
    }

    list(
        fm = fm,
        fit = cluster_result,
        note = note,
        admissible = adm$admissible,
        admissibility_note = adm$reason
    )
}
