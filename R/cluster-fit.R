#' Unwrap a fitted lavaan object from an `efaList`
#'
#' Extracts the single lavaan solution when EFA returns an `efaList`.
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
#' Requires convergence and, for nonsaturated robust fits, a finite positive
#' scaling factor.
#'
#' @param fit A fitted lavaan object or "try-error".
#' @param is_scaled Logical. If `TRUE`, also check that the scaling factor
#'   is present and valid.
#'
#' @return Logical indicating whether the fit is valid.
#' @keywords internal
.is_valid_cluster_fit <- function(fit, is_scaled) {
    if (!inherits(fit, "lavaan") ||
        !isTRUE(lavaan::lavInspect(fit, "converged"))) {
        return(FALSE)
    }

    if (is_scaled) {
        c_hat <- try(
            lavaan::fitMeasures(fit, c("chisq.scaling.factor", "df")),
            silent = TRUE
        )
        if (inherits(c_hat, "try-error") ||
            !.valid_scaling_factor(c_hat["chisq.scaling.factor"], c_hat["df"])) {
            return(FALSE)
        }
    }

    TRUE
}

# Saturated models have no scaling factor because there is no test to scale.
.valid_scaling_factor <- function(c_hat, df = NA_real_) {
    (length(df) == 1L && is.finite(df) && df == 0) ||
        (length(c_hat) == 1L && is.finite(c_hat) && c_hat > 0)
}

#' Evaluate cluster admissibility and return structured diagnostics
#'
#' Checks convergence, requested test statistics, scaling, and lavaan post-checks.
#' Model fit quality is assessed separately by [filter_clusters()].
#'
#' @param fit A fitted lavaan object or `try-error`, or `NULL` if fitting failed.
#' @param fm Named numeric vector of fit measures, or `NULL` if extraction failed.
#' @param is_scaled Logical. If `TRUE`, also check that the scaling factor
#'   is finite and positive unless the model is saturated.
#' @param chisq_family Named list with `chisq` and `df` element names used
#'   to determine which columns are required for pooling. May be `NULL`.
#'
#' @return A list with:
#'   * `admissible`: Logical. `TRUE` if the cluster is structurally valid.
#'   * `reason`: Character string explaining why inadmissible, or `""` if admissible.
#' @keywords internal
.cluster_admissibility <- function(fit, fm, is_scaled, chisq_family = NULL) {
    if (is.null(fit)) {
        return(list(admissible = FALSE, reason = "No fit object"))
    }

    if (inherits(fit, "try-error")) {
        msg <- attr(fit, "condition")
        if (!is.null(msg) && inherits(msg, "condition")) {
            return(list(admissible = FALSE, reason = paste0("Fit failed: ", conditionMessage(msg))))
        }
        return(list(admissible = FALSE, reason = "Fit failed (try-error)"))
    }

    converged <- try(lavaan::lavInspect(fit, "converged"), silent = TRUE)
    if (inherits(converged, "try-error") || !isTRUE(converged)) {
        return(list(admissible = FALSE, reason = "Did not converge"))
    }

    if (is.null(fm)) {
        return(list(admissible = FALSE, reason = "Fit measures unavailable"))
    }

    if (!is.null(chisq_family) && !is.null(chisq_family$chisq) && !is.null(chisq_family$df)) {
        if (
            !chisq_family$chisq %in% names(fm) ||
                !chisq_family$df %in% names(fm)
        ) {
            return(list(admissible = FALSE, reason = "Chi-square or df is missing"))
        }
        chisq_val <- fm[[chisq_family$chisq]]
        df_val <- fm[[chisq_family$df]]

        if (!is.finite(chisq_val) || !is.finite(df_val)) {
            return(list(admissible = FALSE, reason = "Chi-square or df is missing"))
        }
    }

    if (is_scaled) {
        c_hat <- if (!is.null(fm) && "chisq.scaling.factor" %in% names(fm)) {
            fm[["chisq.scaling.factor"]]
        } else {
            try(
                lavaan::fitMeasures(fit, "chisq.scaling.factor"),
                silent = TRUE
            )
        }
        df <- if ("df.scaled" %in% names(fm)) fm[["df.scaled"]] else {
            try(lavaan::fitMeasures(fit, "df"), silent = TRUE)
        }
        if (inherits(c_hat, "try-error") || inherits(df, "try-error") ||
            !.valid_scaling_factor(c_hat, df)) {
            return(list(admissible = FALSE, reason = "Missing scaling factor"))
        }
    }

    # Report post-check failures in the diagnostics rather than repeated warnings.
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
#' @param lav_opts Resolved lavaan options, used as provenance fallback when
#'   the fit object is unavailable (passed to `.fit_provenance()`).
#' @param is_wishart Logical. `TRUE` if the fits use the Wishart likelihood
#'   (passed to `.fit_provenance()`).
#' @param complete_data Logical. Whether the original, model-relevant
#'   observations for this cluster were complete before lavaan missing-data
#'   handling.
#' @param check_swain Logical. Whether to verify ordinary Swain eligibility
#'   using the effective local fit.
#' @param verify_zero_df Logical. Whether to check that a zero-df covariance
#'   model spans the full covariance moment space.
#' @param check_identification Logical. Whether to verify local identification
#'   of the conditional constrained model.
#' @param check_yuan2005 Logical. Whether to collect eligibility and dimensions
#'   for public Yuan 2005 from the effective fit.
#' @param check_yuan2015 Logical. Whether to verify the effective local test
#'   for the Yuan, Tian, and Yanagihara (2015) correction.
#' @param check_yuan2017 Logical. Whether to retain the optional SB-FIML
#'   spectrum for the complete-data Yuan 2017 correction.
#' @param check_reference_partial Logical. Whether to verify effective
#'   options before extracting statistics from a partial reference fit.
#'
#' @return A list with:
#'   * `fm`: Named numeric vector of fit measures (or `NULL` if fitting failed).
#'   * `fit`: The fitted lavaan object (or `NULL` if fitting failed).
#'   * `n_j`: Retained sample size for a successful fit.
#'   * `note`: Character string describing any issues, or empty string if none.
#'   * `swain_issue`: Character string explaining why ordinary Swain is
#'     unavailable, or empty if it was verified. Absent if not checked.
#'   * `yuan2005_info`: Eligibility and dimensions for public Yuan 2005 when requested.
#'   * `yuan2015_info`: Verified covariance test or an ineligibility reason.
#'   * `sb`: Internal SB-FIML record for Yuan 2017, when requested.
#'   * `admissible`: Logical. `TRUE` if the cluster fit is structurally valid.
#'   * `admissibility_note`: Character string explaining why inadmissible, or
#'     empty string if admissible.
#'   * `provenance`: Named list of fitting provenance (estimator, robust test,
#'     likelihood, missing mode, categorical status) from the effective fit, or
#'     `NULL` on early-return failure paths.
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
    chisq_family = NULL,
    is_wishart = FALSE,
    complete_data = !anyNA(data_j),
    check_swain = FALSE,
    verify_zero_df = FALSE,
    check_identification = FALSE,
    check_yuan2005 = FALSE,
    check_yuan2015 = FALSE,
    check_yuan2017 = FALSE,
    check_reference_partial = FALSE
) {
    n_j <- nrow(data_j)
    fiml_sb_test <- identical(chisq_family$family, "fiml.sb")
    sb_provenance <- function(fit) {
        provenance <- .fit_provenance(fit, lav_opts, is_wishart = FALSE)
        provenance$test <- "fiml.sb"
        provenance
    }

    if (n_j <= P) {
        reason <- if (n_j == 0L) "No usable observations after missing-data handling" else
            "n_j <= P (covariance matrix would be singular)"
        return(list(
            fm = NULL,
            fit = NULL,
            note = reason,
            admissible = FALSE,
            admissibility_note = reason,
            provenance = if (fiml_sb_test) sb_provenance(NULL)
        ))
    }

    # Evaluate reference covariances at cluster-specific observed means.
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
    }

    cluster_args <- utils::modifyList(lav_opts, fit_function_args, keep.null = TRUE)
    cluster_args$model <- model_input
    cluster_args$data <- data_j
    cluster_args$do.fit <- run_do_fit
    if (!fiml_sb_test) cluster_args$optim.force.converged <- !run_do_fit

    cluster_result <- try(
        .unwrap_efa_fit(do.call(fit_function, cluster_args)),
        silent = TRUE
    )
    custom_scope <- length(.custom_lavaan_fitter_formals(fit_function)) > 0L
    if (custom_scope) .reject_unsupported_lavaan_scope(fit = cluster_result)
    if (check_reference_partial && inherits(cluster_result, "lavaan")) {
        .check_reference_partial_options(lavaan::lavInspect(cluster_result, "options"),
            expected_likelihood = if (is_wishart) "wishart" else "normal",
            pt = lavaan::parTable(cluster_result))
    }

    fallback_triggered <- FALSE
    if (!.is_valid_cluster_fit(cluster_result, is_scaled) &&
        is_scaled && !all(lav_opts$information == "expected")) {
        cluster_args$information <- "expected"
        cluster_result <- try(
            .unwrap_efa_fit(do.call(fit_function, cluster_args)),
            silent = TRUE
        )
        if (custom_scope) .reject_unsupported_lavaan_scope(fit = cluster_result)
        fallback_triggered <- TRUE
    }

    if (!.is_valid_cluster_fit(cluster_result, is_scaled)) {
        reason <- if (fiml_sb_test) {
            paste0("SB-FIML: ", if (inherits(cluster_result, "try-error")) {
                conditionMessage(attr(cluster_result, "condition"))
            } else "H0 fit did not converge.")
        } else "Fit failed"
        return(list(
            fm = NULL,
            fit = NULL,
            note = if (fiml_sb_test) reason else
                "Fit failed, did not converge, or produced an invalid robust scaling factor",
            admissible = FALSE,
            admissibility_note = reason,
            provenance = if (fiml_sb_test) sb_provenance(cluster_result)
        ))
    }

    if (check_identification) {
        identified <- tryCatch({
            delta <- lavaan::lavInspect(cluster_result, "delta")
            jac <- lavaan::lavInspect(cluster_result, "con.jac")
            # Only equality restrictions reduce the dimension of the model.
            eq <- jac[attr(jac, "ceq.idx"), , drop = FALSE]
            derivative <- rbind(delta, eq)
            qr(derivative)$rank == ncol(derivative)
        }, error = function(e) FALSE)
        if (!identified) {
            reason <- "Local identification could not be verified for the constrained model"
            return(list(
                fm = NULL,
                fit = cluster_result,
                n_j = lavaan::lavInspect(cluster_result, "nobs"),
                note = reason,
                admissible = FALSE,
                admissibility_note = reason,
                provenance = if (fiml_sb_test) sb_provenance(cluster_result) else
                    .fit_provenance(cluster_result, lav_opts, is_wishart = is_wishart)
            ))
        }
    }

    lav_measures <- if (fiml_sb_test) setdiff(fit_measures, .fiml_sb_columns()) else fit_measures
    extracted <- try(.extract_lavaan_fit_measures(cluster_result, lav_measures,
                                                  warn = cluster_args$warn), silent = TRUE)

    if (inherits(extracted, "try-error")) {
        return(list(
            fm = NULL,
            fit = NULL,
            note = "fitMeasures failed",
            admissible = FALSE,
            admissibility_note = "Fit measures unavailable",
            provenance = if (fiml_sb_test) sb_provenance(cluster_result)
        ))
    }

    # Unavailable measures may be omitted by lavaan; restore them as named NAs.
    fm <- .normalize_fit_measures(extracted, lav_measures)

    sb_note <- ""
    sb_failed <- FALSE
    sb <- NULL
    if (fiml_sb_test) {
        swain <- "chisq.sb.fiml.swain" %in% fit_measures
        spectrum <- check_yuan2017 && !anyNA(cluster_result@Data@X[[1L]])
        sb <- tryCatch(.fiml_sb_fit(cluster_result, swain_correction = swain,
                                    spectrum = spectrum), error = identity)
        if (inherits(sb, "error")) {
            sb_failed <- TRUE
            sb_note <- paste0("SB-FIML: ", conditionMessage(sb))
        } else {
            sb$rmsea.sb.fiml <- .pooled_rmsea(sb$chisq.sb.fiml, sb$df, sb$n)
            if (swain) {
                sb$rmsea.sb.fiml.swain <- .pooled_rmsea(sb$chisq.sb.fiml.swain, sb$df, sb$n)
                if (is.na(sb$c.swain)) {
                    sb_note <- "SB-FIML: Swain unavailable; requires covariance-only df and a valid Swain factor."
                }
            }
            fm <- c(fm, unlist(sb[.fiml_sb_columns(swain)], use.names = TRUE))
        }
    }

    adm <- .cluster_admissibility(
        fit = cluster_result,
        fm = fm,
        is_scaled = is_scaled,
        chisq_family = chisq_family
    )

    note <- sb_note
    # A missing optional Swain factor leaves the SB statistic and the fit
    # structurally admissible; only the note records the omission. A failure of
    # the SB computation itself leaves no usable statistic for the family.
    if (sb_failed) adm <- list(admissible = FALSE, reason = sb_note)
    if (fallback_triggered) {
        note <- .append_fit_note(note, "Fallback to expected information")
    }
    note <- .append_fit_note(note, .fit_measure_note(extracted, lav_measures))
    swain_issue <- if (check_swain && !fiml_sb_test) {
        .ordinary_swain_issue(cluster_result, verify_zero_df = verify_zero_df)
    }

    provenance <- if (fiml_sb_test) sb_provenance(cluster_result) else
        .fit_provenance(cluster_result, lav_opts, is_wishart = is_wishart)
    test_components <- .extract_mlmvs_components(
        cluster_result, complete_data = complete_data
    )

    list(
        fm = fm,
        fit = cluster_result,
        n_j = lavaan::lavInspect(cluster_result, "nobs"),
        note = note,
        swain_issue = swain_issue,
        sb = if (check_yuan2017) sb,
        yuan2005_info = if (check_yuan2005) .yuan2005_fit_info(
            cluster_result, provenance, is_wishart, verify_zero_df,
            complete_data = complete_data, input_n = n_j, fm = fm, sb_fiml = fiml_sb_test
        ),
        yuan2015_info = if (check_yuan2015) .yuan2015_fit_info(
            cluster_result, provenance, adm$admissible, data = data_j,
            complete_data = complete_data, sb_fiml = fiml_sb_test
        ),
        admissible = adm$admissible,
        admissibility_note = adm$reason,
        provenance = provenance,
        test_components = test_components
    )
}

# Keep the unrounded test ingredients needed for global moment matching without
# retaining the lavaan object. Missing ingredients remain explicit NAs.
.extract_mlmvs_components <- function(fit, complete_data) {
    unavailable <- list(complete_data = isTRUE(complete_data),
                        component_status = "unavailable")
    if (!inherits(fit, "lavaan")) return(unavailable)
    tests <- try(lavaan::lavInspect(fit, "test"), silent = TRUE)
    if (inherits(tests, "try-error") || !is.list(tests) ||
        is.null(tests[["mean.var.adjusted"]])) return(unavailable)
    robust <- tests[["mean.var.adjusted"]]
    standard <- tests[["standard"]]
    opts <- try(lavaan::lavInspect(fit, "options"), silent = TRUE)
    if (inherits(opts, "try-error") || !is.list(opts)) opts <- list()
    number <- function(x, key) {
        value <- x[[key]]
        if (is.numeric(value) && length(value) == 1L) as.numeric(value) else NA_real_
    }
    list(
        raw_statistic = number(standard, "stat"),
        model_df = number(standard, "df"),
        adjusted_statistic = number(robust, "stat"),
        reference_df = number(robust, "df"),
        scaling_factor = number(robust, "scaling.factor"),
        trace1 = number(robust, "trace.UGamma"),
        trace2 = number(robust, "trace.UGamma2"),
        selected_test = robust$test %||% NA_character_,
        base_test = robust$scaled.test %||% NA_character_,
        information = paste(opts$information, collapse = ","),
        observed_information = paste(opts$observed.information, collapse = ","),
        h1_information = paste(opts$h1.information, collapse = ","),
        mimic = as.character(opts$mimic %||% NA_character_),
        df_convention = if (identical(tolower(opts$mimic %||% ""), "mplus")) {
            "rounded"
        } else if (identical(tolower(opts$mimic %||% ""), "lavaan")) {
            "unrounded"
        } else {
            NA_character_
        },
        complete_data = isTRUE(complete_data),
        component_status = "available"
    )
}

# Negative standard df establishes underidentification; nonnegative df does
# not establish identification. Use the fit's own test, not scaled or table df.
.negative_standard_df_note <- function(fit) {
    tests <- tryCatch(lavaan::lavInspect(fit, "test"), error = function(e) NULL)
    standard <- tests[["standard"]]
    if (is.null(standard)) {
        # lavaan can return an unnamed test list for negative df.
        for (test in tests) {
            if (identical(test[["test"]], "standard")) {
                standard <- test
                break
            }
        }
    }
    df <- standard[["df"]]
    if (is.numeric(df) && length(df) == 1L && is.finite(df) && df < 0) {
        paste0("Underidentified configural model (standard df = ", df, ").")
    }
}
