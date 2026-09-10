#' Resolve fit measures and lavaan options for per-cluster fits
#'
#' Shared by both [cluster_fit.lavaan()] and [cluster_fit.data.frame()].
#' Resolves the requested (or default) fit measures, configures the
#' `baseline` and fast-fit lavaan options (with user-supplied `...` arguments
#' taking precedence), detects the chi-square family, and determines whether
#' the Swain correction can be applied (warning if requested but not
#' possible). Unless the user explicitly sets `likelihood` via `...`, the
#' per-cluster fits default to the Wishart likelihood
#' (`likelihood = "wishart"`), whose reference chi-square is based on
#' `n_j - 1` degrees of freedom.
#'
#' @param fit_measures Character vector of requested fit measure names, or
#'   `NULL` to use the defaults for the estimator type.
#' @param is_scaled Logical indicating if the estimator is robust/scaled.
#' @param lav_opts Cleaned lavaan options from `.clean_lavaan_options()`.
#' @param swain_correction Logical. If `TRUE`, the Swain correction is
#'   requested (see [cluster_fit()]).
#' @param dots Named list of user-supplied additional arguments (from `...`)
#'   that override the fast-fit options.
#'
#' @return A list with:
#'   * `fit_measures`: The resolved fit measure names.
#'   * `lav_opts`: The updated lavaan options (baseline, fast-fit options,
#'     and user overrides applied).
#'   * `chisq_family`: Named list identifying the chi-square family, as
#'     returned by `.detect_chisq_family()` (with `NULL` entries for absent
#'     families).
#'   * `swain_enabled`: Logical. `TRUE` if the Swain correction will be
#'     applied.
#'   * `is_wishart`: Logical. `TRUE` if the per-cluster fits will use the
#'     Wishart likelihood (`likelihood = "wishart"`), whose reference
#'     chi-square is based on `n_j - 1` degrees of freedom.
#' @keywords internal
.resolve_fit_measures <- function(
    fit_measures,
    is_scaled,
    lav_opts,
    swain_correction = TRUE,
    dots = list()
) {
    if (is.null(fit_measures)) {
        fit_measures <- .default_fit_measures(is_scaled)
    } else {
        fit_measures <- .inject_dependent_fit_measures(fit_measures, is_scaled)
    }

    if (.needs_baseline_measures(fit_measures)) {
        lav_opts$baseline <- TRUE
    } else if (is.null(lav_opts$baseline)) {
        lav_opts$baseline <- FALSE
    }

    # Build fast-fit options, then let user-supplied ... override them
    fast_opts <- .fast_lavaan_options(fit_measures)
    for (opt in names(fast_opts)) {
        lav_opts[[opt]] <- fast_opts[[opt]]
    }
    for (opt in names(dots)) {
        lav_opts[[opt]] <- dots[[opt]]
    }

    # Default to Wishart likelihood unless the user explicitly supplies a
    # non-NULL likelihood via .... The Wishart likelihood makes lavaan
    # natively report the (n_j - 1)-based chi-square, the correct reference
    # for a single cluster's covariance matrix. A bare `likelihood = NULL`
    # (e.g. from piping through an optional argument) counts as "not
    # specified", so the default still applies.
    user_likelihood <- if ("likelihood" %in% names(dots)) dots[["likelihood"]] else NULL
    if (is.null(user_likelihood)) {
        lav_opts$likelihood <- "wishart"
    }
    is_wishart <- identical(lav_opts$likelihood, "wishart")

    # Detect chi-square family (which raw names to correct via Swain)
    chisq_family <- .detect_chisq_family(fit_measures)

    swain_enabled <- swain_correction &&
        !is.null(chisq_family$chisq) &&
        !is.null(chisq_family$df)
    if (swain_correction && !swain_enabled) {
        warning(
            "Swain correction requested but neither 'chisq'/'df' nor ",
            "'chisq.scaled'/'df.scaled' found in fit_measures. ",
            "Correction will not be applied."
        )
    }

    list(
        fit_measures = fit_measures,
        lav_opts = lav_opts,
        chisq_family = chisq_family,
        swain_enabled = swain_enabled,
        is_wishart = is_wishart
    )
}

#' Assemble per-cluster result rows into a data frame
#'
#' Shared by both [cluster_fit.lavaan()] and [cluster_fit.data.frame()].
#' Builds the results data frame with one row per cluster and the fixed
#' column layout (cluster ID, sample size, fit measures, diagnostics),
#' filling in each cluster's values and defaulting `note`/`admissible`/
#' `admissibility_note` for rows where a cluster produced no values.
#'
#' @param result_rows List of per-cluster result lists (one element per
#'   cluster, in cluster order), as built in the fitting loop.
#' @param n_clusters Number of clusters (number of rows in the result).
#' @param fit_measures Character vector of fit measure column names.
#'
#' @return A data frame with one row per cluster and columns
#'   `c("cluster", "n_j", fit_measures, "note", "admissible",
#'   "admissibility_note")`.
#' @keywords internal
.assemble_cluster_results <- function(result_rows, n_clusters, fit_measures) {
    # Combine per-cluster rows into a single data frame, preserving column
    # order and filling missing fit measures with NA where a cluster's fit
    # failed.
    all_cols <- c("cluster", "n_j", fit_measures, "note", "admissible", "admissibility_note")
    results <- as.data.frame(matrix(
        NA,
        nrow = n_clusters,
        ncol = length(all_cols),
        dimnames = list(NULL, all_cols)
    ))
    results$note <- ""
    results$admissible <- FALSE
    results$admissibility_note <- ""

    for (i in seq_len(n_clusters)) {
        row <- result_rows[[i]]
        for (col in names(row)) {
            results[i, col] <- row[[col]]
        }
    }

    results
}

#' Apply post-assembly processing to cluster fit results
#'
#' Shared by both [cluster_fit.lavaan()] and [cluster_fit.data.frame()].
#' Applies the Swain small-sample correction (if enabled) and the p-value
#' adjustment to the assembled results data frame.
#'
#' @param results Assembled results data frame from
#'   `.assemble_cluster_results()`.
#' @param swain_enabled Logical. If `TRUE`, apply the Swain correction.
#' @param chisq_family Named list with `chisq` and `df` element names, as
#'   returned by `.detect_chisq_family()`.
#' @param P Number of observed variables in the model (used by the Swain
#'   correction).
#' @param adjust P-value adjustment method passed to [stats::p.adjust()].
#' @param n_minus Logical. If `TRUE`, the Swain correction uses `n_j - 1` as
#'   the effective sample size (for coherence with the Wishart likelihood's
#'   `(n_j - 1)`-based reference chi-square). Default `FALSE`.
#'
#' @return The processed results data frame.
#' @keywords internal
.post_process_cluster_results <- function(
    results,
    swain_enabled,
    chisq_family,
    P,
    adjust,
    n_minus = FALSE
) {
    if (swain_enabled) {
        results <- .apply_swain_correction(results, chisq_family, P, n_minus = n_minus)
    }

    # Handles column ordering internally
    .adjust_cluster_pvalues(results, adjust)
}
