.within_names <- function(fit, type) {
    if ("level" %in% names(lavaan::partable(fit))) {
        lavaan::lavNames(fit, type = type, level = 1L)
    } else {
        lavaan::lavNames(fit, type = type)
    }
}

#' Resolve fit measures and lavaan options for per-cluster fits
#'
#' Resolves measures, user overrides, and Wishart defaults for both fitting methods.
#'
#' @param fit_measures Character vector of requested fit measure names, or
#'   `NULL` to use the defaults for the estimator type.
#' @param lav_opts Cleaned lavaan options from `.clean_lavaan_options()`.
#' @param swain_correction Logical. If `TRUE`, the Swain correction is
#'   requested (see [cluster_fit()]).
#' @param dots Named list of user-supplied additional arguments (from `...`)
#'   that override the fast-fit options.
#' @param fiml_sb_test Logical. If `TRUE`, append the custom SB-FIML family
#'   after resolving ordinary lavaan measures.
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
#'     Wishart likelihood (`likelihood = "wishart"`).
#'   * `is_scaled`: Logical indicating whether the resolved options use a robust test.
#' @keywords internal
.resolve_fit_measures <- function(
    fit_measures,
    lav_opts,
    swain_correction = TRUE,
    dots = list(),
    fiml_sb_test = FALSE
) {
    if (fiml_sb_test && (!is.logical(swain_correction) ||
                         length(swain_correction) != 1L || is.na(swain_correction))) {
        stop("`swain_correction` must be TRUE or FALSE.", call. = FALSE)
    }
    for (opt in names(dots)) {
        lav_opts[[opt]] <- dots[[opt]]
    }
    is_scaled <- .is_scaled_estimator(lav_opts)

    if (is.null(fit_measures)) {
        fit_measures <- .default_fit_measures(is_scaled)
    } else {
        fit_measures <- .inject_dependent_fit_measures(fit_measures, is_scaled)
    }

    lav_opts$baseline <- .needs_baseline_measures(fit_measures)

    # Collect baseline statistics alongside the target statistics when
    # baseline-relative indices are requested (opt-in; no refits).
    fit_measures <- .inject_baseline_measures(fit_measures, is_scaled)

    # Contradictory request guard: baseline-relative measures need lavaan's
    # baseline model. With `baseline = FALSE` lavaan would silently compute
    # an independence model during fitMeasures() extraction, which defeats
    # the opt-in rule; reject the combination with actionable guidance.
    if (isTRUE(lav_opts$baseline) && identical(dots[["baseline"]], FALSE)) {
        stop(
            "Baseline-relative fit measures (cfi, tli, nfi, ...) were requested ",
            "but baseline fitting is disabled via `baseline = FALSE`. Either ",
            "remove the baseline-relative measures or omit `baseline = FALSE` ",
            "so the baseline model is fitted within the per-cluster fits."
        )
    }

    fast_opts <- .fast_lavaan_options(fit_measures)
    for (opt in names(fast_opts)) {
        lav_opts[[opt]] <- fast_opts[[opt]]
    }
    for (opt in names(dots)) {
        lav_opts[[opt]] <- dots[[opt]]
    }

    # NULL likelihood overrides also use the package default. Normalize the
    # recognized values so stored metadata and downstream sample-size choices
    # use the same canonical spelling as fitting provenance.
    user_likelihood <- if ("likelihood" %in% names(dots)) dots[["likelihood"]] else NULL
    if (is.null(user_likelihood)) {
        lav_opts$likelihood <- "wishart"
    } else if (is.character(user_likelihood) && length(user_likelihood) == 1L &&
               !is.na(user_likelihood) &&
               tolower(user_likelihood) %in% c("normal", "wishart")) {
        lav_opts$likelihood <- tolower(user_likelihood)
    }
    is_wishart <- identical(tolower(as.character(lav_opts$likelihood)), "wishart")
    # Recompute this likelihood-dependent default rather than inheriting it.
    if (!"sample.cov.rescale" %in% names(dots)) {
        lav_opts$sample.cov.rescale <- !is_wishart
    }

    if (fiml_sb_test) {
        fit_measures <- unique(c(setdiff(fit_measures, .fiml_sb_columns()),
                                 "chisq", "df", "pvalue",
                                 .fiml_sb_columns(swain_correction)))
        chisq_family <- list(family = "fiml.sb", chisq = "chisq.sb.fiml",
                             df = "df", pvalue = "pvalue.sb.fiml",
                             rmsea = "rmsea.sb.fiml", scaling.factor = "c.sb.fiml")
    } else {
        chisq_family <- .detect_chisq_family(fit_measures)
    }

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
        is_wishart = is_wishart,
        is_scaled = is_scaled,
        baseline_needed = lav_opts$baseline
    )
}

#' Assemble per-cluster result rows into a data frame
#'
#' Builds typed columns and fills unavailable fit measures with `NA`.
#'
#' @param result_rows List of per-cluster result lists (one element per
#'   cluster, in cluster order), as built in the fitting loop.
#' @param fit_measures Character vector of fit measure column names.
#'
#' @return A data frame with one row per cluster and columns
#'   `c("cluster", "n_j", fit_measures, "note", "admissible",
#'   "admissibility_note")`.
#' @keywords internal
.assemble_cluster_results <- function(result_rows, fit_measures) {
    columns <- list(
        cluster = do.call(c, lapply(result_rows, `[[`, "cluster")),
        n_j = vapply(result_rows, `[[`, numeric(1), "n_j")
    )
    for (col in fit_measures) {
        columns[[col]] <- vapply(result_rows,
            function(row) row[[col]] %||% NA_real_, numeric(1))
    }
    columns$note <- vapply(result_rows, `[[`, character(1), "note")
    columns$admissible <- vapply(result_rows, `[[`, logical(1), "admissible")
    columns$admissibility_note <- vapply(result_rows, `[[`, character(1), "admissibility_note")
    as.data.frame(columns, stringsAsFactors = FALSE)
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
    if (swain_enabled && !identical(chisq_family$family, "fiml.sb")) {
        results <- .apply_swain_correction(results, chisq_family, P, n_minus = n_minus)
    }

    .adjust_cluster_pvalues(results, adjust)
}
