.validate_cluster_ids <- function(ids, n = NULL) {
    if (!is.atomic(ids) || is.null(ids) || is.complex(ids) || !is.null(dim(ids))) {
        stop("`cluster` must be a column name or a one-dimensional atomic vector (including factors, excluding complex values).",
             call. = FALSE)
    }
    if (!is.null(n) && length(ids) != n) {
        stop("cluster vector length (", length(ids),
             ") does not match rows of data (", n, ").", call. = FALSE)
    }
    keys <- as.character(unique(ids[!is.na(ids)]))
    if (anyNA(keys) || any(!nzchar(trimws(keys)))) {
        stop("Non-missing cluster IDs must have non-empty character keys with at least one non-whitespace character.",
             call. = FALSE)
    }
    if (anyDuplicated(keys)) {
        stop("Distinct cluster IDs must have distinct character keys.", call. = FALSE)
    }
    invisible(ids)
}

.raw_cluster_ids <- function(data, cluster) {
    column <- if (is.character(cluster) && length(cluster) == 1L &&
                  is.null(dim(cluster))) cluster else NULL
    if (!is.null(column) && !column %in% names(data)) {
        stop("cluster '", column, "' not found as column in data.", call. = FALSE)
    }
    ids <- if (is.null(column)) cluster else data[[column]]
    .validate_cluster_ids(ids, nrow(data))
    list(ids = ids, column = column)
}

.within_names <- function(fit, type) {
    if ("level" %in% names(lavaan::partable(fit))) {
        lavaan::lavNames(fit, type = type, level = 1L)
    } else {
        lavaan::lavNames(fit, type = type)
    }
}

.cluster_missing_policy <- function(reference, options, use_reference = FALSE) {
    ref_options <- lavaan::lavInspect(reference, "options")
    if (use_reference) options <- ref_options
    missing <- tolower(options$missing %||% "default")
    if (identical(missing, "default")) {
        # For the usual lavaan defaults, including categorical estimators, this
        # is listwise. Continuous ML/MLR with Mplus defaults instead uses ML.
        mplus_ml <- identical(tolower(options$mimic %||% "lavaan"), "mplus") &&
            tolower(options$estimator %||% "ml") %in% c("ml", "mlr") &&
            !length(.within_names(reference, "ov.ord"))
        missing <- if (mplus_ml) "ml" else "listwise"
    } else if (missing %in% c("fiml", "direct")) {
        missing <- "ml"
    } else if (missing %in% c("fiml.x", "direct.x")) {
        missing <- "ml.x"
    }
    fixed_x <- options$fixed.x
    if (!is.logical(fixed_x) || length(fixed_x) != 1L || is.na(fixed_x)) {
        fixed_x <- ref_options$fixed.x
    }
    list(
        missing = missing,
        fixed_exogenous = if (identical(missing, "ml") && isTRUE(fixed_x)) {
            .within_names(reference, "ov.x")
        } else character()
    )
}

.usable_cluster_rows <- function(data, policy, check_fixed_exogenous = TRUE) {
    if (identical(policy$missing, "listwise")) return(stats::complete.cases(data))
    keep <- rowSums(!is.na(data)) > 0L
    fixed_exogenous <- intersect(policy$fixed_exogenous, colnames(data))
    if (check_fixed_exogenous && length(fixed_exogenous)) {
        keep <- keep & stats::complete.cases(data[, fixed_exogenous, drop = FALSE])
    }
    keep
}

.collect_swain_issues <- function(rows) {
    vapply(rows, function(row) row$swain_issue %||% NA_character_, character(1))
}

.resolve_small_sample_correction <- function(correction, swain, legacy_supplied,
                                             selector_supplied) {
    .validate_logical_flag(swain, "swain_correction")
    if (!selector_supplied) return(if (swain) "swain" else "none")
    if (!is.character(correction) || length(correction) != 1L || is.na(correction) ||
        !is.null(dim(correction)) ||
        !correction %in% c("swain", "none", "yuan", "yuan2015", "yuan2005", "yuan2017")) {
        stop('`small_sample_correction` must be "swain", "none", "yuan", "yuan2015", "yuan2005", or "yuan2017".',
             call. = FALSE)
    }
    correction <- as.character(correction)[[1L]]
    if (legacy_supplied && swain != (correction == "swain")) {
        stop("Conflicting `swain_correction` and `small_sample_correction` settings.",
             call. = FALSE)
    }
    if (correction == "yuan") "yuan2015" else correction
}

.check_yuan2017_scope <- function(constraint) {
    if (constraint != "none") {
        stop('`small_sample_correction = "yuan2017"` requires independent configural fits ',
             '(`constraint = "none"`).',
             call. = FALSE)
    }
}

.reject_yuan2017_moments <- function() {
    stop('`small_sample_correction = "yuan2017"` requires raw observations, not covariance moments.',
         call. = FALSE)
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
#' @param yuan2005_requested Logical. If `TRUE`, collect the ordinary chi-square
#'   and its dependencies for Yuan 2005, even when not requested explicitly.
#' @param yuan2015_requested Logical. Whether to collect the ordinary test
#'   and resolve the active statistic family for Yuan, Tian, and Yanagihara (2015).
#' @param yuan2017_requested Logical. Whether to collect the base statistic
#'   for Yuan, Yang, and Jiang (2017).
#'
#' @return A list with:
#'   * `fit_measures`: The resolved fit measure names.
#'   * `swain_measures`: Explicitly requested derived names to check after
#'     postprocessing.
#'   * `yuan2005_measures`: Explicitly requested Yuan 2005-derived names.
#'   * `yuan2017_indices`: Explicitly requested local Yuan 2017 indices.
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
    fiml_sb_test = FALSE,
    yuan2005_requested = FALSE,
    yuan2015_requested = FALSE,
    yuan2017_requested = FALSE
) {
    for (opt in names(dots)) {
        lav_opts[[opt]] <- dots[[opt]]
    }
    is_scaled <- .is_scaled_estimator(lav_opts)

    request <- .prepare_fit_measure_request(fit_measures, fiml_sb_test, yuan2005_requested,
                                            yuan2015_requested, yuan2017_requested)
    fit_measures <- request$measures
    if (is.null(fit_measures)) {
        fit_measures <- .default_fit_measures(is_scaled)
    }
    if (yuan2005_requested || yuan2015_requested) fit_measures <- unique(c(fit_measures, "chisq"))
    if (yuan2015_requested && is_scaled &&
        any(c("c.yuan2015", "rmsea.robust") %in% c(request$yuan2015, fit_measures))) {
        fit_measures <- unique(c(fit_measures, "chisq.scaled"))
    }
    if (yuan2017_requested && !fiml_sb_test) {
        fit_measures <- unique(c(fit_measures, if (is_scaled) "chisq.scaled" else "chisq"))
    }
    if (!is.null(request$measures) || yuan2005_requested || yuan2015_requested ||
        yuan2017_requested) {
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
        swain_measures = request$swain,
        yuan2005_measures = request$yuan2005,
        yuan2015_measures = request$yuan2015,
        yuan2017_indices = request$yuan2017_indices %||% character(),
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
#' Applies the selected small-sample correction (if enabled) and the p-value
#' adjustment to the assembled results data frame.
#'
#' @param results Assembled results data frame from
#'   `.assemble_cluster_results()`.
#' @param swain_enabled Logical. If `TRUE`, apply the Swain correction.
#' @param chisq_family Named list with `chisq` and `df` element names, as
#'   returned by `.detect_chisq_family()`.
#' @param P Number of observed variables in the model.
#' @param adjust P-value adjustment method passed to [stats::p.adjust()].
#' @param n_minus Logical. If `TRUE`, corrections use `n_j - 1` as
#'   the effective sample size (for coherence with the Wishart likelihood's
#'   `(n_j - 1)`-based reference chi-square). Default `FALSE`.
#' @param swain_issue Optional character vector of reasons why the ordinary
#'   correction is unavailable in each row; `""` indicates a successful
#'   check and `NA` indicates no check.
#' @param configural_provenance Optional per-row fit provenance, supplied only
#'   for configural fits to verify eligibility for saturated zero contributions.
#' @param yuan2005_info Optional list of per-fit Yuan 2005 eligibility and dimension
#'   records. Supplying it selects Yuan 2005.
#' @param yuan2005_indices Requested experimental target-only Yuan 2005 index names.
#' @param yuan2015_info Optional verified per-fit records for the 2015 correction.
#' @param yuan2017_info Optional verified per-fit records for the 2017 correction.
#' @param yuan2017_indices Character vector of requested local Wishart Yuan 2017 indices.
#'
#' @return The processed results data frame.
#' @keywords internal
.post_process_cluster_results <- function(
    results,
    swain_enabled,
    chisq_family,
    P,
    adjust,
    n_minus = FALSE,
    swain_issue = NULL,
    configural_provenance = NULL,
    yuan2005_info = NULL,
    yuan2005_indices = character(),
    yuan2015_info = NULL,
    yuan2017_info = NULL,
    yuan2017_indices = character()
) {
    if (swain_enabled && !identical(chisq_family$family, "fiml.sb")) {
        issue <- swain_issue %||% rep("", nrow(results))
        eligible <- !is.na(issue) & !nzchar(issue)
        results <- .apply_swain_correction(
            results, chisq_family, P, n_minus = n_minus, eligible = eligible,
            configural_provenance = configural_provenance
        )
        ineligible <- which(!is.na(issue) & nzchar(issue))
        results$note[ineligible] <- .append_fit_note(results$note[ineligible],
                                                     issue[ineligible])
    } else if (!is.null(yuan2005_info)) {
        results <- .apply_public_yuan2005(results, yuan2005_info, n_minus, configural_provenance,
            sb_fiml = identical(chisq_family$family, "fiml.sb"),
            requested_indices = yuan2005_indices)
    } else if (!is.null(yuan2015_info)) {
        results <- .apply_yuan2015(results, yuan2015_info, chisq_family, P,
                                   n_minus, configural_provenance)
    } else if (!is.null(yuan2017_info)) {
        results <- .apply_yuan2017(results, yuan2017_info, yuan2017_indices, chisq_family)
    }

    # Adjustment may reorder columns; preserve correction metadata.
    keys <- c("swain_saturated", "yuan2005_saturated", "yuan2005_info", "yuan2015_records",
              "yuan2015_saturated", "yuan2017_records")
    metadata <- attributes(results)[intersect(keys, names(attributes(results)))]
    results <- .adjust_cluster_pvalues(results, adjust)
    for (key in names(metadata)) attr(results, key) <- metadata[[key]]
    if (!is.null(yuan2005_info)) attr(results, "yuan2005_correction") <- TRUE
    if (swain_enabled && !identical(chisq_family$family, "fiml.sb")) {
        if (!is.null(swain_issue)) {
            attr(results, "swain_issue") <- swain_issue
        }
    }
    results
}

.apply_yuan2017 <- function(results, records, requested_indices = character(),
                            chisq_family = .detect_chisq_family(names(results))) {
    fiml_sb <- identical(chisq_family$family, "fiml.sb")
    # Yuan 2017 is unavailable on unscaled non-FIML fits; keep its Wishart
    # output family and never validate a Wishart record against raw ML.
    verified_family <- fiml_sb || identical(chisq_family$chisq, "chisq.scaled")
    df <- if (verified_family && !is.null(chisq_family$df)) results[[chisq_family$df]]
    chisq <- if (verified_family) results[[chisq_family$chisq]]
    for (i in seq_along(records)) {
        record <- records[[i]]
        if (is.null(record)) record <- list(issue = "no verified cluster fit")
        if (!nzchar(record$issue) &&
            !(isTRUE(record$n == results$n_j[i]) &&
              isTRUE(record$df == df[i]) &&
              isTRUE(all.equal(record$base_statistic, chisq[i],
                               tolerance = 1e-8)))) {
            record <- list(issue = "the extracted statistic does not match the verified Satorra-Bentler test")
        }
        note <- if (nzchar(record$issue)) {
            paste("Yuan 2017 unavailable:", record$issue)
        } else {
            record$extrapolation
        }
        results$note[i] <- .append_fit_note(results$note[i], note)
        if (!nzchar(record$issue) && nzchar(record$baseline$issue %||% "")) {
            results$note[i] <- .append_fit_note(results$note[i],
                paste("Yuan 2017 CFI unavailable: independence baseline:", record$baseline$issue))
        }
        records[[i]] <- record
    }
    columns <- c(if (fiml_sb) .yuan2017_fiml_columns else .yuan2017_columns,
                 .yuan2017_index_columns[requested_indices])
    for (column in names(columns)) {
        field <- columns[[column]]
        results[[column]] <- vapply(records, function(record) {
            if (nzchar(record$issue)) NA_real_ else record[[field]] %||% NA_real_
        }, numeric(1))
    }
    attr(results, "yuan2017_records") <- stats::setNames(records, as.character(results$cluster))
    results
}
