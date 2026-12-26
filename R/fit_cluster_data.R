#' @rdname cluster_fit
#' @param cluster Name of the column in `x` identifying cluster membership, or
#'   a vector matching the rows of `x`. The column or vector must be
#'   one-dimensional and atomic (factors are supported; complex IDs are not).
#'   Distinct non-missing IDs must have
#'   distinct character keys. Empty keys and keys made entirely of ASCII
#'   spaces, tabs, carriage returns, or line feeds are rejected. Surrounding
#'   whitespace on otherwise valid keys is preserved for matching.
#' @param model Model specification string (e.g., lavaan syntax for CFA/SEM), a
#'   pre-fitted `lavaan` object to use as reference, or `NULL` to let the
#'   `fit_function` infer the model from data (supported by `lavaan::efa`).
#' @param fit_function The lavaan fitting function to call. Defaults to
#'   `lavaan::cfa`. Also accepts `lavaan::sem`, `lavaan::lavaan`, or
#'   `lavaan::efa` for exploratory factor analysis. A custom fitter that
#'   returns an ML fit must honor the likelihood resolved by `cluster_fit()`.
#' @param fit_function_args Named list of additional arguments passed to
#'   `fit_function` for each cluster fit (e.g., `nfactors` and `rotation` for
#'   `lavaan::efa`). Also used for the pooled reference fit. Arguments in `...`
#'   take precedence, including when they use a different spelling of the
#'   same lavaan option. Defaults to an empty list. To select SB-FIML, set
#'   `test = "fiml.sb"` once, in `...` or in `fit_function_args`. When selected
#'   in `...`, `fit_function_args` may also explicitly set `test = "standard"`,
#'   the test used by the underlying lavaan fits.
#' @details The data-frame method always fits clusters using observations in `x`,
#'   even when `model` is a reference fit from another dataset. Rows with missing
#'   cluster IDs are excluded with a warning; listwise deletion follows the
#'   resolved lavaan missing-data option.
#'   Clusters with no usable observations after missing-data handling have no
#'   result row and do not enter pooling. The `omitted_clusters` attribute
#'   records their IDs, and one warning lists them unless `warn = FALSE` is
#'   explicitly supplied. This includes whole clusters dropped for missing
#'   fixed exogenous variables under ordinary FIML (`missing = "ml"`); the
#'   `missing = "ml.x"` option does not apply that deletion.
#' @export
cluster_fit.data.frame <- function(
    x,
    cluster,
    model = NULL,
    fit_function = lavaan::cfa,
    fit_measures = NULL,
    constraint = c("none", "loadings", "intercepts", "lv.means",
                   "lv.variances", "residuals", "all"),
    swain_correction = TRUE,
    adjust = "BH",
    return_lavaan = FALSE,
    fit_function_args = list(),
    ...,
    small_sample_correction = "swain",
    cluster_partial = NULL
) {
    constraint <- match.arg(constraint)
    cluster_partial <- .normalize_cluster_partial(cluster_partial)
    .check_reference_partial_scope(cluster_partial, constraint)
    correction <- .resolve_small_sample_correction(small_sample_correction,
        swain_correction, !missing(swain_correction), !missing(small_sample_correction))
    yuan2005_requested <- identical(correction, "yuan2005")
    yuan2015_requested <- identical(correction, "yuan2015")
    yuan2017_requested <- identical(correction, "yuan2017")
    .validate_adjust(adjust)
    cluster_input <- .raw_cluster_ids(x, cluster)
    cluster_vec <- cluster_input$ids

    dots <- list(...)

    if (!is.function(fit_function)) {
        stop("fit_function must be a function.")
    }
    if (!is.list(fit_function_args) ||
        (length(fit_function_args) > 0L &&
         (is.null(names(fit_function_args)) || anyNA(names(fit_function_args)) ||
          any(names(fit_function_args) == "") ||
          anyDuplicated(names(fit_function_args))))) {
        stop("fit_function_args must be a list with unique, non-empty names.")
    }

    allowed_functions <- list(lavaan::cfa, lavaan::sem, lavaan::lavaan)
    is_allowed <- any(vapply(allowed_functions, function(f) identical(f, fit_function), logical(1)))

    if (constraint != "none" && !is_allowed) {
        stop(
            "constraint = '", constraint, "' is not supported for non-CFA/SEM fit functions ",
            "(e.g., lavaan::efa). Use constraint = 'none' with this fit_function."
        )
    }

    # Request a single fit rather than an efaList.
    if (identical(fit_function, lavaan::efa) && is.null(fit_function_args$output)) {
        fit_function_args$output <- "lavaan"
    }

    cluster_col_name <- cluster_input$column

    # Exclude cluster IDs from models that infer observed variables, such as EFA.
    fit_data <- if (!is.null(cluster_col_name)) {
        x[, setdiff(names(x), cluster_col_name), drop = FALSE]
    } else {
        x
    }

    if (anyNA(cluster_vec)) {
        warning("Rows with missing cluster IDs are excluded.")
        keep <- !is.na(cluster_vec)
        fit_data <- fit_data[keep, , drop = FALSE]
        cluster_vec <- cluster_vec[keep]
    }
    if (nrow(fit_data) == 0L) {
        stop("No observations with non-missing cluster IDs.")
    }

    dots <- .normalize_lavaan_args(dots, fit_function)
    fit_function_args <- .normalize_lavaan_args(fit_function_args, fit_function)
    fiml_sb_test <- .requests_fiml_sb(dots) || .requests_fiml_sb(fit_function_args)
    if (yuan2017_requested) .check_yuan2017_scope(constraint)
    explicit <- if (fiml_sb_test) {
        .fiml_sb_options(dots, constraint, fit_function_args)
    } else {
        utils::modifyList(fit_function_args, dots, keep.null = TRUE)
    }
    if (length(cluster_partial)) .check_reference_partial_bounds(explicit)
    .reject_unsupported_lavaan_scope(explicit, model, fitter = fit_function)
    .reject_cluster_weights(explicit)
    if (inherits(model, "lavaan")) {
        ref_fit <- model
    } else {
        fit_args <- list(data = fit_data)
        if (!is.null(model)) {
            fit_args$model <- model
        }
        fit_args <- utils::modifyList(fit_args, explicit, keep.null = TRUE)
        ref_fit <- .unwrap_efa_fit(do.call(fit_function, fit_args))

        if (!inherits(ref_fit, "lavaan")) {
            stop("fit_function did not return a lavaan object.")
        }
    }

    .reject_unsupported_lavaan_scope(fit = ref_fit)
    .reject_cluster_weights(fit = ref_fit)
    if (lavaan::lavInspect(ref_fit, "ngroups") != 1L) {
        stop("Multiple-group reference fits are not supported.")
    }
    vars <- .within_names(ref_fit, "ov")
    lv_names <- .within_names(ref_fit, "lv")
    P <- length(vars)
    if (!all(vars %in% names(fit_data))) {
        stop("Reference model variables missing from x: ",
             paste(setdiff(vars, names(fit_data)), collapse = ", "))
    }
    data <- fit_data[, vars, drop = FALSE]
    input_clusters <- unique(cluster_vec)
    input_groups <- match(cluster_vec, input_clusters)
    # Completeness describes the original modeled rows, before missing-data
    # handling (but after excluding observations without a cluster ID).
    input_complete <- stats::complete.cases(data)
    input_complete_by_cluster <-
        tabulate(input_groups[!input_complete], nbins = length(input_clusters)) == 0L

    lav_opts <- .clean_lavaan_options(ref_fit)
    if (length(cluster_partial)) {
        if (fiml_sb_test) stop("Reference `cluster_partial` does not support SB-FIML.", call. = FALSE)
        explicit <- .reference_partial_overrides(explicit, lav_opts)
    }

    resolved <- .resolve_fit_measures(
        fit_measures = fit_measures,
        lav_opts = lav_opts,
        swain_correction = identical(correction, "swain"),
        dots = explicit,
        fiml_sb_test = fiml_sb_test,
        yuan2005_requested = yuan2005_requested,
        yuan2015_requested = yuan2015_requested,
        yuan2017_requested = yuan2017_requested
    )
    fit_measures <- resolved$fit_measures
    lav_opts <- resolved$lav_opts
    if (length(cluster_partial)) .check_reference_partial_options(lav_opts, pending = TRUE)
    chisq_family <- resolved$chisq_family
    swain_enabled <- resolved$swain_enabled
    is_wishart <- resolved$is_wishart
    is_scaled <- resolved$is_scaled

    missing_policy <- .cluster_missing_policy(ref_fit, lav_opts,
                                               use_reference = !inherits(model, "lavaan"))
    usable <- if (identical(missing_policy$missing, "listwise")) {
        input_complete
    } else {
        .usable_cluster_rows(data, missing_policy)
    }
    omitted_clusters <- setdiff(as.character(input_clusters), as.character(cluster_vec[usable]))
    if (length(omitted_clusters) && !identical(explicit[["warn"]], FALSE)) {
        warning("Missing-data handling excluded all usable observations for cluster ID(s): ",
                paste(omitted_clusters, collapse = ", "), ".", call. = FALSE)
    }
    # Lavaan still handles partial fixed-exogenous deletion within surviving
    # clusters. Detect whole-cluster omissions without changing those refits.
    keep <- if (!length(missing_policy$fixed_exogenous)) usable else
        .usable_cluster_rows(data, missing_policy, check_fixed_exogenous = FALSE) &
            !as.character(cluster_vec) %in% omitted_clusters
    data <- data[keep, , drop = FALSE]
    cluster_vec <- cluster_vec[keep]
    if (nrow(data) == 0L) {
        stop("No observations remain after missing-data handling.")
    }

    n_constrained <- 0L
    reference_df_issue <- NULL
    if (constraint == "none" && !inherits(model, "lavaan")) {
        pta_within <- model
        run_do_fit <- TRUE
        int_idx <- integer(0)
    } else {
        partable_result <- .prepare_cluster_partable(ref_fit, constraint, vars, lv_names,
                                                    fiml_sb_test = fiml_sb_test,
                                                    cluster_partial = cluster_partial)
        pta_within <- partable_result$pta
        run_do_fit <- partable_result$run_do_fit
        int_idx <- partable_result$int_idx
        n_constrained <- partable_result$n_constrained
        reference_df_issue <- partable_result$reference_df_issue
    }

    unique_clusters <- unique(cluster_vec)
    unique_clusters <- if (is.raw(unique_clusters)) {
        unique_clusters[order(as.integer(unique_clusters))]
    } else sort(unique_clusters)
    n_clusters <- length(unique_clusters)
    complete_by_cluster <- input_complete_by_cluster[match(unique_clusters, input_clusters)]

    # Split row indices once to avoid rescanning the data for each cluster.
    cluster_rows <- split(seq_len(nrow(data)),
        factor(match(cluster_vec, unique_clusters), levels = seq_len(n_clusters)))

    result_rows <- vector("list", n_clusters)
    cluster_provenance <- vector("list", n_clusters)
    names(cluster_provenance) <- as.character(unique_clusters)
    cluster_components <- vector("list", n_clusters)
    names(cluster_components) <- as.character(unique_clusters)
    lavaan_objects <- vector("list", n_clusters)
    names(lavaan_objects) <- as.character(unique_clusters)

    for (i in seq_along(unique_clusters)) {
        cl <- unique_clusters[i]
        data_j <- data[cluster_rows[[i]], , drop = FALSE]
        n_j <- nrow(data_j)
        complete_data <- isTRUE(complete_by_cluster[[i]])

        cluster_result <- .fit_one_cluster(
            data_j = data_j,
            model_input = pta_within,
            lav_opts = lav_opts,
            run_do_fit = run_do_fit,
            int_idx = int_idx,
            is_scaled = is_scaled,
            fit_measures = fit_measures,
            P = P,
            fit_function = fit_function,
            chisq_family = chisq_family,
            is_wishart = is_wishart,
            complete_data = complete_data,
            check_swain = swain_enabled,
            verify_zero_df = constraint == "none" && (!is_scaled || yuan2005_requested),
            check_identification = constraint %in% c("intercepts", "lv.means") ||
                length(cluster_partial) > 0L,
            check_yuan2005 = yuan2005_requested && constraint == "none",
            check_yuan2015 = yuan2015_requested,
            check_yuan2017 = yuan2017_requested && fiml_sb_test,
            check_reference_partial = length(cluster_partial) > 0L
        )

        provenance <- cluster_result$provenance
        if (!is_allowed && identical(provenance$estimator.effective, "ML") &&
            !identical(provenance$likelihood, lav_opts$likelihood)) {
            stop("Likelihood mismatch for cluster '", cl, "': cluster_fit() uses ",
                 "'", lav_opts$likelihood, "' but fit_function returned an ML fit ",
                 "with likelihood = '", provenance$likelihood, "'. ",
                 "Set `likelihood` to the same value in both places.",
                 call. = FALSE)
        }

        row <- c(list(cluster = cl, n_j = cluster_result$n_j %||% n_j), as.list(cluster_result$fm))
        row$note <- cluster_result$note
        row$swain_issue <- cluster_result$swain_issue
        row$yuan2005_info <- cluster_result$yuan2005_info
        row$yuan2015_info <- cluster_result$yuan2015_info
        if (yuan2017_requested) {
            row$yuan2017_info <- .yuan2017_cluster_info(cluster_result$fit,
                cluster_result$admissible, resolved$yuan2017_indices,
                fiml_sb = fiml_sb_test, sb = cluster_result$sb)
        }
        row$admissible <- cluster_result$admissible
        row$admissibility_note <- cluster_result$admissibility_note
        result_rows[[i]] <- row
        cluster_provenance[[i]] <- cluster_result$provenance %||%
            list(estimator = NA_character_, estimator.effective = NA_character_,
                 test = NA_character_,
                 likelihood = if (is_wishart) "wishart" else "normal",
                  missing = NA_character_, categorical = NA_character_)
        cluster_components[[i]] <- cluster_result$test_components %||%
            list(component_status = "unavailable",
                 complete_data = complete_data)

        if (return_lavaan) {
            lavaan_objects[i] <- list(cluster_result$fit)
        }
    }

    results <- .assemble_cluster_results(result_rows, fit_measures)
    results <- .post_process_cluster_results(
        results = results,
        swain_enabled = swain_enabled,
        chisq_family = chisq_family,
        P = P,
        adjust = adjust,
        n_minus = is_wishart,
        swain_issue = if (swain_enabled) .collect_swain_issues(result_rows),
        configural_provenance = if (constraint == "none") cluster_provenance,
        yuan2005_info = if (yuan2005_requested) .collect_yuan2005_info(result_rows, constraint),
        yuan2005_indices = intersect(resolved$yuan2005_measures, .yuan2005_index_names),
        yuan2015_info = if (yuan2015_requested) lapply(result_rows, `[[`, "yuan2015_info"),
        yuan2017_info = if (yuan2017_requested) lapply(result_rows, `[[`, "yuan2017_info"),
        yuan2017_indices = resolved$yuan2017_indices
    )
    .report_unavailable_swain_measures(results, resolved$swain_measures)
    .report_unavailable_yuan2005_measures(results, resolved$yuan2005_measures)
    .report_unavailable_yuan2015_measures(results, resolved$yuan2015_measures)

    out <- new_cluster_fit(
        df = results,
        constraint = constraint,
        fit_measures = fit_measures,
        is_scaled = is_scaled,
        chisq_family = chisq_family,
        swain_correction = swain_enabled,
        adjust = adjust,
        P = P,
        n_constrained = n_constrained,
        lavaan_fits = if (return_lavaan) lavaan_objects else NULL,
        likelihood = lav_opts$likelihood,
        provenance = cluster_provenance,
        test_components = cluster_components
    )
    attr(out, "omitted_clusters") <- omitted_clusters
    attr(out, "reference_df_issue") <- reference_df_issue
    attr(out, "reference_source") <- if (inherits(model, "lavaan")) "external" else "input"
    if (length(cluster_partial)) attr(out, "cluster_partial") <- cluster_partial
    out
}
