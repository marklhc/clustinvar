#' @rdname cluster_fit
#' @param cluster Name of the column in `x` identifying cluster membership, or a
#'   vector (or factor) matching the rows of `x`.
#' @param model Model specification string (e.g., lavaan syntax for CFA/SEM), a
#'   pre-fitted `lavaan` object to use as reference, or `NULL` to let the
#'   `fit_function` infer the model from data (supported by `lavaan::efa`).
#' @param fit_function The lavaan fitting function to call. Defaults to
#'   `lavaan::cfa`. Also accepts `lavaan::sem`, `lavaan::lavaan`, or
#'   `lavaan::efa` for exploratory factor analysis.
#' @param fit_function_args Named list of additional arguments passed to
#'   `fit_function` for each cluster fit (e.g., `nfactors` and `rotation` for
#'   `lavaan::efa`). Defaults to an empty list.
#' @export
cluster_fit.data.frame <- function(
    x,
    cluster,
    model = NULL,
    fit_function = lavaan::cfa,
    fit_measures = NULL,
    constraint = c("none", "loadings", "lv.variances", "residuals", "all"),
    swain_correction = TRUE,
    adjust = "BH",
    return_lavaan = FALSE,
    fit_function_args = list(),
    ...
) {
    constraint <- match.arg(constraint)

    # 1. Resolve cluster to a vector of cluster indices
    if (is.character(cluster) && length(cluster) == 1) {
        if (!(cluster %in% names(x))) {
            stop("cluster '", cluster, "' not found as column in data.")
        }
        cluster_vec <- x[[cluster]]
    } else if (is.vector(cluster) || is.factor(cluster)) {
        if (length(cluster) != nrow(x)) {
            stop("cluster vector length (", length(cluster), ") does not match rows of x (", nrow(x), ").")
        }
        cluster_vec <- as.character(cluster)
    } else {
        stop("cluster must be a column name or a vector matching the rows of x.")
    }

    dots <- list(...)

    # 3. Check constraint compatibility with fit_function (before any fitting)
    allowed_functions <- list(lavaan::cfa, lavaan::sem, lavaan::lavaan)
    is_allowed <- any(vapply(allowed_functions, function(f) identical(f, fit_function), logical(1)))

    if (constraint %in% c("loadings", "lv.variances", "residuals", "all") && !is_allowed) {
        stop(
            "constraint = '", constraint, "' is not supported for non-CFA/SEM fit functions ",
            "(e.g., lavaan::efa). Use constraint = 'none' with this fit_function."
        )
    }

    # lavaan::efa() returns an "efaList" by default (one lavaan fit per
    # requested nfactors, plus loadings); request a plain lavaan object
    # directly so pooled and per-cluster fits don't need unwrapping.
    if (identical(fit_function, lavaan::efa) && is.null(fit_function_args$output)) {
        fit_function_args$output <- "lavaan"
    }

    # Resolve cluster column name (for stripping below)
    cluster_col_name <- if (is.character(cluster) && length(cluster) == 1) cluster else NULL

    # Strip the cluster column so fit functions that infer variables from data
    # (e.g., lavaan::efa) don't include it as an observed variable.
    fit_data <- if (!is.null(cluster_col_name)) {
        x[, setdiff(names(x), cluster_col_name), drop = FALSE]
    } else {
        x
    }

    # 2. Fit pooled reference model (unless model is already fitted)
    if (inherits(model, "lavaan")) {
        ref_fit <- model
    } else {
        # Conditionally include model arg to avoid issues when model = NULL
        # (e.g., lavaan::efa can work without explicit model specification)
        fit_args <- list(data = fit_data)
        if (!is.null(model)) {
            fit_args$model <- model
        }
        fit_args <- c(fit_args, fit_function_args, dots)
        ref_fit <- .unwrap_efa_fit(do.call(fit_function, fit_args))

        if (!inherits(ref_fit, "lavaan")) {
            stop("fit_function did not return a lavaan object.")
        }
    }

    # Extract variables and metadata from reference fit
    vars <- lavaan::lavNames(ref_fit, type = "ov")
    lv_names <- lavaan::lavNames(ref_fit, type = "lv")
    P <- length(vars)
    data <- lavaan::lavInspect(ref_fit, "data")[, vars, drop = FALSE]

    # Rows with missing values may have been dropped from the fitted data
    # (e.g., default listwise deletion). Realign cluster_vec to the retained
    # rows so cluster membership matches `data` row-for-row.
    case_idx <- try(lavaan::lavInspect(ref_fit, "case.idx"), silent = TRUE)
    if (
        !inherits(case_idx, "try-error") &&
            is.numeric(case_idx) &&
            length(case_idx) == nrow(data)
    ) {
        cluster_vec <- cluster_vec[case_idx]
    }

    # 4. Fit measures / options resolution (shared with .lavaan method)
    lav_opts <- .clean_lavaan_options(ref_fit)
    is_scaled <- .is_scaled_estimator(lav_opts)

    resolved <- .resolve_fit_measures(
        fit_measures = fit_measures,
        is_scaled = is_scaled,
        lav_opts = lav_opts,
        swain_correction = swain_correction,
        dots = dots
    )
    fit_measures <- resolved$fit_measures
    lav_opts <- resolved$lav_opts
    chisq_family <- resolved$chisq_family
    swain_enabled <- resolved$swain_enabled
    is_wishart <- resolved$is_wishart

    # 5. Build per-cluster model input
    n_constrained <- 0L
    if (constraint == "none") {
        # Use original model spec directly for every cluster
        pta_within <- model
        run_do_fit <- TRUE
        int_idx <- integer(0)
    } else {
        # Build modified partable from pooled reference fit
        partable_result <- .prepare_cluster_partable(ref_fit, constraint, vars, lv_names)
        pta_within <- partable_result$pta
        run_do_fit <- partable_result$run_do_fit
        int_idx <- partable_result$int_idx
        n_constrained <- partable_result$n_constrained
    }

    # 6. Loop over clusters calling the shared .fit_one_cluster()
    unique_clusters <- sort(unique(cluster_vec))
    n_clusters <- length(unique_clusters)

    # Pre-split the row indices once so each cluster's subsetting is an O(1)
    # lookup instead of rescanning the full data (O(n*J) total). The grouping
    # factor is keyed on positions (1..n_clusters) via match(), so cluster IDs
    # (numeric, character, or factor) need no string conversion. Row indices
    # are split (not `data` itself, which is a matrix that split() would
    # flatten) and subset afterwards. The split is only valid when
    # cluster_vec is aligned with the fitted data rows (see the case.idx
    # realignment above); otherwise fall back to per-cluster scanning.
    data_split <- if (length(cluster_vec) == nrow(data)) {
        cluster_rows <- split(
            seq_len(nrow(data)),
            factor(match(cluster_vec, unique_clusters),
                levels = seq_len(n_clusters))
        )
        lapply(cluster_rows, function(rows) data[rows, , drop = FALSE])
    } else {
        NULL
    }

    result_rows <- vector("list", n_clusters)
    lavaan_objects <- vector("list", n_clusters)
    names(lavaan_objects) <- as.character(unique_clusters)

    for (i in seq_along(unique_clusters)) {
        cl <- unique_clusters[i]
        if (is.na(cl)) {
            # NA cluster values never matched any rows
            # (which(cluster_vec == NA) is always empty), so the cluster is
            # empty and fails the small-cluster check.
            data_j <- data[0L, , drop = FALSE]
        } else if (!is.null(data_split)) {
            data_j <- data_split[[i]]
        } else {
            data_j <- data[which(cluster_vec == cl), , drop = FALSE]
        }
        n_j <- nrow(data_j)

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
            fit_function_args = fit_function_args,
            chisq_family = chisq_family
        )

        row <- c(list(cluster = cl, n_j = n_j), as.list(cluster_result$fm))
        row$note <- cluster_result$note
        row$admissible <- cluster_result$admissible
        row$admissibility_note <- cluster_result$admissibility_note
        result_rows[[i]] <- row

        if (return_lavaan) {
            lavaan_objects[[as.character(cl)]] <- cluster_result$fit
        }
    }

    # 7. Assemble per-cluster rows and apply post-processing
    #    (shared with the .lavaan method)
    results <- .assemble_cluster_results(result_rows, n_clusters, fit_measures)
    results <- .post_process_cluster_results(
        results = results,
        swain_enabled = swain_enabled,
        chisq_family = chisq_family,
        P = P,
        adjust = adjust,
        n_minus = is_wishart
    )

    # 8. Wrap in cluster_fit class with metadata
    new_cluster_fit(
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
        likelihood = lav_opts$likelihood
    )
}
