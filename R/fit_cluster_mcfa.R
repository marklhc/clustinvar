#' Evaluate Cluster-Specific Fit with Optional Constraint Levels
#'
#' This function fits the same model separately within each cluster, applying
#' different constraint levels to evaluate measurement invariance across clusters.
#'
#' @param x A fitted `lavaan` object (typically from [lavaan::cfa()] with a
#'   `cluster` argument for multilevel CFA), or a `data.frame` when using the
#'   [cluster_fit.data.frame] method.
#' @param fit_measures Character vector of fit measures to extract. If `NULL`,
#'   defaults to unscaled measures (`chisq`, `df`, `pvalue`) for standard
#'   estimators, or scaled measures (`chisq.scaled`, `df.scaled`, `pvalue.scaled`,
#'   `chisq.scaling.factor`) for robust (MLR/Yuan-Bentler) estimators.
#' @param constraint One of `"none"` (configural invariance: no constraints),
#'   `"loadings"` (metric invariance: loadings fixed to MCFA estimates),
#'   `"lv.variances"` (loadings and latent variances fixed, covariances free),
#'   `"residuals"` (loadings and residual variances fixed, latent covariances free),
#'   or `"all"` (implied MCFA fit: use ML estimates directly without re-fitting).
#' @param swain_correction Logical. If `TRUE` (default), applies Swain's (1975)
#'   small-sample correction to chi-square statistics for each cluster and
#'   adds the corrected values as new columns, alongside the always-present
#'   uncorrected statistics. For unscaled fit measures this adds `chisq.swain`,
#'   `pvalue.swain`, and `c.swain`; for scaled fit measures it adds
#'   `chisq.scaled.swain`, `pvalue.scaled.swain`, and `c.swain`. If RMSEA
#'   (`rmsea`/`rmsea.scaled`) or robust RMSEA (`rmsea.robust`) is requested,
#'   Swain-corrected versions (`rmsea.swain`, `rmsea.scaled.swain`,
#'   `rmsea.robust.swain`) are added too. The base columns (`chisq`,
#'   `chisq.scaled`, etc.) are never overwritten. If `FALSE`, no correction
#'   columns are added.
#' @param adjust P-value adjustment method passed to [stats::p.adjust()].
#'   Default is `"BH"` (Benjamini-Hochberg). Set to `"none"` or `NULL` to skip
#'   adjustment. When applied, adjusted p-values are added as new columns with
#'   an `.adj` suffix alongside the original p-value columns.
#' @param return_lavaan Logical. If `TRUE`, stores the per-cluster fitted lavaan
#'   objects as a `"lavaan_fits"` attribute on the result. Access via
#'   [cluster_lavaan_fits()] or `attr(x, "lavaan_fits")`. Default is `FALSE`.
#' @param ... Additional arguments passed to [lavaan::lavaan()], e.g.
#'   `check.gradient = FALSE`, `warn = FALSE` for speed.
#'
#' @return A data frame with class `"cluster_fit"` (inherits `"data.frame"`)
#'   with one row per cluster containing:
#'   * `cluster`: Cluster ID
#'   * `n_j`: Sample size in that cluster
#'   * Fit measure columns as requested, using lavaan's native (dot-style)
#'     naming, e.g. `chisq`, `df`, `pvalue`, `rmsea` for unscaled measures, or
#'   * When `swain_correction = TRUE`, additional `chisq.swain` /
#'     `chisq.scaled.swain`, `pvalue.swain` / `pvalue.scaled.swain`,
#'     `rmsea.swain` / `rmsea.scaled.swain` / `rmsea.robust.swain` (as
#'     applicable), and `c.swain` columns. When `df <= 0` (saturated cluster
#'     model), the Swain correction is not applied and `c.swain = NA` for
#'     that row.
#'   * When `adjust` is not `"none"` or `NULL`, adjusted p-value columns with
#'     an `.adj` suffix (e.g., `pvalue.adj`, `pvalue.scaled.swain.adj`).
#'   * `note`: Any warnings (e.g., `"n_j <= P"`, `"Fit failed"`)
#'
#' @details
#' The function extracts the within-level parameter table from the MCFA model,
#' applies the requested constraint level, and then fits the local model to each
#' cluster separately.
#'
#' * **Configural (`"none"`)**: Strips all estimates and frees all parameters.
#' * **Metric (`"loadings"`)**: Fixes loadings to MCFA estimates while freeing
#'   factor variances/covariances (necessary because the scale is fixed by the
#'   MCFA loadings).
#' * **Fixed latent variances (`"lv.variances"`)**: Fixes loadings and latent
#'   variances to MCFA estimates while freeing latent covariances and residual
#'   variances.
#' * **Fixed residuals (`"residuals"`)**: Fixes loadings and residual (unique)
#'   variances to MCFA estimates while freeing latent variances/covariances.
#' * **Implied fit (`"all"`)**: Does not re-fit; evaluates the model at the
#'   MCFA estimates directly using `do.fit = FALSE`.
#'
#' For robust estimators (e.g., MLR), the function automatically includes scaled
#' fit measures and their scaling factors so they can be pooled across clusters.
#'
#' When robust RMSEA (`rmsea.robust`) is requested along with scaled measures,
#' a Swain-corrected *robust* RMSEA is computed using the per-cluster scaling
#' factor (`chisq.scaling.factor`) in place of `c_hat`. This is an
#' approximation for `satorra.bentler`/`yuan.bentler.mplus`-type robust tests;
#' it will not exactly reproduce lavaan's `rmsea.robust` for `scaled.shifted`
#' tests, which also apply a shift-parameter correction to `c_hat`.
#'
#' @examples
#' library(lavaan)
#' demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
#' # Fit a random-intercepts MCFA model
#' model <- '
#'   level: 1
#'     fw =~ y1 + y2 + y3 + y4
#'   level: 2
#'     y1 ~~ y2 + y3 + y4
#'     y2 ~~ y3 + y4
#'     y3 ~~ y4
#' '
#' fit <- lavaan::cfa(
#'   model,
#'   data = demo_subset,
#'   cluster = "cluster"
#'   # missing = "fiml"
#' )
#'
#' # Configural invariance (no constraints)
#' config_results <- cluster_fit(
#'   fit,
#'   constraint = "none",
#'   check.gradient = FALSE,
#'   warn = FALSE
#' )
#' 
#' # Metric invariance (loadings fixed to MCFA estimates)
#' metric_results <- cluster_fit(
#'   fit,
#'   constraint = "loadings",
#'   check.gradient = FALSE,
#'   warn = FALSE
#' )
#'
#' @export
cluster_fit <- function(x, ...) UseMethod("cluster_fit")

#' @rdname cluster_fit
#' @export
cluster_fit.lavaan <- function(
    x,
    fit_measures = NULL,
    constraint = c("none", "loadings", "lv.variances", "residuals", "all"),
    swain_correction = TRUE,
    adjust = "BH",
    return_lavaan = FALSE,
    ...
) {
    constraint <- match.arg(constraint)

    # 1. Extract data, cluster info, and variables
    data <- lavaan::lavInspect(x, "data")
    cluster_idx <- lavaan::lavInspect(x, "cluster.idx")
    vars <- lavaan::lavNames(x, type = "ov")
    lv_names <- lavaan::lavNames(x, type = "lv")
    P <- length(vars)

    # 2. Inherit and clean lavaan options
    lav_opts <- .clean_lavaan_options(x)
    is_scaled <- .is_scaled_estimator(lav_opts)

    # 3. Dynamic fit measures logic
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

    # Build fast-fit options, then let user-supplied ... override them
    fast_opts <- .fast_lavaan_options(fit_measures)
    for (opt in names(fast_opts)) {
        lav_opts[[opt]] <- fast_opts[[opt]]
    }
    dots <- list(...)
    for (opt in names(dots)) {
        lav_opts[[opt]] <- dots[[opt]]
    }

    # 4. Prepare within-level parameter table according to constraint level
    partable_result <- .prepare_cluster_partable(x, constraint, vars, lv_names)
    pta_within <- partable_result$pta
    run_do_fit <- partable_result$run_do_fit
    int_idx <- partable_result$int_idx
    n_constrained <- partable_result$n_constrained

    # 5. Loop over clusters
    clusters <- unique(cluster_idx)
    n_clusters <- length(clusters)

    result_rows <- vector("list", n_clusters)

    lavaan_objects <- vector("list", n_clusters)
    names(lavaan_objects) <- as.character(clusters)

    for (i in seq_along(clusters)) {
        cl <- clusters[i]
        data_j <- data[which(cluster_idx == cl), vars, drop = FALSE]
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
            fit_function = lavaan::lavaan
        )

        row <- c(list(cluster = cl, n_j = n_j), as.list(cluster_result$fm))
        row$note <- cluster_result$note
        result_rows[[i]] <- row

        if (return_lavaan) {
            lavaan_objects[[as.character(cl)]] <- cluster_result$fit
        }
    }

    # Combine per-cluster rows into a single data frame, preserving column
    # order and filling missing fit measures with NA where a cluster's fit
    # failed.
    all_cols <- c("cluster", "n_j", fit_measures, "note")
    results <- as.data.frame(matrix(
        NA,
        nrow = n_clusters,
        ncol = length(all_cols),
        dimnames = list(NULL, all_cols)
    ))
    results$note <- ""

    for (i in seq_len(n_clusters)) {
        row <- result_rows[[i]]
        for (col in names(row)) {
            results[i, col] <- row[[col]]
        }
    }

    # 6. Apply Swain correction (vectorized across clusters)
    if (swain_enabled) {
        results <- .apply_swain_correction(results, chisq_family, P)
    }

    # 7. Apply p-value adjustment (handles column ordering internally)
    results <- .adjust_cluster_pvalues(results, adjust)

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
        lavaan_fits = if (return_lavaan) lavaan_objects else NULL
    )
}

#' @export
cluster_fit.default <- function(x, ...) {
    stop(
        "No 'cluster_fit' method for input of class '",
        paste(class(x), collapse = ", "),
        "'. Supported inputs: a fitted lavaan object (two-level MCFA fit), ",
        "or a data.frame (with 'cluster', 'model', and optionally ",
        "'fit_function' arguments)."
    )
}
