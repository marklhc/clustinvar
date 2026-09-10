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
#'   `check.gradient = FALSE`, `warn = FALSE` for speed. The `likelihood`
#'   option defaults to `"wishart"`, which makes lavaan report the
#'   `(n_j - 1)`-based chi-square (the correct reference distribution for a
#'   single cluster's covariance matrix); pass `likelihood = "normal"` (or
#'   any other lavaan likelihood) to opt out. With the Wishart likelihood,
#'   the Swain correction is applied coherently, using `n_j - 1` as the
#'   effective sample size.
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
#'   * `admissible`: Logical. `TRUE` if the cluster fit is structurally valid
#'     (converged, passed lavaan post-fit checks, has a valid scaling factor
#'     for robust fits, and produced non-missing chi-square/df when those
#'     measures are requested). See
#'     `vignette("cluster-fit-details", "clustinvar")` for details.
#'   * `admissibility_note`: Short character string explaining why the cluster is
#'     inadmissible, or empty if admissible.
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
#' For robust (MLR/Yuan-Bentler) references, each per-cluster fit is run as a
#' single-level ML model that inherits the reference's robust test, so the
#' Satorra-Bentler scaling factor (`chisq.scaling.factor`) is computed from the
#' ML fit rather than from a `lavaan::cfa(..., estimator = "MLR")` fit. As a
#' result, under `likelihood = "wishart"` the *robust* chi-square
#' (`chisq.scaled`) and its scaling factor are approximations (typically within
#' a few percent of a genuine `estimator = "MLR", likelihood = "wishart"` fit).
#' The *unscaled* `(n_j - 1)` chi-square (`chisq`) and all Swain-corrected
#' columns are exact, and are the recommended basis for Wishart-based omnibus
#' and per-cluster tests.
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

    # 3. Dynamic fit measures logic (shared with the .data.frame method)
    resolved <- .resolve_fit_measures(
        fit_measures = fit_measures,
        is_scaled = is_scaled,
        lav_opts = lav_opts,
        swain_correction = swain_correction,
        dots = list(...)
    )
    fit_measures <- resolved$fit_measures
    lav_opts <- resolved$lav_opts
    chisq_family <- resolved$chisq_family
    swain_enabled <- resolved$swain_enabled
    is_wishart <- resolved$is_wishart

    # 4. Prepare within-level parameter table according to constraint level
    partable_result <- .prepare_cluster_partable(x, constraint, vars, lv_names)
    pta_within <- partable_result$pta
    run_do_fit <- partable_result$run_do_fit
    int_idx <- partable_result$int_idx
    n_constrained <- partable_result$n_constrained

    # 5. Loop over clusters
    clusters <- unique(cluster_idx)
    n_clusters <- length(clusters)

    # Pre-split the row indices once so each cluster's subsetting is an O(1)
    # lookup instead of rescanning the full data (O(n*J) total). The grouping
    # factor is keyed on positions (1..n_clusters) via match(), so cluster IDs
    # need no string conversion. Row indices are split (not `data` itself,
    # which is a matrix that split() would flatten) and subset afterwards.
    # cluster.idx has no NAs and the same length as data (lavaan
    # drops/reindexes NA-cluster rows before storing it).
    cluster_rows <- split(
        seq_len(nrow(data)),
        factor(match(cluster_idx, clusters), levels = seq_len(n_clusters))
    )
    data_split <- lapply(
        cluster_rows,
        function(rows) data[rows, vars, drop = FALSE]
    )

    result_rows <- vector("list", n_clusters)

    lavaan_objects <- vector("list", n_clusters)
    names(lavaan_objects) <- as.character(clusters)

    for (i in seq_along(clusters)) {
        cl <- clusters[i]
        # NA cluster IDs (which current lavaan never stores in cluster.idx)
        # matched no rows in the original per-cluster scan
        # (which(cluster_idx == NA) is always empty).
        if (is.na(cl)) {
            data_j <- data[0L, vars, drop = FALSE]
        } else {
            data_j <- data_split[[i]]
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
            fit_function = lavaan::lavaan,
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

    # 6. Assemble per-cluster rows and apply post-processing
    #    (shared with the .data.frame method)
    results <- .assemble_cluster_results(result_rows, n_clusters, fit_measures)
    results <- .post_process_cluster_results(
        results = results,
        swain_enabled = swain_enabled,
        chisq_family = chisq_family,
        P = P,
        adjust = adjust,
        n_minus = is_wishart
    )

    # 7. Wrap in cluster_fit class with metadata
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
