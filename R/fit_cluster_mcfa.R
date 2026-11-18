#' Evaluate Cluster-Specific Fit with Optional Constraint Levels
#'
#' This function fits the same model separately within each cluster, applying
#' different constraint levels to evaluate measurement invariance across clusters.
#'
#' @param x A fitted `lavaan` object (typically from [lavaan::cfa()] with a
#'   `cluster` argument for multilevel CFA), or a `data.frame` when using the
#'   [cluster_fit.data.frame] method.
#' @param fit_measures Character vector of fit measures to extract. If `NULL`,
#'   defaults to unscaled measures (`chisq`, `df`, `pvalue`, `rmsea`) for standard
#'   estimators, or scaled measures (`chisq.scaled`, `df.scaled`, `pvalue.scaled`,
#'   `rmsea.scaled`, `chisq.scaling.factor`) for robust (MLR/Yuan-Bentler) estimators.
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
#'   option defaults to `"wishart"`, which uses the unbiased sample covariance
#'   and an `n_j - 1` chi-square multiplier for continuous ML models. Pass
#'   `likelihood = "normal"` to use the N-based convention. With Wishart,
#'   the Swain correction is applied coherently, using `n_j - 1` as the
#'   effective sample size.
#'
#' @return A data frame with class `"cluster_fit"` (inherits `"data.frame"`)
#'   with one row per cluster containing:
#'   * `cluster`: Cluster ID
#'   * `n_j`: Sample size in that cluster
#'   * Fit measure columns as requested, using lavaan's native (dot-style)
#'     naming, e.g. `chisq`, `df`, `pvalue`, `rmsea` for unscaled measures.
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
#'     for nonsaturated robust fits, and produced finite chi-square/df when those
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
#' When `fit_measures` includes baseline-relative indices (e.g., `cfi`, `tli`),
#' the per-cluster target chi-square/df and baseline chi-square/df statistics
#' are collected automatically from the same per-cluster fits (lavaan computes
#' the baseline model in the same fit when needed); no additional model refits
#' are triggered. For robust (scaled) estimators, the raw and scaled target
#' statistics, their scaling factor, and the baseline scaled statistics and
#' baseline scaling factor are collected as well. Requesting a baseline-relative
#' measure while disabling baseline fitting via `baseline = FALSE` is rejected
#' with an error, because lavaan would otherwise implicitly compute the
#' independence model during fit-measure extraction. These baseline columns
#' prepare pooled CFI/TLI computation in [pool_cluster_chisq()] (a later
#' stage); calling `pool_cluster_chisq(..., fit_indices = c('cfi', ...))`
#' without them currently errors with guidance on how to collect them.
#'
#' Per-cluster fitting provenance (the original estimator, robust test family,
#' likelihood convention, missing-data mode, and categorical status, taken from
#' the effective per-cluster fits including fallbacks) is stored as a
#' `"provenance"` attribute on the result. It is retained regardless of
#' `return_lavaan`, and a conservative eligibility guard
#' (`.robust_provenance_guard()`) is available for later stages to verify that
#' robust pooled indices combine statistics from compatible fits.
#'
#' * **Configural (`"none"`)**: Re-estimates the reference model structure,
#'   retaining its identification constraints, fixed covariance parameters,
#'   and labels. Observed intercepts are estimated locally.
#' * **Metric (`"loadings"`)**: Fixes loadings to MCFA estimates while freeing
#'   factor variances/covariances (necessary because the scale is fixed by the
#'   MCFA loadings).
#' * **Fixed latent variances (`"lv.variances"`)**: Fixes loadings and latent
#'   variances to MCFA estimates while freeing latent covariances and residual
#'   variances.
#' * **Fixed residuals (`"residuals"`)**: Fixes loadings and residual (unique)
#'   variances to MCFA estimates while freeing latent variances/covariances.
#' * **Implied fit (`"all"`)**: Does not re-fit; evaluates the model at the
#'   reference covariance parameters directly using `do.fit = FALSE`. These
#'   parameters are fixed for local degrees of freedom; observed intercepts
#'   are set to cluster-specific means when a mean structure is present.
#'
#' For robust estimators (e.g., MLR), the function automatically includes scaled
#' fit measures and their scaling factors so they can be pooled across clusters.
#'
#' Per-cluster fits inherit the reference estimator, robust test, and information
#' options. These settings can differ from a fresh lavaan call's defaults after
#' changing likelihood. Chi-square reference distributions and Swain corrections
#' are approximations; Wishart scaling does not make covariance-model tests exact
#' in finite samples. Swain correction is intended for continuous covariance
#' models; its application to robust tests is a heuristic extension.
#'
#' When robust RMSEA (`rmsea.robust`) is requested along with scaled measures,
#' a Swain-corrected *robust* RMSEA is computed using the per-cluster scaling
#' factor (`chisq.scaling.factor`) in place of `c_hat`. This is an
#' approximation for `satorra.bentler`/`yuan.bentler.mplus`-type robust tests;
#' it will not exactly reproduce lavaan's `rmsea.robust` for `scaled.shifted`
#' tests, which also apply a shift-parameter correction to `c_hat`.
#'
#' Multiple-group reference fits are not supported. For multilevel references,
#' only observed and latent variables in the within-level model are used.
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

    if (lavaan::lavInspect(x, "ngroups") != 1L) {
        stop("Multiple-group reference fits are not supported.")
    }
    data <- lavaan::lavInspect(x, "data")
    cluster_idx <- lavaan::lavInspect(x, "cluster.idx")
    vars <- .within_names(x, "ov")
    lv_names <- .within_names(x, "lv")
    P <- length(vars)

    lav_opts <- .clean_lavaan_options(x)

    resolved <- .resolve_fit_measures(
        fit_measures = fit_measures,
        lav_opts = lav_opts,
        swain_correction = swain_correction,
        dots = list(...)
    )
    fit_measures <- resolved$fit_measures
    lav_opts <- resolved$lav_opts
    chisq_family <- resolved$chisq_family
    swain_enabled <- resolved$swain_enabled
    is_wishart <- resolved$is_wishart
    is_scaled <- resolved$is_scaled

    partable_result <- .prepare_cluster_partable(x, constraint, vars, lv_names)
    pta_within <- partable_result$pta
    run_do_fit <- partable_result$run_do_fit
    int_idx <- partable_result$int_idx
    n_constrained <- partable_result$n_constrained

    cluster_positions <- unique(cluster_idx)
    clusters <- lavaan::lavInspect(x, "cluster.id")[cluster_positions]
    n_clusters <- length(clusters)
    original_n <- try(lavaan::lavInspect(x, "norig"), silent = TRUE)
    retained_n <- try(lavaan::lavInspect(x, "nobs"), silent = TRUE)
    counts_known <- !inherits(original_n, "try-error") &&
        !inherits(retained_n, "try-error") && is.numeric(original_n) &&
        is.numeric(retained_n) && length(original_n) > 0L && length(retained_n) > 0L &&
        all(is.finite(original_n)) && all(is.finite(retained_n))
    counts_match <- counts_known && sum(original_n) == sum(retained_n)
    complete_by_cluster <- stats::setNames(vapply(seq_along(clusters), function(i) {
        rows <- cluster_idx == cluster_positions[[i]]
        counts_match && !anyNA(data[rows, vars, drop = FALSE])
    }, logical(1)), as.character(clusters))

    # Split row indices once to avoid rescanning the data for each cluster.
    cluster_rows <- split(
        seq_len(nrow(data)),
        factor(match(cluster_idx, cluster_positions), levels = seq_len(n_clusters))
    )

    result_rows <- vector("list", n_clusters)
    cluster_provenance <- vector("list", n_clusters)
    names(cluster_provenance) <- as.character(clusters)
    cluster_components <- vector("list", n_clusters)
    names(cluster_components) <- as.character(clusters)

    lavaan_objects <- vector("list", n_clusters)
    names(lavaan_objects) <- as.character(clusters)

    for (i in seq_along(clusters)) {
        cl <- clusters[i]
        data_j <- data[cluster_rows[[i]], vars, drop = FALSE]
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
            chisq_family = chisq_family,
            is_wishart = is_wishart,
            complete_data = isTRUE(complete_by_cluster[[as.character(cl)]])
        )

        row <- c(list(cluster = cl, n_j = cluster_result$n_j %||% n_j), as.list(cluster_result$fm))
        row$note <- cluster_result$note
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
                 complete_data = isTRUE(complete_by_cluster[[as.character(cl)]]))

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
        n_minus = is_wishart
    )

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
        likelihood = lav_opts$likelihood,
        provenance = cluster_provenance,
        test_components = cluster_components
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
