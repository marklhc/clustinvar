#' Filter Clusters by Admissibility and Fit Thresholds
#'
#' Keeps clusters from a [cluster_fit()] result that meet user-specified criteria,
#' including structural admissibility and optional fit-quality thresholds
#' (RMSEA or p-value), with optional selection by cluster ID. This is the
#' recommended way to remove failed fits before downstream analysis like
#' pooling or likelihood ratio testing.
#'
#' Admissibility reflects structural validity — whether the cluster's model
#' converged, passed lavaan's post-fit checks (no Heywood cases or negative
#' variances), and produced the chi-square and degrees of freedom needed for
#' pooling. Poor model fit (e.g., very small p-values or high RMSEA) does not
#' affect admissibility; use `rmsea_cutoff` and `p_cutoff` to filter by fit
#' quality separately.
#'
#' @param x A `cluster_fit` object produced by [cluster_fit()].
#' @param admissible A single non-missing logical value. If `TRUE` (default), also require that clusters are
#'   structurally admissible (`admissible == TRUE`). Set to `FALSE` to skip the
#'   admissibility filter and only apply fit-quality thresholds. Older objects
#'   without an `admissible` column skip the admissibility filter.
#' @param rmsea_cutoff `NULL` or a single finite real number. If supplied, also require RMSEA at or below this
#'   threshold. Yuan 2005 fits use `rmsea.yuan2005` (or
#'   `rmsea.sb.fiml.yuan2005` for custom SB-FIML), which
#'   must be present to apply the cutoff. Otherwise the column priority is
#'   `rmsea.sb.fiml.swain` > `rmsea.scaled.swain` >
#'   `rmsea.robust.swain` > `rmsea.swain` > `rmsea.sb.fiml` >
#'   `rmsea.scaled` > `rmsea.robust` > `rmsea` (first found is used).
#'   Available `.yuan2015` columns take precedence, in the same family order
#'   as `.swain` columns.
#'   Yuan 2017 local RMSEA columns are never used for filtering.
#'   Defaults to `NULL` (no filter).
#' @param p_cutoff `NULL` or a single finite real number. If supplied, also require p-value at or above this
#'   threshold. Yuan 2005 fits use `pvalue.yuan2005` (or
#'   `pvalue.sb.fiml.yuan2005` for custom SB-FIML), which
#'   must be present to apply the cutoff. Otherwise `pvalue.sb.fiml.yuan2017`
#'   takes precedence, followed by `.yuan2015` columns in the same family order
#'   as `.swain` columns, then `pvalue.scaled.yuan2017`. If none are present, use
#'   `pvalue.sb.fiml.swain` > `pvalue.scaled.swain` >
#'   `pvalue.swain` > `pvalue.sb.fiml` > `pvalue.scaled` > `pvalue`
#'   (first found is used). Missing values in the selected column are excluded without
#'   falling back to another column. Multiplicity-adjusted columns are not used
#'   for filtering, and existing adjustments are retained. Defaults to `NULL`
#'   (no filter).
#' @param verbose A single non-missing logical value. If `TRUE` (default), prints a brief summary of how
#'   many clusters were retained and dropped, broken down by reason.
#' @param clusters Optional character or numeric vector of cluster IDs to retain
#'   before applying admissibility or fit thresholds. IDs are matched exactly
#'   after character conversion; duplicates are ignored, and unknown IDs error.
#'   Supply this argument by name.
#' @param ... Unused, including extra positional arguments.
#'
#' @return A subsetted `cluster_fit` object preserving class and attributes. The
#'   number of rows will be reduced to only the retained clusters.
#'
#' @examples
#' \dontrun{
#' library(lavaan)
#' demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 10, ]
#' model <- '
#'   level: 1
#'     fw =~ y1 + y2 + y3 + y4
#'   level: 2
#'     y1 ~~ y2 + y3 + y4
#'     y2 ~~ y3 + y4
#'     y3 ~~ y4
#' '
#' fit <- cfa(model, data = demo_subset, cluster = "cluster")
#' config_res <- cluster_fit(fit, constraint = "none", warn = FALSE)
#'
#' # Keep only admissible clusters
#' valid_res <- filter_clusters(config_res)
#' # Select clusters 1, 3, and 5, then retain admissible ones
#' selected_res <- filter_clusters(config_res, clusters = c(1, 3, 5))
#'
#' # Skip admissibility filter, only apply fit thresholds
#' loose_res <- filter_clusters(
#'   config_res,
#'   admissible = FALSE,
#'   rmsea_cutoff = 0.15
#' )
#'
#' # Also drop clusters with RMSEA > 0.10 or p < 0.001
#' good_res <- filter_clusters(
#'   config_res,
#'   rmsea_cutoff = 0.10,
#'   p_cutoff = 0.001
#' )
#' }
#'
#' @export
filter_clusters <- function(x, admissible = TRUE, rmsea_cutoff = NULL, p_cutoff = NULL,
                            verbose = TRUE, ..., clusters = NULL) {
    if (!inherits(x, "cluster_fit")) {
        stop("'x' must be a 'cluster_fit' object produced by cluster_fit().")
    }
    .reject_unversioned_yuan_result(x)
    .validate_logical_flag(admissible, "admissible")
    .validate_logical_flag(verbose, "verbose")
    cutoffs <- list(rmsea_cutoff = rmsea_cutoff, p_cutoff = p_cutoff)
    for (arg in names(cutoffs)) {
        cutoff <- cutoffs[[arg]]
        if (!is.null(cutoff) && (!is.numeric(cutoff) || is.complex(cutoff) ||
            !is.null(dim(cutoff)) || length(cutoff) != 1L || !is.finite(cutoff))) {
            stop("`", arg, "` must be NULL or a single finite real number.",
                 call. = FALSE)
        }
    }

    x <- .select_cluster_rows(x, clusters)
    n_original <- nrow(x)
    use_yuan2005 <- isTRUE(attr(x, "yuan2005_correction", exact = TRUE)) &&
        !isTRUE(attr(x, "swain_correction", exact = TRUE))
    yuan2005_suffix <- if (.has_fiml_sb(x)) ".sb.fiml.yuan2005" else ".yuan2005"
    if (use_yuan2005) {
        needed <- c(if (!is.null(rmsea_cutoff)) paste0("rmsea", yuan2005_suffix),
                    if (!is.null(p_cutoff)) paste0("pvalue", yuan2005_suffix))
        missing_cols <- setdiff(needed, names(x))
        if (length(missing_cols)) {
            stop("Yuan 2005 fit cutoffs require the corresponding corrected column(s): ",
                 paste(missing_cols, collapse = ", "), ".", call. = FALSE)
        }
    }

    # Older objects may not contain admissibility diagnostics.
    keep_adm <- if (
        isTRUE(admissible) && "admissible" %in% names(x)
    ) {
        !is.na(x[["admissible"]]) & x[["admissible"]]
    } else {
        rep_len(TRUE, n_original)
    }

    keep_rmsea <- rep_len(TRUE, n_original)
    rmsea_col <- NULL
    if (!is.null(rmsea_cutoff)) {
        rmsea_cols <- c("rmsea.sb.fiml.yuan2015", "rmsea.scaled.yuan2015",
                        "rmsea.robust.yuan2015", "rmsea.yuan2015",
                        "rmsea.sb.fiml.swain", "rmsea.scaled.swain", "rmsea.robust.swain",
                        "rmsea.swain", "rmsea.sb.fiml", "rmsea.scaled", "rmsea.robust", "rmsea")
        if (use_yuan2005) rmsea_cols <- paste0("rmsea", yuan2005_suffix)
        rmsea_cols <- rmsea_cols[rmsea_cols %in% names(x)]

        if (length(rmsea_cols) == 0) {
            local_rmsea <- any(c("rmsea.scaled.yuan2017", "rmsea.robust.yuan2017") %in% names(x))
            warning(if (local_rmsea) {
                "Yuan 2017 local RMSEA columns are ignored by design for filtering. "
            } else "No RMSEA column found in 'x'. ",
                "RMSEA cutoff will be ignored. Request RMSEA via fit_measures in cluster_fit().")
        } else {
            rmsea_col <- rmsea_cols[1]
            keep_rmsea <- !is.na(x[[rmsea_col]]) & x[[rmsea_col]] <= rmsea_cutoff
        }
    }

    keep_p <- rep_len(TRUE, n_original)
    p_col <- NULL
    if (!is.null(p_cutoff)) {
        p_cols <- c("pvalue.sb.fiml.yuan2017", "pvalue.sb.fiml.yuan2015",
                    "pvalue.scaled.yuan2015", "pvalue.yuan2015",
                    "pvalue.scaled.yuan2017",
                    "pvalue.sb.fiml.swain", "pvalue.scaled.swain", "pvalue.swain",
                    "pvalue.sb.fiml", "pvalue.scaled", "pvalue")
        if (use_yuan2005) p_cols <- paste0("pvalue", yuan2005_suffix)
        p_cols <- p_cols[p_cols %in% names(x)]

        if (length(p_cols) == 0) {
            warning(
                "No p-value column found in 'x'. P-value cutoff will be ignored. ",
                "Request chi-square/df via fit_measures in cluster_fit()."
            )
        } else {
            p_col <- p_cols[1]
            keep_p <- !is.na(x[[p_col]]) & x[[p_col]] >= p_cutoff
        }
    }

    keep <- keep_adm & keep_rmsea & keep_p

    n_retained <- sum(keep)
    n_dropped <- n_original - n_retained

    n_inadmissible <- if (isTRUE(admissible)) sum(!keep_adm) else 0L
    n_rmsea_drop <- if (!is.null(rmsea_cutoff)) sum(keep_adm & !keep_rmsea) else 0L

    if (verbose) {
        cat(sprintf(
            "filter_clusters: %d of %d clusters retained\n",
            n_retained, n_original
        ))
        if (n_dropped > 0) {
            if (isTRUE(admissible) && n_inadmissible > 0) {
                cat(sprintf("  - %d dropped for inadmissibility\n", n_inadmissible))
            }
            if (n_rmsea_drop > 0) {
                cat(sprintf(
                    "  - %d dropped for RMSEA > %.3f (%s)\n",
                    n_rmsea_drop, rmsea_cutoff, rmsea_col
                ))
            }
            if (!is.null(p_col)) {
                p_dropped <- keep_adm & keep_rmsea & !keep_p
                p_missing <- is.na(x[[p_col]])
                n_below <- sum(p_dropped & !p_missing)
                n_missing <- sum(p_dropped & p_missing)
                if (n_below > 0) {
                    cat(sprintf(
                        "  - %d dropped for p < %.4f (%s)\n",
                        n_below, p_cutoff, p_col
                    ))
                }
                if (n_missing > 0) {
                    cat(sprintf("  - %d dropped for missing p-values (%s)\n",
                                n_missing, p_col))
                }
            }
        }
    }

    result <- x[keep, , drop = FALSE]
    rownames(result) <- NULL

    result
}
