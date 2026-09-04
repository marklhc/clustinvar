#' Filter Clusters by Admissibility and Fit Thresholds
#'
#' Keeps clusters from a [cluster_fit()] result that meet user-specified criteria,
#' including structural admissibility and optional fit-quality thresholds (RMSEA
#' or p-value). This is the recommended way to remove failed fits before downstream
#' analysis like pooling or likelihood ratio testing.
#'
#' Admissibility reflects structural validity — whether the cluster's model
#' converged, passed lavaan's post-fit checks (no Heywood cases or negative
#' variances), and produced the chi-square and degrees of freedom needed for
#' pooling. Poor model fit (e.g., very small p-values or high RMSEA) does not
#' affect admissibility; use `rmsea_cutoff` and `p_cutoff` to filter by fit
#' quality separately.
#'
#' @param x A `cluster_fit` object produced by [cluster_fit()].
#' @param admissible Logical. If `TRUE` (default), also require that clusters are
#'   structurally admissible (`admissible == TRUE`). Set to `FALSE` to skip the
#'   admissibility filter and only apply fit-quality thresholds. Defaults to
#'   `TRUE`.
#' @param rmsea_cutoff Numeric. If supplied, also require RMSEA at or below this
#'   threshold. Column priority: `rmsea.scaled.swain` > `rmsea.robust.swain` >
#'   `rmsea.swain` > `rmsea.scaled` > `rmsea.robust` > `rmsea` (first found is used).
#'   Defaults to `NULL` (no filter).
#' @param p_cutoff Numeric. If supplied, also require p-value at or above this
#'   threshold. Column priority: `pvalue.scaled.swain` > `pvalue.swain` >
#'   `pvalue.scaled` > `pvalue` (first found is used). Defaults to `NULL` (no filter).
#' @param verbose Logical. If `TRUE` (default), prints a brief summary of how
#'   many clusters were retained and dropped, broken down by reason.
#' @param ... Unused.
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
filter_clusters <- function(x, admissible = TRUE, rmsea_cutoff = NULL, p_cutoff = NULL, verbose = TRUE, ...) {
    if (!inherits(x, "cluster_fit")) {
        stop("'x' must be a 'cluster_fit' object produced by cluster_fit().")
    }

    n_original <- nrow(x)

    # Start with admissibility filter (only when requested)
    # Backward compat: treat missing 'admissible' column as all TRUE (older objects)
    keep_adm <- if (
        isTRUE(admissible) && "admissible" %in% names(x)
    ) {
        x[["admissible"]]
    } else {
        rep_len(TRUE, n_original)
    }

    # Optionally filter by RMSEA
    keep_rmsea <- rep_len(TRUE, n_original)
    rmsea_col <- NULL
    if (!is.null(rmsea_cutoff)) {
        # Prefer Swain-corrected RMSEA when available
        rmsea_cols <- c("rmsea.scaled.swain", "rmsea.robust.swain", "rmsea.swain", "rmsea.scaled", "rmsea.robust", "rmsea")
        rmsea_cols <- rmsea_cols[rmsea_cols %in% names(x)]

        if (length(rmsea_cols) == 0) {
            warning(
                "No RMSEA column found in 'x'. RMSEA cutoff will be ignored. ",
                "Request RMSEA via fit_measures in cluster_fit()."
            )
        } else {
            rmsea_col <- rmsea_cols[1]
            keep_rmsea <- !is.na(x[[rmsea_col]]) & x[[rmsea_col]] <= rmsea_cutoff
        }
    }

    # Optionally filter by p-value
    keep_p <- rep_len(TRUE, n_original)
    p_col <- NULL
    if (!is.null(p_cutoff)) {
        # Prefer Swain-corrected p-value when available
        p_cols <- c("pvalue.scaled.swain", "pvalue.swain", "pvalue.scaled", "pvalue")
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

    # Combine all filters
    keep <- keep_adm & keep_rmsea & keep_p

    n_retained <- sum(keep)
    n_dropped <- n_original - n_retained

    # Compute drop counts for verbose output
    n_inadmissible <- if (isTRUE(admissible)) sum(!keep_adm) else 0L
    n_rmsea_drop <- if (!is.null(rmsea_cutoff)) sum(keep_adm & !keep_rmsea) else 0L
    n_p_drop <- if (!is.null(p_cutoff)) sum(keep_adm & keep_rmsea & !keep_p) else 0L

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
            if (n_p_drop > 0) {
                cat(sprintf(
                    "  - %d dropped for p < %.4f (%s)\n",
                    n_p_drop, p_cutoff, p_col
                ))
            }
        }
    }

    # Subset and preserve class/attributes
    result <- x[keep, , drop = FALSE]
    rownames(result) <- NULL

    # Subset lavaan_fits attribute to match retained clusters
    lavaan_fits <- attr(result, "lavaan_fits")
    if (!is.null(lavaan_fits)) {
        retained_ids <- as.character(result$cluster)
        lavaan_fits <- lavaan_fits[intersect(names(lavaan_fits), retained_ids)]
        if (length(lavaan_fits) > 0) {
            attr(result, "lavaan_fits") <- lavaan_fits
        } else {
            attr(result, "lavaan_fits") <- NULL
        }
    }

    result
}
