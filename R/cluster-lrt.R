#' Cluster-Level Likelihood Ratio Tests
#'
#' Performs likelihood ratio tests (LRT) for each cluster, comparing two nested
#' models fitted via [cluster_fit()]. Both inputs must be `cluster_fit` objects
#' created with `return_lavaan = TRUE`.
#'
#' @param fit0 A `cluster_fit` object produced with `return_lavaan = TRUE`.
#'   Typically the more restricted (e.g., fewer factors) model.
#' @param fit1 A `cluster_fit` object produced with `return_lavaan = TRUE`.
#'   Typically the less restricted (e.g., more factors) model.
#' @param swain_correction Logical. If `TRUE` (default), applies Swain's (1975)
#'   small-sample correction to the difference chi-square. The correction factor
#'   is computed from the difference degrees of freedom (`df.diff`), the cluster
#'   sample size (`n_j`), and the number of observed variables (`P`):
#'   `chisq.diff.swain = chisq.diff * c_swain(df.diff, n_j, P)`.
#' @param adjust Character. Method for p-value adjustment across clusters,
#'   passed to [stats::p.adjust()]. Defaults to `"BH"` (Benjamini-Hochberg).
#'   Set to `NULL` to skip adjustment.
#'
#' @return A data frame with class `"cluster_lrt"` and one row per cluster,
#'   containing:
#'   \describe{
#'     \item{cluster}{Cluster identifier}
#'     \item{n_j}{Sample size in the cluster (taken from `fit0`)}
#'     \item{chisq.diff}{Chi-square difference between models}
#'     \item{df.diff}{Degrees of freedom difference}
#'     \item{pvalue}{P-value for the LRT}
#'     \item{note}{Diagnostics; empty string if no issues}
#'   }
#'   If `swain_correction = TRUE`, additional columns are appended:
#'   \describe{
#'     \item{chisq.diff.swain}{Swain-corrected chi-square difference}
#'     \item{pvalue.swain}{Swain-corrected p-value}
#'   }
#'   If `adjust` is not `NULL`, adjusted p-value columns (`pvalue.adj` and/or
#'   `pvalue.swain.adj`) are also added.
#'
#' @details The function automatically determines which model is more restricted
#'   by comparing the base degrees of freedom from each fit, so it is safe to
#'   call as either `cluster_lrt(fit_restricted, fit_unrestricted)` or
#'   `cluster_lrt(fit_unrestricted, fit_restricted)`. Only clusters with valid
#'   lavaan objects in both fits are included; clusters with failed fits appear
#'   with `NA` values and an appropriate note.
#' @importFrom stats median
#' @importFrom utils tail
#' 
#' @examples
#' library(lavaan)
#' data(Demo.twolevel)
#' demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
#'
#' efa_1 <- cluster_fit(
#'   demo_subset[, c("cluster", "y1", "y2", "y3", "y4", "y5", "y6")],
#'   cluster = "cluster",
#'   fit_function = lavaan::efa,
#'   fit_function_args = list(nfactors = 1),
#'   constraint = "none",
#'   return_lavaan = TRUE,
#'   warn = FALSE
#' )
#' efa_2 <- cluster_fit(
#'   demo_subset[, c("cluster", "y1", "y2", "y3", "y4", "y5", "y6")],
#'   cluster = "cluster",
#'   fit_function = lavaan::efa,
#'   fit_function_args = list(nfactors = 2),
#'   constraint = "none",
#'   return_lavaan = TRUE,
#'   warn = FALSE
#' )
#'
#' cluster_lrt(efa_1, efa_2)
#'
#' @export
cluster_lrt <- function(fit0, fit1, swain_correction = TRUE, adjust = "BH") {
    # Validate inputs
    if (!inherits(fit0, "cluster_fit")) {
        stop("`fit0` must be a cluster_fit object.")
    }
    if (!inherits(fit1, "cluster_fit")) {
        stop("`fit1` must be a cluster_fit object.")
    }

    # Both must have stored lavaan objects
    fits0 <- attr(fit0, "lavaan_fits")
    fits1 <- attr(fit1, "lavaan_fits")
    if (is.null(fits0)) {
        stop("`fit0` was not created with return_lavaan = TRUE.")
    }
    if (is.null(fits1)) {
        stop("`fit1` was not created with return_lavaan = TRUE.")
    }

    # Get cluster IDs from the data frames
    clusters0 <- fit0$cluster
    clusters1 <- fit1$cluster

    # Union of all clusters
    all_clusters <- sort(unique(c(clusters0, clusters1)))

    # Determine which model is more restricted by comparing base df values
    # Higher df = more restricted
    df_col0 <- .get_df_column(fit0)
    df_col1 <- .get_df_column(fit1)

    # Use median df to determine nesting order (robust to clusters with NA)
    median_df0 <- median(fit0[[df_col0]], na.rm = TRUE)
    median_df1 <- median(fit1[[df_col1]], na.rm = TRUE)

    if (is.na(median_df0) || is.na(median_df1)) {
        stop("Cannot determine nesting order: no valid degrees of freedom in one or both fits.")
    }

    # fit_restricted has higher df, fit_unrestricted has lower df
    if (median_df0 >= median_df1) {
        restricted_fits <- fits0
        unrestricted_fits <- fits1
        restricted_fit_obj <- fit0
        unrestricted_fit_obj <- fit1
    } else {
        restricted_fits <- fits1
        unrestricted_fits <- fits0
        restricted_fit_obj <- fit1
        unrestricted_fit_obj <- fit0
    }

    # Also get df columns for the ordered objects
    df_col_restricted <- .get_df_column(restricted_fit_obj)
    df_col_unrestricted <- .get_df_column(unrestricted_fit_obj)

    # Get P (number of observed variables) for Swain correction
    P0 <- attr(fit0, "P")
    P1 <- attr(fit1, "P")
    if (!identical(P0, P1)) {
        warning("Models have different numbers of observed variables. ",
                "Swain correction may not be appropriate.")
    }
    P <- P0 %||% P1

    # Get is_scaled attribute
    is_scaled0 <- attr(fit0, "is_scaled")
    is_scaled1 <- attr(fit1, "is_scaled")
    if (!identical(is_scaled0, is_scaled1)) {
        warning("Models use different estimators (one scaled, one unscaled). ",
                "Results may not be directly comparable.")
    }
    is_scaled <- is_scaled0 %||% FALSE

    # Build results
    results <- vector("list", length(all_clusters))
    for (i in seq_along(all_clusters)) {
        cl <- all_clusters[i]
        # Convert to character for safe name-based list indexing.
        # Cluster names in lavaan_fits are always character, but the data
        # frame's cluster column may be numeric.
        cl_chr <- as.character(cl)

        if (!(cl_chr %in% names(restricted_fits)) || !(cl_chr %in% names(unrestricted_fits))) {
            # Cluster only in one fit
            results[[i]] <- list(
                cluster = cl,
                n_j = NA_integer_,
                chisq.diff = NA_real_,
                df.diff = NA_integer_,
                pvalue = NA_real_,
                .df_r = NA_real_,
                .df_u = NA_real_,
                note = "Cluster not in both fits"
            )
            next
        }

        fit_r <- restricted_fits[[cl_chr]]
        fit_u <- unrestricted_fits[[cl_chr]]

        # Check if either fit is NULL or try-error
        if (is.null(fit_r) || is.null(fit_u) ||
            inherits(fit_r, "try-error") || inherits(fit_u, "try-error")) {
            results[[i]] <- list(
                cluster = cl,
                n_j = NA_integer_,
                chisq.diff = NA_real_,
                df.diff = NA_integer_,
                pvalue = NA_real_,
                .df_r = NA_real_,
                .df_u = NA_real_,
                note = "One or both per-cluster fits failed"
            )
            next
        }

        # Get sample size from unrestricted fit (larger model)
        n_j <- tryCatch(
            lavaan::lavInspect(fit_u, "nobs"),
            error = function(e) NA_integer_
        )

        # Get base df for Swain correction
        df_r <- .get_df_from_fit(restricted_fit_obj, cl)
        df_u <- .get_df_from_fit(unrestricted_fit_obj, cl)

        # Perform LRT using lavTestLRT (handles nested model comparison)
        lrt <- tryCatch(
            lavaan::lavTestLRT(fit_r, fit_u),
            error = function(e) NULL
        )

        if (is.null(lrt)) {
            results[[i]] <- list(
                cluster = cl,
                n_j = as.integer(n_j),
                chisq.diff = NA_real_,
                df.diff = NA_integer_,
                pvalue = NA_real_,
                .df_r = NA_real_,
                .df_u = NA_real_,
                note = "lavTestLRT failed"
            )
            next
        }

        # Extract results from lavTestLRT output (a table)
        # The last row contains the overall LRT result
        lrt_row <- tail(lrt, 1)

        chisq_diff <- as.numeric(lrt_row[["Chisq diff"]])
        df_diff <- as.integer(lrt_row[["Df diff"]])
        pval <- as.numeric(lrt_row[["Pr(>Chisq)"]])

        results[[i]] <- list(
            cluster = cl,
            n_j = as.integer(n_j),
            chisq.diff = chisq_diff,
            df.diff = df_diff,
            pvalue = pval,
            # Store raw df for Swain correction
            .df_r = df_r,
            .df_u = df_u,
            note = ""
        )
    }

    # Convert to data frame
    result_df <- do.call(rbind, lapply(results, function(x) as.data.frame(x, stringsAsFactors = FALSE)))
    result_df$cluster <- as.character(result_df$cluster)

    # Extract internal columns for Swain correction, then remove them
    swain_info <- result_df[, c(".df_r", ".df_u"), drop = FALSE]
    result_df[[".df_r"]] <- NULL
    result_df[[".df_u"]] <- NULL

    # Likelihood compatibility must hold regardless of Swain correction: an
    # LRT compares chi-squares from the two fits, which are only comparable
    # when both were computed on the same reference basis (Wishart N-1 vs
    # normal N). Treat a missing attribute as "normal" (pre-Wishart objects).
    likelihood0 <- attr(fit0, "likelihood") %||% "normal"
    likelihood1 <- attr(fit1, "likelihood") %||% "normal"
    if (!identical(likelihood0, likelihood1)) {
        stop(
            "Cannot compute LRT: fits use different likelihoods (",
            likelihood0, " vs ", likelihood1, "). ",
            "Re-fit both with the same likelihood option."
        )
    }
    n_minus <- identical(likelihood0, "wishart")

    # Apply Swain correction if requested
    if (isTRUE(swain_correction) && !is.null(P)) {
        result_df <- .apply_swain_to_lrt(result_df, swain_info, P, n_minus = n_minus)
    }

    # Apply p-value adjustment
    if (!is.null(adjust)) {
        result_df <- .adjust_cluster_pvalues(result_df, adjust)
    }

    # Create cluster_lrt class
    new_cluster_lrt(result_df, swain_correction = isTRUE(swain_correction), adjust = adjust)
}

#' Get the df column name from a cluster_fit object
#'
#' @param fit A `cluster_fit` object.
#' @return Character string of the base df column name (`"df"` or `"df.scaled"`).
#'   Returns `NA_character_` if not found.
#' @keywords internal
.get_df_column <- function(fit) {
    if ("df.scaled" %in% names(fit)) return("df.scaled")
    if ("df" %in% names(fit)) return("df")
    NA_character_
}

#' Get the df value for a specific cluster from a cluster_fit object
#'
#' @param fit A `cluster_fit` object.
#' @param cl Cluster identifier.
#' @return Numeric degrees of freedom, or `NA_real_` if not available.
#' @keywords internal
.get_df_from_fit <- function(fit, cl) {
    df_col <- .get_df_column(fit)
    if (is.na(df_col)) return(NA_real_)

    # Match on character to avoid type mismatch when cluster column is numeric.
    row_idx <- match(as.character(cl), as.character(fit$cluster))
    if (is.na(row_idx)) return(NA_real_)

    as.numeric(fit[[df_col]][row_idx])
}

#' Apply Swain correction to LRT results
#'
#' Computes `chisq.diff.swain = chisq.diff * c_swain(df.diff, n_j, P)` where
#' the Swain correction factor is derived from the difference degrees of freedom,
#' the cluster sample size, and the number of observed variables.
#'
#' @param result_df Data frame with LRT results.
#' @param swain_info Data frame with `.df_r` and `.df_u` columns.
#' @param P Number of observed variables.
#' @param n_minus Logical. If `TRUE`, use `n_j - 1` as the effective sample
#'   size (coherent with the Wishart likelihood).
#'
#' @return Data frame with added Swain-corrected difference columns.
#' @keywords internal
.apply_swain_to_lrt <- function(result_df, swain_info, P, n_minus = FALSE) {
    # Only correct rows where we have valid df and n_j
    valid <- !is.na(swain_info$.df_r) &
        !is.na(swain_info$.df_u) &
        !is.na(result_df$n_j) &
        swain_info$.df_r > 0 &
        swain_info$.df_u > 0

    # The difference test Swain correction uses the difference df:
    # chisq.diff.swain = chisq.diff * c_swain_diff
    # where c_swain_diff is computed from df.diff
    c_swain_diff <- .swain_correction_factor(
        result_df$df.diff,
        result_df$n_j,
        P,
        n_minus = n_minus
    )

    result_df$chisq.diff.swain <- NA_real_
    result_df$pvalue.swain <- NA_real_

    result_df$chisq.diff.swain[valid] <- result_df$chisq.diff[valid] * c_swain_diff[valid]
    result_df$pvalue.swain[valid] <- pchisq(
        result_df$chisq.diff.swain[valid],
        df = result_df$df.diff[valid],
        lower.tail = FALSE
    )

    result_df
}

#' Create a cluster_lrt object
#'
#' Wraps a data frame of per-cluster LRT results with metadata attributes.
#'
#' @param df Data frame with one row per cluster.
#' @param swain_correction Logical. Whether Swain correction was applied.
#' @param adjust Character. P-value adjustment method used.
#'
#' @return A `data.frame` with additional class `"cluster_lrt"` and metadata attributes.
#' @keywords internal
new_cluster_lrt <- function(df, swain_correction, adjust) {
    structure(
        df,
        class = c("cluster_lrt", "data.frame"),
        swain_correction = swain_correction,
        adjust = adjust
    )
}
