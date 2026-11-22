#' Detect if a fit uses a scaled/robust estimator
#'
#' Checks the lavaan options for any robust test specification.
#'
#' @param lav_opts A list of lavaan options (from `.clean_lavaan_options()` or similar).
#' @return Logical. `TRUE` if a robust (scaled) estimator is detected.
#' @keywords internal
.is_scaled_estimator <- function(lav_opts) {
    robust_tests <- c(
        "yuan.bentler",
        "yuan.bentler.mplus",
        "satorra.bentler",
        "mean.var.adjusted",
        "scaled.shifted"
    )
    any(robust_tests %in% lav_opts$test) ||
        any(lav_opts$estimator %in% c("MLM", "MLMV", "MLMVS", "MLR",
                                    "WLSM", "WLSMV", "ULSM", "ULSMV"))
}

#' Format a single column for cluster_fit printing
#'
#' Uses [format.pval()] for p-value columns (so very small values display as
#' `"< 0.001"` rather than expanding to many decimal places), and [format()]
#' with significant digits for all other numeric columns.
#'
#' @param col A numeric vector.
#' @param colname Column name (character).
#' @param digits Number of significant digits.
#'
#' @return A character vector suitable for printing.
#'
#' @keywords internal
.format_cluster_fit_column <- function(col, colname, digits) {
    if (grepl("pvalue|^p\\.value$", colname)) {
        format.pval(col, digits = digits, eps = 10^-digits)
    } else {
        format(col, digits = digits, scientific = FALSE)
    }
}

#' Create a cluster_fit object
#'
#' Wraps a data frame of per-cluster fit results with metadata attributes
#' for printing and summary methods.
#'
#' @param df Data frame with one row per cluster.
#' @param constraint Character. Constraint level used (`"none"`, `"loadings"`,
#'   `"lv.variances"`, `"residuals"`, or `"all"`).
#' @param fit_measures Character vector of fit measure names.
#' @param is_scaled Logical. Whether scaled (robust) fit measures are included.
#' @param chisq_family Named list with `chisq` and `df` column names.
#' @param swain_correction Logical. Whether Swain correction was applied.
#' @param adjust Character. P-value adjustment method used.
#' @param P Integer. Number of observed variables.
#' @param n_constrained Integer. Number of pooled parameters estimated once
#'   in the reference fit and reused across clusters (used for pooled df
#'   adjustment). Defaults to `0` for backward compatibility.
#' @param lavaan_fits Optional. Named list of per-cluster fitted lavaan objects
#'   (when `return_lavaan = TRUE`). Stored as an attribute if non-`NULL`.
#' @param call Optional. Call to capture for diagnostics.
#' @param likelihood Optional. The lavaan `likelihood` option used for the
#'   per-cluster fits (e.g., `"wishart"` or `"normal"`). Stored as an
#'   attribute if non-`NULL`.
#' @param provenance Optional. Named list (one element per cluster) of fitting
#'   provenance lists (estimator, robust test, likelihood, missing mode,
#'   categorical status) captured from the effective per-cluster fits. Stored
#'   as an attribute if non-`NULL`.
#' @param robust_test Optional. Named list (one element per cluster) of robust
#'   test information (test family, statistic, df, p-value, scaling factor, and
#'   shift parameter) read from lavaan's effective tests. Stored as an attribute
#'   if non-`NULL`.
#' @param test_components Optional named list of unrounded robust test moments.
#'
#' @return A `data.frame` with additional class `"cluster_fit"` and metadata attributes.
#'
#' @keywords internal
new_cluster_fit <- function(df, constraint, fit_measures, is_scaled, chisq_family,
                            swain_correction, adjust, P, n_constrained = 0L,
                            lavaan_fits = NULL, call = NULL, likelihood = NULL,
                            provenance = NULL, robust_test = NULL,
                            test_components = NULL) {
    df <- structure(
        df,
        class = c("cluster_fit", "data.frame"),
        constraint = constraint,
        fit_measures = fit_measures,
        is_scaled = is_scaled,
        chisq_family = chisq_family,
        swain_correction = swain_correction,
        adjust = adjust,
        P = P,
        n_constrained = n_constrained
    )
    if (!is.null(lavaan_fits)) {
        attr(df, "lavaan_fits") <- lavaan_fits
    }
    if (!is.null(call)) {
        attr(df, "call") <- call
    }
    if (!is.null(likelihood)) {
        attr(df, "likelihood") <- likelihood
    }
    if (!is.null(provenance)) {
        attr(df, "provenance") <- provenance
    }
    if (!is.null(robust_test)) {
        attr(df, "robust_test") <- robust_test
    }
    if (!is.null(test_components)) {
        attr(df, "test_components") <- test_components
    }
    df
}

# Shared selection rules for input clusters and fitted rows. Keep the
# input order, not the order of the requested IDs.
.cluster_selection <- function(ids, clusters) {
    if (is.null(clusters)) return(rep(TRUE, length(ids)))
    if (!(is.character(clusters) || is.numeric(clusters)) ||
        !is.null(dim(clusters)) ||
        anyNA(clusters) || (is.numeric(clusters) && any(!is.finite(clusters))) ||
        (is.character(clusters) && any(!nzchar(trimws(clusters))))) {
        stop("`clusters` must be NULL or a character/numeric vector of cluster IDs.",
             call. = FALSE)
    }
    ids <- as.character(ids)
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
        stop("Cluster selection requires unique, non-missing cluster IDs in the input.",
             call. = FALSE)
    }
    requested <- unique(as.character(clusters))
    unknown <- setdiff(requested, ids)
    if (length(unknown)) {
        stop("Unknown cluster ID(s): ", paste(unknown, collapse = ", "), call. = FALSE)
    }
    ids %in% requested
}

# Select cluster rows while keeping cluster-keyed metadata aligned.
.select_cluster_rows <- function(x, clusters = NULL) {
    if (is.null(clusters)) return(x)
    if (!"cluster" %in% names(x)) {
        stop("Cannot select clusters: input has no 'cluster' column.", call. = FALSE)
    }
    ids <- as.character(x$cluster)
    keep <- .cluster_selection(ids, clusters)
    out <- x[keep, , drop = FALSE]
    rownames(out) <- NULL

    for (attribute in c("lavaan_fits", "provenance", "robust_test", "test_components")) {
        value <- attr(out, attribute)
        if (is.list(value) && !is.null(names(value))) {
            retained <- ids[keep]
            attr(out, attribute) <- value[retained[retained %in% names(value)]]
        } else if (attribute %in% c("provenance", "robust_test", "test_components") && is.list(value) &&
                   length(value) == length(ids)) {
            attr(out, attribute) <- value[keep]
        }
    }
    out
}

.warn_subset_constrained <- function(original_ids, selected, clusters) {
    if (is.null(clusters) || !length(clusters) ||
        (attr(selected, "n_constrained") %||% 0L) <= 0L) {
        return(invisible(NULL))
    }
    if (nrow(selected) < length(original_ids)) {
        warning(
            "Pooling a selected subset with reused reference estimates retains the ",
            "original n_constrained adjustment; inference is approximate because ",
            "the reference was not refitted to the selected clusters.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

#' Print a cluster_fit object
#'
#' @param x A `cluster_fit` object.
#' @param digits Number of significant digits for numeric columns.
#' @param ... Unused.
#'
#' @return Invisibly returns `x`.
#' @export
#' @method print cluster_fit
print.cluster_fit <- function(x, digits = 3, ...) {
    header <- sprintf(
        "<cluster_fit> %d clusters, constraint = '%s'",
        nrow(x), attr(x, "constraint")
    )
    likelihood <- attr(x, "likelihood")
    if (identical(likelihood, "wishart")) {
        header <- paste0(header, ", likelihood = wishart (N-1)")
    }
    cat(header, "\n", sep = "")

    formatted <- x
    num_cols <- vapply(formatted, is.numeric, logical(1))
    if (any(num_cols)) {
        num_names <- names(formatted)[num_cols]
        formatted_num <- as.data.frame(Map(
            .format_cluster_fit_column,
            formatted[num_cols],
            num_names,
            MoreArgs = list(digits = digits)
        ), stringsAsFactors = FALSE)
        colnames(formatted_num) <- num_names
        formatted[num_cols] <- formatted_num
    }

    print.data.frame(formatted, row.names = FALSE, quote = FALSE)

    if (!is.null(attr(x, "lavaan_fits"))) {
        cat(
            "\n  (lavaan objects stored; access via attr(x, 'lavaan_fits') or cluster_lavaan_fits(x))\n"
        )
    }

    invisible(x)
}

#' Summary of a cluster_fit object
#'
#' Delegates to [pool_cluster_chisq()] to compute an omnibus pooled chi-square
#' test.
#'
#' @param object A `cluster_fit` object.
#' @param use_swain Logical. If `TRUE` (default), use Swain-corrected columns
#'   when available. Passed to [pool_cluster_chisq()].
#' @param ... Additional arguments passed to [pool_cluster_chisq()], such as `chisq_col`.
#'
#' @return The result of [pool_cluster_chisq()], typically a one-row data frame
#'   with class `"cluster_fit_pooled"`.
#' @export
#' @method summary cluster_fit
summary.cluster_fit <- function(object, use_swain = TRUE, ...) {
    pool_cluster_chisq(object, use_swain = use_swain, ...)
}

#' Access Stored Per-Cluster Lavaan Objects
#'
#' Retrieves the named list of per-cluster fitted lavaan objects stored as an
#' attribute on a `cluster_fit` object. Only available when
#' `return_lavaan = TRUE` was passed to [cluster_fit()].
#'
#' @param x A `cluster_fit` object produced with `return_lavaan = TRUE`.
#'
#' @return A named list of lavaan objects keyed by cluster ID, or an error if
#'   no lavaan objects were stored.
#'
#' @examples
#' library(lavaan)
#' demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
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
#' cf <- cluster_fit(fit, return_lavaan = TRUE)
#' cluster_lavaan_fits(cf)
#'
#' @export
cluster_lavaan_fits <- function(x) {
    fits <- attr(x, "lavaan_fits")
    if (is.null(fits)) {
        stop(
            "No lavaan objects stored. Re-run cluster_fit() with ",
            "`return_lavaan = TRUE` to store per-cluster fits."
        )
    }
    fits
}


#' Print a cluster_lrt object
#'
#' @param x A `cluster_lrt` object.
#' @param digits Number of significant digits for numeric columns.
#' @param ... Unused.
#'
#' @return Invisibly returns `x`.
#' @export
#' @method print cluster_lrt
print.cluster_lrt <- function(x, digits = 3, ...) {
    cat(
        "<cluster_lrt> ",
        nrow(x), " clusters"
    )

    if (!is.null(attr(x, "swain_correction"))) {
        cat(", Swain correction =", attr(x, "swain_correction"))
    }
    if (!is.null(attr(x, "adjust"))) {
        cat(", adjust = '", attr(x, "adjust"), "'", sep = "")
    }
    cat("\n")

    formatted <- x
    num_cols <- vapply(formatted, is.numeric, logical(1))
    if (any(num_cols)) {
        num_names <- names(formatted)[num_cols]
        formatted_num <- as.data.frame(Map(
            .format_cluster_fit_column,
            formatted[num_cols],
            num_names,
            MoreArgs = list(digits = digits)
        ), stringsAsFactors = FALSE)
        colnames(formatted_num) <- num_names
        formatted[num_cols] <- formatted_num
    }

    print.data.frame(formatted, row.names = FALSE, quote = FALSE)

    invisible(x)
}

#' Summary of a cluster_lrt object
#'
#' Delegates to [pool_cluster_chisq()] to compute an omnibus pooled chi-square
#' test across clusters.
#'
#' @param object A `cluster_lrt` object.
#' @param ... Additional arguments passed to [pool_cluster_chisq()], such as `use_swain`.
#'
#' @return The result of [pool_cluster_chisq()], typically a one-row data frame
#'   with class `"cluster_fit_pooled"`.
#' @export
#' @method summary cluster_lrt
summary.cluster_lrt <- function(object, ...) {
    pool_cluster_chisq(object, ...)
}
