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
#' `"< 0.001"` rather than expanding to many decimal places). Numeric cluster
#' IDs and counts are not rounded; other statistics are formatted per value.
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
        exact <- colname %in% c("cluster", "n", "n_j", "n_clusters", "n_total")
        vapply(col, function(value) {
            if (exact) format(value, digits = 22L, scientific = FALSE)
            else format(signif(value, digits), digits = digits)
        }, character(1), USE.NAMES = FALSE)
    }
}

#' Create a cluster_fit object
#'
#' Wraps a data frame of per-cluster fit results with metadata attributes
#' for printing and summary methods.
#'
#' @param df Data frame with one row per cluster.
#' @param constraint Character. Constraint level used (`"none"`, `"loadings"`,
#'   `"intercepts"`, `"lv.means"`, `"lv.variances"`, `"residuals"`, or `"all"`).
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
        n_constrained = n_constrained,
        fitted_cohort = as.character(df[["cluster"]])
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

#' @export
`$.cluster_fit` <- function(x, name) {
    .reject_unversioned_yuan_columns(name)
    NextMethod("$")
}

#' @export
`[[.cluster_fit` <- function(x, ..., exact = TRUE) {
    if (...length() >= 2L) {
        .reject_unversioned_yuan_columns(..2)
    } else if (...length() == 1L) {
        .reject_unversioned_yuan_columns(..1)
    }
    NextMethod("[[")
}

#' @export
`[.cluster_fit` <- function(x, i, j, drop) {
    n_args <- nargs() - !missing(drop)
    if (n_args >= 3L) {
        if (!missing(j)) .reject_unversioned_yuan_columns(j)
    } else if (!missing(i)) {
        .reject_unversioned_yuan_columns(i)
    }
    row_subset <- n_args >= 3L && !missing(i)
    out <- NextMethod("[")
    if (!inherits(out, "cluster_fit")) return(out)

    metadata <- attributes(x)
    metadata[c("names", "row.names", "class")] <- NULL
    for (key in names(metadata)) attr(out, key) <- metadata[[key]]

    ids <- .cluster_row_ids(x)
    if (row_subset) {
        # Base data.frame row names support partial matching in two-index `[`.
        index <- if (is.character(i)) pmatch(i, row.names(x), duplicates.ok = TRUE) else i
        rows <- seq_len(nrow(x))[index]
        out <- .align_cluster_metadata(out, as.character(ids), rows, nrow(x))
        if (!is.null(ids)) ids <- ids[rows]
    }
    # Keep the keys for later row subsetting even after projecting out cluster.
    attr(out, "cluster_row_ids") <- if (!"cluster" %in% names(out)) ids
    out
}

#' @export
`$.cluster_fit_pooled` <- `$.cluster_fit`

#' @export
`[[.cluster_fit_pooled` <- `[[.cluster_fit`

#' @export
`[.cluster_fit_pooled` <- function(x, i, j, drop) {
    if (nargs() - !missing(drop) >= 3L) {
        if (!missing(j)) .reject_unversioned_yuan_columns(j)
    } else if (!missing(i)) {
        .reject_unversioned_yuan_columns(i)
    }
    NextMethod("[")
}

.align_cluster_metadata <- function(x, ids, rows, n) {
    issue <- attr(x, "swain_issue", exact = TRUE)
    if (!is.null(issue)) {
        attr(x, "swain_issue") <- if (is.character(issue) && length(issue) == n)
            issue[rows]
    }
    keys <- ids[rows]
    for (attribute in c("lavaan_fits", "provenance", "robust_test", "test_components",
                        "lrt_rmsea_checks", "swain_saturated", "yuan2005_saturated",
                        "bartlett_saturated", "yuan2015_saturated", "yuan2005_info")) {
        value <- attr(x, attribute, exact = TRUE)
        if (!is.list(value)) next
        value_names <- names(value)
        if (is.null(value_names)) {
            # A positional list is usable only if there was one entry per row.
            attr(x, attribute) <- if (length(value) == n) value[rows] else list()
        } else {
            index <- match(keys, value_names)
            # Repeated selections can duplicate an entry. Do not use a key
            # with conflicting records, or attach a record to an unknown row.
            duplicate <- which(duplicated(value_names))
            conflicts <- vapply(duplicate, function(k) {
                !identical(value[[k]], value[[match(value_names[k], value_names)]])
            }, logical(1))
            keep <- !is.na(keys) & nzchar(keys) & !is.na(index) &
                !keys %in% value_names[duplicate[conflicts]]
            attr(x, attribute) <- value[index[keep]]
        }
    }
    records <- attr(x, "yuan2015_records", exact = TRUE)
    if (!is.null(records)) {
        # Preserve duplicates introduced by row selection so pooling can
        # reject them; do not silently repair malformed source keys.
        attr(x, "yuan2015_records") <- if (is.list(records) &&
            length(ids) == n && length(records) == n &&
            !anyDuplicated(names(records)) && setequal(ids, names(records))) {
            records[match(keys, names(records))]
        } else list()
    }
    records <- attr(x, "yuan2017_records", exact = TRUE)
    if (!is.null(records)) {
        # Preserve duplicates introduced by row selection so pooling can
        # reject them; do not silently repair malformed source keys.
        attr(x, "yuan2017_records") <- if (is.list(records) &&
            length(ids) == n && length(records) == n &&
            !anyDuplicated(names(records)) && setequal(ids, names(records))) {
            records[match(keys, names(records))]
        } else list()
    }
    x
}

.cluster_fit_constraint_count <- function(x) {
    count <- attr(x, "n_constrained", exact = TRUE)
    constraint <- attr(x, "constraint", exact = TRUE)
    if (identical(constraint, "intercepts")) {
        stop('Pooled inference for `constraint = "intercepts"` is unavailable: ',
             "the adjustment for intercept directions absorbed by latent means ",
             "has not been established.", call. = FALSE)
    }
    issue <- attr(x, "reference_df_issue", exact = TRUE)
    if (!is.null(issue)) stop(issue, call. = FALSE)
    if (is.null(count) && (is.null(constraint) || identical(constraint, "none"))) {
        return(0L)
    }
    if (!is.numeric(count) || is.complex(count) || !is.null(dim(count)) ||
        length(count) != 1L || !is.finite(count) || count < 0 || count != floor(count)) {
        stop("Pooled inference requires a valid `n_constrained` count of reused ",
             "reference parameters; use the original `cluster_fit()` result.",
             call. = FALSE)
    }
    count
}

# Shared selection rules for input clusters and fitted rows. Keep the
# input order, not the order of the requested IDs.
.cluster_selection <- function(ids, clusters) {
    if (is.null(clusters)) return(rep(TRUE, length(ids)))
    if (!(is.character(clusters) || is.numeric(clusters)) || is.complex(clusters) ||
        !is.null(dim(clusters)) ||
        anyNA(clusters) || (is.numeric(clusters) && any(!is.finite(clusters))) ||
        (is.character(clusters) && any(!nzchar(trimws(clusters))))) {
        stop("`clusters` must be NULL or a character/numeric vector of cluster IDs.",
             call. = FALSE)
    }
    ids <- as.character(ids)
    if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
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
    ids <- .pool_cluster_ids(x)
    if (is.null(ids)) {
        stop("Cannot select clusters: input has no 'cluster' column or retained cluster IDs.",
             call. = FALSE)
    }
    keep <- .cluster_selection(ids, clusters)
    out <- x[keep, , drop = FALSE]
    rownames(out) <- NULL

    if (!inherits(x, "cluster_fit")) {
        for (key in c("constraint", "n_constrained", "fitted_cohort", "reference_source")) {
            attr(out, key) <- attr(x, key, exact = TRUE)
        }
        if (!inherits(x, "cluster_lrt")) {
            out <- .align_cluster_metadata(out, ids, which(keep), length(ids))
        }
    }
    out
}

.pool_cluster_ids <- function(x) {
    ids <- .cluster_row_ids(x)
    if (!is.null(ids)) as.character(ids)
}

.cluster_row_ids <- function(x) {
    ids <- x[["cluster"]]
    if (!is.null(ids)) return(ids)
    # Base data frames can carry the attribute through a row reorder without
    # reindexing it. Only the fitted result classes maintain its alignment.
    if (!inherits(x, c("cluster_fit", "cluster_lrt"))) return(NULL)
    ids <- attr(x, "cluster_row_ids", exact = TRUE)
    if (length(ids) == nrow(x)) ids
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
    .reject_unversioned_yuan_result(x)
    header <- sprintf("<cluster_fit> %d clusters", nrow(x))
    constraint <- attr(x, "constraint", exact = TRUE)
    if (length(constraint) == 1L && constraint %in%
        c("none", "loadings", "intercepts", "lv.means", "lv.variances",
          "residuals", "all")) {
        header <- paste0(header, ", constraint = '", constraint, "'")
    }
    likelihood <- attr(x, "likelihood", exact = TRUE)
    if (identical(likelihood, "wishart")) {
        header <- paste0(header, ", likelihood = wishart (N-1)")
    } else if (identical(likelihood, "normal")) {
        header <- paste0(header, ", likelihood = normal")
    }
    cat(header, "\n", sep = "")
    partial <- attr(x, "cluster_partial", exact = TRUE)
    if (length(partial)) {
        cat("Cluster-local loadings:", paste(partial, collapse = ", "), "\n")
        cat("Fit statistics are conditional on the reused reference estimates.\n")
    }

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

    yuan2005_indices <- intersect(.yuan2005_index_names, names(x))
    if (any(vapply(x[yuan2005_indices], function(index) any(is.finite(index)), logical(1)))) {
        cat("\n", .yuan2005_index_method, ".\n", sep = "")
    }

    if (any(is.finite(x[["chisq.scaled.swain"]])) &&
        any(vapply(attr(x, "provenance", exact = TRUE), function(p) {
            is.list(p) && identical(p$estimator, "MLMVS")
        }, logical(1)))) {
        cat("\nMLMVS with Swain uses the reference df in an unvalidated heuristic.\n")
    }
    if (any(is.finite(x[["chisq.scaled.yuan2015"]]))) {
        cat("\nScaled Yuan 2015 is a heuristic extension; p-values are nominal.\n")
    }
    if (any(is.finite(x[["chisq.scaled.yuan2017"]]))) {
        cat("\nYuan 2017 e20 p-values use a nominal chi-square reference.\n")
    }
    if (any(is.finite(x[["chisq.sb.fiml.yuan2017"]]))) {
        cat("\nSB-FIML Yuan 2017 e20 is a complete-data extension; p-values are nominal.\n")
    }

    if (!is.null(attr(x, "lavaan_fits", exact = TRUE))) {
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
#'   To summarize Yuan 2005 or Yuan 2015 statistics, pass `use_swain = FALSE` with
#'   the corresponding chi-square column, such as `"chisq.yuan2015"`,
#'   `"chisq.scaled.yuan2015"`, or `"chisq.yuan2005"` (legacy Yuan 2005).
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
#' @return The stored list of lavaan objects, normally named by cluster ID.
#'   A named `NULL` entry means that the fit for that cluster failed or is
#'   unavailable. An error is raised if no list was stored.
#'
#' @details A legacy list with no names is keyed on read only when it has one
#'   entry per row and all row cluster IDs are valid and unique. This also
#'   works when a column projection has preserved the row IDs. Partially
#'   named or unalignable lists are not keyed by position. The stored
#'   attribute is not modified.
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
    fits <- .stored_cluster_lavaan_fits(x)
    if (is.null(fits)) {
        stop(
            "No lavaan objects stored. Re-run cluster_fit() with ",
            "`return_lavaan = TRUE` to store per-cluster fits."
        )
    }
    fits
}

.stored_cluster_lavaan_fits <- function(x) {
    fits <- attr(x, "lavaan_fits", exact = TRUE)
    if (!is.list(fits) || !is.null(names(fits)) || !is.data.frame(x) ||
        length(fits) != nrow(x)) {
        return(fits)
    }
    ids <- .cluster_row_ids(x)
    if (!(is.character(ids) || is.factor(ids) ||
          (is.numeric(ids) && !is.complex(ids) && all(is.finite(ids)))) ||
        !is.null(dim(ids)) || length(ids) != length(fits)) {
        return(fits)
    }
    ids <- as.character(ids)
    if (!anyNA(ids) && all(nzchar(trimws(ids))) && !anyDuplicated(ids)) names(fits) <- ids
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
