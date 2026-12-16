#' Adjust p-values across clusters using multiple testing correction
#'
#' @param results Data frame of per-cluster fit results.
#' @param method Adjustment method passed to [stats::p.adjust()]. If `"none"` or
#'   `NULL`, returns `results` unchanged.
#'
#' @return Data frame with additional `.adj` columns for each p-value column found.
#'
#' @keywords internal
.adjust_cluster_pvalues <- function(results, method) {
    if (is.null(method) || method == "none") {
        return(results)
    }

    pval_pattern <- paste0("^pvalue((\\.scaled|\\.sb\\.fiml)?(\\.(swain|yuan2015))?",
                           "|(\\.sb\\.fiml)?\\.yuan2005|\\.scaled\\.yuan2017",
                           "|\\.sb\\.fiml\\.yuan2017)$")
    pval_cols <- grep(pval_pattern, names(results), value = TRUE)

    if (length(pval_cols) == 0) {
        return(results)
    }

    for (col in pval_cols) {
        adj_name <- paste0(col, ".adj")
        if (adj_name %in% names(results)) {
            next
        }
        results[[adj_name]] <- stats::p.adjust(results[[col]], method = method)
    }

    results <- .reorder_pval_adj_columns(results, pval_cols)

    results
}

#' Reorder columns so adjusted p-values appear next to their source columns
#'
#' @param results Data frame with p-value and adjusted p-value columns.
#' @param pval_cols Character vector of base p-value column names.
#'
#' @return Data frame with reordered columns.
#'
#' @keywords internal
.reorder_pval_adj_columns <- function(results, pval_cols) {
    adj_cols <- vapply(pval_cols, function(col) paste0(col, ".adj"), character(1))

    paired <- unlist(
        mapply(function(src, adj) c(src, adj), pval_cols, adj_cols, SIMPLIFY = FALSE),
        use.names = FALSE
    )

    all_names <- names(results)
    diagnostic_cols <- c("admissible", "admissibility_note", "note")
    remaining <- setdiff(all_names, c(paired, diagnostic_cols))

    col_order <- c(remaining, paired)
    for (col in diagnostic_cols) {
        if (col %in% all_names) {
            col_order <- c(col_order, col)
        }
    }

    results[, col_order, drop = FALSE]
}

.validate_logical_flag <- function(value, name) {
    if (!is.logical(value) || length(value) != 1L || is.na(value) ||
        !is.null(dim(value))) {
        stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
    }
}

.validate_adjust <- function(adjust) {
    if (!is.null(adjust) &&
        (!is.character(adjust) || length(adjust) != 1L || is.na(adjust) ||
         !is.null(dim(adjust)) || !nzchar(adjust) ||
         is.na(pmatch(adjust, stats::p.adjust.methods)))) {
        stop("`adjust` must be NULL or a valid p-value adjustment method.", call. = FALSE)
    }
}
