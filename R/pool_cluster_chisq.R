#' Pool Cluster-Level Chi-Square Statistics into an Omnibus Test
#'
#' Combines cluster-specific chi-square test statistics into a single omnibus
#' test, handling both scaled (robust) and unscaled estimators.
#'
#' @param cluster_results A data frame returned by [cluster_fit()]
#'   containing per-cluster fit statistics, or a `cluster_fit` object.
#' @param use_swain Logical. If `TRUE` (default) and a Swain-corrected column
#'   (`chisq.swain` / `chisq.scaled.swain`) is present, it is pooled instead
#'   of the uncorrected base column. Degrees of freedom are unaffected by the
#'   Swain correction and are always taken from the base `df`/`df.scaled`
#'   column. If `FALSE`, or if no `.swain` column is present, the uncorrected
#'   base column is pooled.
#' @param ... Additional arguments (not used).
#'
#' @return A one-row data frame containing:
#'   * `n_clusters`: Number of valid clusters used in pooling
#'   * `chisq_*`: Summed or pooled chi-square statistic (name matches input)
#'   * `df`: Pooled degrees of freedom
#'   * `scaling.factor`: df-weighted mean scaling factor if using a scaled
#'     estimator, otherwise `NA`
#'   * `p.value`: Omnibus p-value from the pooled chi-square test
#'
#' When called on a `cluster_fit` object, the result additionally has class
#' `"cluster_fit_pooled"` and metadata attributes.
#'
#' @export
pool_cluster_chisq <- function(cluster_results, use_swain = TRUE, ...) {
    UseMethod("pool_cluster_chisq")
}

#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.default <- function(cluster_results, use_swain = TRUE, ...) {
    # 1. Determine input type by checking for either base OR .swain columns
    is_scaled_input <- any(
        c("chisq.scaled", "chisq.scaled.swain") %in% names(cluster_results)
    ) &&
        "df.scaled" %in% names(cluster_results)

    is_unscaled_input <- any(
        c("chisq", "chisq.swain") %in% names(cluster_results)
    ) &&
        "df" %in% names(cluster_results)

    if (!is_scaled_input && !is_unscaled_input) {
        stop(
            "Input data frame must contain chi-square and df columns. ",
            "Accepted pairs (base or .swain): 'chisq' + 'df', ",
            "'chisq.scaled' + 'df.scaled'. ",
            "Available columns: ",
            paste(names(cluster_results), collapse = ", ")
        )
    }

    # 2. Identify the expected base column names based on the input type
    if (is_scaled_input) {
        base_chisq_col <- "chisq.scaled"
        df_col <- "df.scaled"
        scaling_factor_col <- "chisq.scaling.factor"
    } else {
        base_chisq_col <- "chisq"
        df_col <- "df"
        scaling_factor_col <- NULL
    }

    # 3. Determine exactly which chi-square column to use
    swain_col <- paste0(base_chisq_col, ".swain")

    if (isTRUE(use_swain) && swain_col %in% names(cluster_results)) {
        chisq_col <- swain_col
    } else if (
        !isTRUE(use_swain) && base_chisq_col %in% names(cluster_results)
    ) {
        chisq_col <- base_chisq_col
    } else {
        # Fallbacks: if they asked for one but only the other exists
        if (swain_col %in% names(cluster_results)) {
            if (!isTRUE(use_swain)) {
                warning(sprintf(
                    "Uncorrected column '%s' not found. Defaulting to '%s'.",
                    base_chisq_col,
                    swain_col
                ))
            }
            chisq_col <- swain_col
        } else {
            if (isTRUE(use_swain)) {
                warning(sprintf(
                    "Swain column '%s' not found. Defaulting to uncorrected '%s'.",
                    swain_col,
                    base_chisq_col
                ))
            }
            chisq_col <- base_chisq_col
        }
    }

    # 4. Drop rows with failed fits (missing chi-square or df)
    valid_idx <- !is.na(cluster_results[[chisq_col]]) &
        !is.na(cluster_results[[df_col]])

    valid_results <- cluster_results[valid_idx, , drop = FALSE]
    J <- nrow(valid_results)

    if (J == 0) {
        stop("No valid clusters with non-missing chi-square and df values.")
    }

    # 5. Pool degrees of freedom by summing across clusters
    global_df <- sum(valid_results[[df_col]])

    df_values <- unique(valid_results[[df_col]])
    if (length(df_values) > 1) {
        warning(
            "Degrees of freedom are not constant across clusters. ",
            "Pooled df sums across clusters (total = ",
            global_df,
            ")."
        )
    }

    # 6. Compute pooled chi-square
    if (is_scaled_input) {
        # Scaled robust pooling
        chisq_scaled_j <- valid_results[[chisq_col]]
        scale_factors_j <- valid_results[[scaling_factor_col]]
        df_j <- valid_results[[df_col]]

        if (length(unique(scale_factors_j)) > 1) {
            # Use df-weighted mean for global scaling factor to handle local df variance
            global_scale_factor <- sum(scale_factors_j * df_j) / global_df
        } else {
            global_scale_factor <- scale_factors_j[1]
        }

        # Back-calculate unadjusted chi-square
        unadj_chisq_j <- chisq_scaled_j * scale_factors_j
        global_unadj_chisq <- sum(unadj_chisq_j)

        # Reconstruct global scaled chi-square
        global_chisq <- global_unadj_chisq / global_scale_factor

        result_df <- data.frame(
            n_clusters = J,
            chisq = global_chisq, # Temporary name, renamed below
            df = global_df,
            scaling.factor = global_scale_factor,
            p.value = pchisq(global_chisq, df = global_df, lower.tail = FALSE)
        )
    } else {
        # Unscaled pooling (simple sum)
        global_chisq <- sum(valid_results[[chisq_col]])

        result_df <- data.frame(
            n_clusters = J,
            chisq = global_chisq, # Temporary name, renamed below
            df = global_df,
            scaling.factor = NA_real_,
            p.value = pchisq(global_chisq, df = global_df, lower.tail = FALSE)
        )
    }

    # Rename the generic 'chisq' column to accurately reflect the statistic
    # pooled (e.g., 'chisq.scaled.swain' or 'chisq')
    names(result_df)[names(result_df) == "chisq"] <- chisq_col

    result_df
}

#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.cluster_fit <- function(cluster_results, use_swain = TRUE, ...) {
    pooled <- pool_cluster_chisq.default(cluster_results, use_swain = use_swain)

    # Wrap with class and metadata from the original cluster_fit object
    structure(
        pooled,
        class = c("cluster_fit_pooled", "data.frame"),
        n_clusters = attr(cluster_results, "n_clusters") %||% nrow(cluster_results),
        chisq_col = names(pooled)[names(pooled) != "n_clusters" &
                                   names(pooled) != "df" &
                                   names(pooled) != "scaling.factor" &
                                   names(pooled) != "p.value"],
        df = pooled$df,
        constraint = attr(cluster_results, "constraint"),
        adjust = attr(cluster_results, "adjust")
    )
}

#' Print a cluster_fit_pooled object
#'
#' @param x A `cluster_fit_pooled` object.
#' @param digits Number of significant digits for numeric columns.
#' @param ... Unused.
#'
#' @return Invisibly returns `x`.
#' @export
#' @method print cluster_fit_pooled
print.cluster_fit_pooled <- function(x, digits = 3, ...) {
    chisq_col <- names(x)[names(x) != "n_clusters" &
                           names(x) != "df" &
                           names(x) != "scaling.factor" &
                           names(x) != "p.value"]

    cat(
        "Pooled chi-square(", x$df, ") = ",
        format(x[[chisq_col]], digits = digits, scientific = FALSE),
        ", p = ",
        format.pval(x$p.value, digits = digits, eps = 10^-digits),
        "\n",
        sep = ""
    )

    # Print underlying data frame with rounded digits; p-value columns use format.pval()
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

# Helper for null coalescing (used in pool_cluster_chisq.cluster_fit)
`%||%` <- function(a, b) if (!is.null(a)) a else b
