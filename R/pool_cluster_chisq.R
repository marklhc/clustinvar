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
#' @param chisq_col Character. Name of the base chi-square column to pool
#'   from. One of `"chisq"` (unscaled / ML) or `"chisq.scaled"` (robust /
#'   MLR). The corresponding Swain-corrected column (`"chisq.swain"` or
#'   `"chisq.scaled.swain"`) is used when `use_swain = TRUE`. Defaults to
#'   `NULL`, which auto-detects the column from the `chisq_family` attribute
#'   (backward compatible). Use `"chisq"` to pool the unscaled (N-1) Wishart
#'   omnibus statistic.
#' @param ... Additional arguments (not used).
#'
#' @details
#' When per-cluster fits use the Wishart likelihood (`likelihood = "wishart"`
#' in [cluster_fit()]), the unscaled `chisq` column holds the (N-1)-based
#' chi-square, which is the correct reference for testing a single cluster's
#' covariance structure. Pooling with `chisq_col = "chisq"` produces the
#' (N-1) Wishart omnibus test. By contrast, `chisq_col = "chisq.scaled"` (or
#' the default auto-detect for MLR fits) pools the scaled (MLR) omnibus.
#'
#' Note: with `use_swain = TRUE` (default), each per-cluster chi-square is
#' shrunk by the Swain factor before summing, so the pooled statistic is
#' conservative relative to a chi-square reference. For an exact omnibus test
#' under cluster independence, use `use_swain = FALSE`.
#'
#' @return A one-row data frame containing:
#'   * `n_clusters`: Number of valid clusters used in pooling
#'   * `chisq_*`: Summed or pooled chi-square statistic (name matches input)
#'   * `df`: Pooled degrees of freedom
#'   * `scaling.factor`: df-weighted mean scaling factor if using a scaled
#'     estimator, otherwise `NA`
#'   * `p.value`: Omnibus p-value from the pooled chi-square test
#'   * `rmsea`: Pooled RMSEA (computed when `n_j` column is available), or `NA`
#'   * `n_total`: Total sample size across valid clusters (from summing `n_j`)
#'
#' When called on a `cluster_fit` object, the result additionally has class
#' `"cluster_fit_pooled"` and metadata attributes.
#'
#' @export
pool_cluster_chisq <- function(cluster_results, use_swain = TRUE, chisq_col = NULL, ...) {
    UseMethod("pool_cluster_chisq")
}

#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.default <- function(cluster_results, use_swain = TRUE,
                                       chisq_col = NULL, ...) {
    # 1. Determine input type
    if (!is.null(chisq_col)) {
        # Explicit column selection
        if (chisq_col == "chisq.scaled") {
            is_scaled_input <- TRUE
            base_chisq_col <- "chisq.scaled"
            df_col <- "df.scaled"
            scaling_factor_col <- "chisq.scaling.factor"
        } else if (chisq_col == "chisq") {
            is_scaled_input <- FALSE
            base_chisq_col <- "chisq"
            df_col <- "df"
            scaling_factor_col <- NULL
        } else {
            stop(
                "Invalid chisq_col = '", chisq_col, "'. ",
                "Must be 'chisq' or 'chisq.scaled'."
            )
        }
    } else {
        # Auto-detect from available columns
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

        if (is_scaled_input) {
            base_chisq_col <- "chisq.scaled"
            df_col <- "df.scaled"
            scaling_factor_col <- "chisq.scaling.factor"
        } else {
            base_chisq_col <- "chisq"
            df_col <- "df"
            scaling_factor_col <- NULL
        }
    }

    # 3. Determine exactly which chi-square column to pool from
    swain_col <- paste0(base_chisq_col, ".swain")

    if (isTRUE(use_swain) && swain_col %in% names(cluster_results)) {
        pool_col <- swain_col
    } else if (
        !isTRUE(use_swain) && base_chisq_col %in% names(cluster_results)
    ) {
        pool_col <- base_chisq_col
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
            pool_col <- swain_col
        } else {
            if (isTRUE(use_swain)) {
                warning(sprintf(
                    "Swain column '%s' not found. Defaulting to uncorrected '%s'.",
                    swain_col,
                    base_chisq_col
                ))
            }
            pool_col <- base_chisq_col
        }
    }

    # Guard: ensure the resolved columns actually exist
    if (!pool_col %in% names(cluster_results) || !df_col %in% names(cluster_results)) {
        stop(
            "Column '", pool_col, "' or '", df_col, "' not found in input. ",
            "Available columns: ", paste(names(cluster_results), collapse = ", ")
        )
    }

    # 4. Drop rows with failed fits (missing chi-square or df)
    valid_idx <- !is.na(cluster_results[[pool_col]]) &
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

    # 6. Compute total sample size for RMSEA (if n_j column available)
    if ("n_j" %in% names(valid_results)) {
        total_n <- sum(valid_results[["n_j"]])
    } else {
        total_n <- NA_real_
    }

    # 7. Compute pooled chi-square
    if (is_scaled_input) {
        # Scaled robust pooling
        chisq_scaled_j <- valid_results[[pool_col]]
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
        global_chisq <- sum(valid_results[[pool_col]])

        result_df <- data.frame(
            n_clusters = J,
            chisq = global_chisq, # Temporary name, renamed below
            df = global_df,
            scaling.factor = NA_real_,
            p.value = pchisq(global_chisq, df = global_df, lower.tail = FALSE)
        )
    }

    # Rename the generic 'chisq' column to accurately reflect the statistic
    # pooled (e.g., 'chisq.scaled.swain' or 'chisq.swain')
    names(result_df)[names(result_df) == "chisq"] <- pool_col

    # 8. Compute pooled RMSEA using corrected sample size (N - J)
    # This accounts for the loss of df from estimating cluster means at between level
    rmsea_n <- if (!is.na(total_n)) total_n - J else NA_real_

    if (!is.na(rmsea_n) && global_df > 0) {
        if (is_scaled_input) {
            result_df$rmsea <- .pooled_rmsea(
                chisq = global_chisq,
                df = global_df,
                n = rmsea_n,
                c_hat = global_scale_factor
            )
        } else {
            result_df$rmsea <- .pooled_rmsea(
                chisq = global_chisq,
                df = global_df,
                n = rmsea_n,
                c_hat = 1
            )
        }
        result_df$n_total <- total_n
    } else {
        result_df$rmsea <- NA_real_
        result_df$n_total <- total_n
    }

    result_df
}



#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.cluster_fit <- function(cluster_results, use_swain = TRUE,
                                           chisq_col = NULL, ...) {
    # Determine base column names
    if (!is.null(chisq_col)) {
        # Explicit column selection
        if (chisq_col == "chisq.scaled") {
            base_chisq_col <- "chisq.scaled"
            df_col <- "df.scaled"
        } else if (chisq_col == "chisq") {
            base_chisq_col <- "chisq"
            df_col <- "df"
        } else {
            stop(
                "Invalid chisq_col = '", chisq_col, "'. ",
                "Must be 'chisq' or 'chisq.scaled'."
            )
        }
    } else {
        # Auto-detect from chisq_family attribute
        chisq_family <- attr(cluster_results, "chisq_family")
        if (!is.null(chisq_family) && !is.null(chisq_family$chisq) && !is.null(chisq_family$df)) {
            base_chisq_col <- chisq_family$chisq
            df_col <- chisq_family$df
        } else {
            # Fallback: try to detect
            base_chisq_col <- if ("chisq.scaled" %in% names(cluster_results)) "chisq.scaled" else "chisq"
            df_col <- if ("df.scaled" %in% names(cluster_results)) "df.scaled" else "df"
        }
    }

    # Choose which chi-square column to use for NA checking, respecting use_swain.
    # If the user requests uncorrected pooling, check the base column so that
    # clusters with valid base chisq but NA chisq.swain (e.g., df <= 0) are kept.
    swain_candidate <- paste0(base_chisq_col, ".swain")
    if (isTRUE(use_swain) && swain_candidate %in% names(cluster_results)) {
        chisq_check_col <- swain_candidate
    } else if (base_chisq_col %in% names(cluster_results)) {
        chisq_check_col <- base_chisq_col
    } else if (swain_candidate %in% names(cluster_results)) {
        chisq_check_col <- swain_candidate
    } else {
        chisq_check_col <- base_chisq_col
    }

    # Guard: ensure the selected columns actually exist
    if (!chisq_check_col %in% names(cluster_results) || !df_col %in% names(cluster_results)) {
        stop(
            "Cannot pool: chi-square/df columns not found. ",
            "Expected '", chisq_check_col, "' or '", df_col, "'. ",
            "Available columns: ", paste(names(cluster_results), collapse = ", ")
        )
    }

    # Filter to rows with non-missing chi-square and df
    valid_idx <- !is.na(cluster_results[[chisq_check_col]]) &
        !is.na(cluster_results[[df_col]])
    n_valid <- sum(valid_idx)
    valid_results <- cluster_results[valid_idx, , drop = FALSE]

    if (n_valid == 0) {
        stop("No clusters with non-missing chi-square and df available for pooling.")
    }

    pooled <- pool_cluster_chisq.default(valid_results, use_swain = use_swain,
                                         chisq_col = chisq_col)

    # Identify chi-square column by matching the pattern used in .default method
    pooled_chisq_col <- .identify_chisq_col(pooled)

    # Subtract df consumed by pooled parameters reused across clusters
    n_constrained <- attr(cluster_results, "n_constrained") %||% 0L
    if (n_constrained > 0) {
        pooled$df <- pooled$df - n_constrained
        if (pooled$df <= 0) {
            pooled$df <- 0L
            pooled$p.value <- NA_real_
            if ("rmsea" %in% names(pooled)) {
                pooled$rmsea <- NA_real_
            }
        } else {
            # Recompute p-value with adjusted df
            pooled$p.value <- pchisq(
                pooled[[pooled_chisq_col]],
                df = pooled$df,
                lower.tail = FALSE
            )

            # Recompute RMSEA if it was present
            if ("rmsea" %in% names(pooled) && !is.na(pooled$rmsea)) {
                is_scaled <- grepl("scaled", pooled_chisq_col, fixed = TRUE)
                pooled$rmsea <- .pooled_rmsea(
                    chisq = pooled[[pooled_chisq_col]],
                    df = pooled$df,
                    n = if ("n_total" %in% names(pooled)) pooled$n_total - pooled$n_clusters else NA_real_,
                    c_hat = if (is_scaled && "scaling.factor" %in% names(pooled)) pooled$scaling.factor else 1
                )
            }
        }
    }

    # Wrap with class and metadata from the original cluster_fit object
    structure(
        pooled,
        class = c("cluster_fit_pooled", "data.frame"),
        n_clusters = n_valid,
        chisq_col = pooled_chisq_col,
        df = pooled$df,
        constraint = attr(cluster_results, "constraint"),
        adjust = attr(cluster_results, "adjust"),
        n_constrained = n_constrained
    )
}

#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.cluster_lrt <- function(cluster_results, use_swain = TRUE,
                                           chisq_col = NULL, ...) {
    if (!is.null(chisq_col)) {
        stop("`chisq_col` is not supported for cluster_lrt objects; use NULL.")
    }
    # Determine which chi-square column to use
    if (use_swain && "chisq.diff.swain" %in% names(cluster_results)) {
        chisq_col <- "chisq.diff.swain"
    } else if ("chisq.diff" %in% names(cluster_results)) {
        chisq_col <- "chisq.diff"
    } else {
        stop("No chi-square difference column found in cluster_lrt object.")
    }

    df_col <- "df.diff"
    if (!df_col %in% names(cluster_results)) {
        stop("No degrees of freedom column (", df_col, ") found in cluster_lrt object.")
    }

    # Filter to valid rows (non-NA chi-square and df)
    valid <- !is.na(cluster_results[[chisq_col]]) & !is.na(cluster_results[[df_col]])

    if (sum(valid) == 0) {
        stop("No valid clusters available for pooling.")
    }

    J <- sum(valid)
    global_chisq <- sum(cluster_results[[chisq_col]][valid])
    global_df <- sum(cluster_results[[df_col]][valid])

    # Compute total sample size for RMSEA (if n_j column available)
    if ("n_j" %in% names(cluster_results)) {
        total_n <- sum(cluster_results[["n_j"]][valid], na.rm = TRUE)
    } else {
        total_n <- NA_real_
    }

    # Use corrected sample size (N - J) for within-cluster RMSEA
    rmsea_n <- if (!is.na(total_n)) total_n - J else NA_real_

    result_df <- data.frame(
        n_clusters = J,
        chisq.diff.pooled = global_chisq,
        df = global_df,
        scaling.factor = NA_real_,
        p.value = pchisq(global_chisq, df = global_df, lower.tail = FALSE)
    )

    # Compute pooled RMSEA if we have total sample size and valid df
    if (!is.na(rmsea_n) && rmsea_n > 0 && global_df > 0) {
        result_df$rmsea <- .pooled_rmsea(
            chisq = global_chisq,
            df = global_df,
            n = rmsea_n,
            c_hat = 1
        )
        result_df$n_total <- total_n
    } else {
        result_df$rmsea <- NA_real_
        result_df$n_total <- ifelse(is.na(total_n), NA_integer_, total_n)
    }

    # Wrap with class and metadata from the original cluster_lrt object
    structure(
        result_df,
        class = c("cluster_fit_pooled", "data.frame"),
        n_clusters = J,
        chisq_col = "chisq.diff.pooled",
        df = global_df,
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
    chisq_col <- attr(x, "chisq_col") %||% .identify_chisq_col(x)

    header_parts <- sprintf(
        "Pooled chi-square(%g) = %s, p = %s",
        x$df,
        format(x[[chisq_col]], digits = digits, scientific = FALSE),
        format.pval(x$p.value, digits = digits, eps = 10^-digits)
    )

    if (!is.na(x$rmsea)) {
        header_parts <- paste0(header_parts, ", RMSEA = ", format(x$rmsea, digits = digits, scientific = FALSE))
    }

    cat(header_parts, "\n", sep = "")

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

#' Identify the chi-square column name in a pooled results data frame
#'
#' Looks for chi-square columns by pattern matching. Prioritizes:
#' 1. Swain-corrected columns (chisq.scaled.swain, chisq.diff.swain, chisq.swain)
#' 2. Scaled columns (chisq.scaled, chisq.diff.pooled)
#' 3. Unscaled columns (chisq)
#'
#' @param df A data frame from pool_cluster_chisq().
#' @return Character string naming the chi-square column.
#' @keywords internal
.identify_chisq_col <- function(df) {
    # Priority order for pattern matching
    patterns <- c(
        "chisq\\.scaled\\.swain", "chisq\\.diff\\.swain", "chisq\\.swain",
        "chisq\\.scaled", "chisq\\.diff\\.pooled",
        "chisq"
    )

    for (pattern in patterns) {
        match_cols <- grep(paste0("^", pattern, "$"), names(df), value = TRUE)
        if (length(match_cols) > 0) {
            return(match_cols[1])
        }
    }

    # Fallback: return first numeric column that isn't a known non-chisq column
    non_chisq_cols <- c("n_clusters", "df", "scaling.factor", "p.value", "rmsea", "n_total")
    numeric_cols <- names(df)[vapply(df, is.numeric, logical(1))]
    chisq_candidates <- setdiff(numeric_cols, non_chisq_cols)
    if (length(chisq_candidates) > 0) {
        return(chisq_candidates[1])
    }

    stop("Could not identify chi-square column in pooled results.")
}

# Helper for null coalescing
# (Base R has had %||% since R 4.4.0, but we define it for compatibility)
if (!exists("%||%", where = asNamespace("base"))) {
    `%||%` <- function(a, b) if (!is.null(a)) a else b
}
