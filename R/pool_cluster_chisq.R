#' Pool Cluster-Level Chi-Square Statistics into an Omnibus Test
#'
#' Combines cluster-specific chi-square test statistics into a single omnibus
#' test, handling both scaled (robust) and unscaled estimators.
#'
#' @param cluster_results A `cluster_fit` or `cluster_lrt` object, or a data frame
#'   containing per-cluster chi-square and degrees-of-freedom columns.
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
#' @param fit_indices Character or NULL. Optional pooled fit indices to compute
#'   (e.g., `"cfi"`, `"tli"`, `"rmsea.robust"`, `"srmr.rms"`). Currently
#'   validated only: unsupported names are rejected, baseline-dependent
#'   indices require collected baseline columns, and `cluster_lrt` objects
#'   reject `fit_indices` entirely. Numerical computation of the optional
#'   indices is planned for a later stage; requesting them now only checks
#'   readiness and returns an error with guidance when the needed inputs are
#'   absent.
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
#' smaller than the corresponding uncorrected statistic. Both versions use an
#' approximate chi-square reference distribution; disabling Swain correction
#' does not make the test exact in finite samples.
#'
#' Pooling requires finite, nonnegative chi-square and df values. Scaled pooling
#' also requires finite, positive `chisq.scaling.factor` values, except for
#' saturated clusters with zero chi-square and df. Admissibility diagnostics do
#' not otherwise exclude clusters; use [filter_clusters()] to apply that filter.
#'
#' For constrained `cluster_fit` objects, pooled df subtracts `n_constrained`,
#' the number of reference parameters reused across clusters. For `cluster_lrt`
#' objects, the corresponding difference in parameter counts is subtracted.
#' This is a plug-in df adjustment, not a joint multi-group likelihood fit.
#'
#' Pooled RMSEA uses the pooled statistic directly, including its scaling when
#' a scaled column is selected. Following the multigroup RMSEA convention, the
#' excess discrepancy `chisq - df` is multiplied by the number of pooled
#' clusters `J` (equivalently, the denominator uses the average group df
#' `df / J`); the truncation at zero is applied once, after summation, so
#' individual cluster excesses need not be nonnegative. Duplicating all pooled
#' clusters leaves the absolute pooled RMSEA unchanged when the pooled df
#' scales proportionally with the replication (configural fits with
#' `n_constrained = 0`); with a fixed shared `n_constrained`, exact invariance
#' no longer holds. For constrained
#' `cluster_fit` objects (`n_constrained > 0`), the pooled RMSEA is a
#' descriptive plug-in index computed with the adjusted df, not a
#' joint-multigroup RMSEA. Its denominator uses `N - J` under Wishart and
#' `N` under normal likelihood, where `J` is the number of pooled clusters.
#' Plain data frames without likelihood metadata retain the `N - J` convention.
#' The RMSEA reported for `cluster_lrt` objects is based on the difference
#' statistic and deliberately retains the single-group normalization.
#'
#' @return A one-row data frame containing:
#'   * `n_clusters`: Number of valid clusters used in pooling
#'   * Chi-square column matching the selected input, or `chisq.diff.pooled`
#'     for a `cluster_lrt` object.
#'   * `df`: Pooled degrees of freedom
#'   * `scaling.factor`: df-weighted mean scaling factor if using a scaled
#'     estimator, otherwise `NA`
#'   * `p.value`: Omnibus p-value from the pooled chi-square test
#'   * `rmsea`: Pooled RMSEA (computed when `n_j` column is available), or `NA`
#'   * `n_total`: Total sample size across valid clusters (from summing `n_j`)
#'
#' When called on a `cluster_fit` or `cluster_lrt` object, the result has class
#' `"cluster_fit_pooled"` and metadata attributes.
#'
#' @export
pool_cluster_chisq <- function(cluster_results, use_swain = TRUE, chisq_col = NULL,
                               fit_indices = NULL, ...) {
    UseMethod("pool_cluster_chisq")
}

#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.default <- function(cluster_results, use_swain = TRUE,
                                       chisq_col = NULL, fit_indices = NULL, ...) {
    if (!is.data.frame(cluster_results)) {
        stop("cluster_results must be a data frame.")
    }
    .validate_fit_indices(fit_indices, cluster_results)
    columns <- .pool_chisq_columns(cluster_results, use_swain, chisq_col)
    pool_col <- columns$chisq
    df_col <- columns$df
    is_scaled_input <- columns$is_scaled
    valid_idx <- is.finite(cluster_results[[pool_col]]) &
        cluster_results[[pool_col]] >= 0 &
        is.finite(cluster_results[[df_col]]) & cluster_results[[df_col]] >= 0

    if (is_scaled_input) {
        if (!"chisq.scaling.factor" %in% names(cluster_results)) {
            stop("Scaled pooling requires 'chisq.scaling.factor'.")
        }
        scaling <- cluster_results[["chisq.scaling.factor"]]
        saturated <- valid_idx & cluster_results[[df_col]] == 0 &
            cluster_results[[pool_col]] == 0
        scaling[saturated] <- 1
        valid_idx <- valid_idx & is.finite(scaling) & scaling > 0
    }

    valid_results <- cluster_results[valid_idx, , drop = FALSE]
    J <- nrow(valid_results)

    if (J == 0) {
        stop("No valid clusters with non-missing chi-square and df values.")
    }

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

    if ("n_j" %in% names(valid_results)) {
        n_j_vec <- valid_results[["n_j"]]
        total_n <- sum(n_j_vec)
    } else {
        n_j_vec <- NULL
        total_n <- NA_real_
    }

    if (is_scaled_input) {
        chisq_scaled_j <- valid_results[[pool_col]]
        scale_factors_j <- scaling[valid_idx]
        df_j <- valid_results[[df_col]]
        global_scale_factor <- if (global_df > 0) {
            sum(scale_factors_j * df_j) / global_df
        } else {
            NA_real_
        }

        # Reconstruct the raw statistic before applying the pooled scaling factor.
        unadj_chisq_j <- chisq_scaled_j * scale_factors_j
        global_unadj_chisq <- sum(unadj_chisq_j)

        global_chisq <- if (global_df > 0) global_unadj_chisq / global_scale_factor else 0
    } else {
        global_chisq <- sum(valid_results[[pool_col]])
        global_scale_factor <- NA_real_
    }
    result_df <- data.frame(
        n_clusters = J,
        chisq = global_chisq,
        df = global_df,
        scaling.factor = global_scale_factor,
        p.value = if (global_df > 0) pchisq(global_chisq, global_df, lower.tail = FALSE) else NA_real_
    )
    names(result_df)[names(result_df) == "chisq"] <- pool_col

    rmsea_n <- .pool_effective_n(total_n, J, attr(cluster_results, "likelihood"))
    result_df$rmsea <- if (.pool_n_valid(n_j_vec)) {
        .pooled_rmsea(global_chisq, global_df, rmsea_n, n_groups = J)
    } else {
        NA_real_
    }
    result_df$n_total <- total_n

    result_df
}

.pool_effective_n <- function(total_n, J, likelihood = NULL) {
    if (identical(likelihood, "normal")) total_n else total_n - J
}

# Validate retained per-cluster sample sizes individually. RMSEA is NA unless
# every retained n_j is finite and positive; the pooling cohort itself is
# unchanged. Gate 0 amendment 3 requires individual validation, not just the sum.
.pool_n_valid <- function(n_j_vec) {
    if (is.null(n_j_vec)) return(FALSE)
    length(n_j_vec) > 0 && all(is.finite(n_j_vec) & n_j_vec > 0)
}

.pool_chisq_columns <- function(results, use_swain, chisq_col) {
    if (is.null(chisq_col)) {
        chisq_col <- attr(results, "chisq_family")$chisq
    }
    if (is.null(chisq_col)) {
        for (candidate in c("chisq.scaled", "chisq")) {
            df <- if (candidate == "chisq.scaled") "df.scaled" else "df"
            if (any(c(candidate, paste0(candidate, ".swain")) %in% names(results)) &&
                df %in% names(results)) {
                chisq_col <- candidate
                break
            }
        }
    }
    if (is.null(chisq_col)) {
        stop("Input data frame must contain chi-square and df columns.")
    }
    if (length(chisq_col) != 1L || is.na(chisq_col) ||
        !chisq_col %in% c("chisq", "chisq.scaled")) {
        stop("Invalid chisq_col; must be 'chisq' or 'chisq.scaled'.")
    }
    swain_col <- paste0(chisq_col, ".swain")
    pool_col <- if (isTRUE(use_swain) && swain_col %in% names(results)) {
        swain_col
    } else if (chisq_col %in% names(results)) {
        chisq_col
    } else {
        if (!isTRUE(use_swain) && swain_col %in% names(results)) {
            warning("Uncorrected column '", chisq_col, "' not found. Defaulting to '", swain_col, "'.")
        }
        swain_col
    }
    df_col <- if (chisq_col == "chisq.scaled") "df.scaled" else "df"
    if (!all(c(pool_col, df_col) %in% names(results))) {
        stop("Cannot pool: chi-square/df columns not found. Expected '", pool_col,
             "' and '", df_col, "'.")
    }
    list(chisq = pool_col, df = df_col, is_scaled = chisq_col == "chisq.scaled")
}

#' Validate optional pooled fit-index requests
#'
#' Stage B readiness validation for the `fit_indices` argument. The supported
#' optional index names are fixed by the API contract; unknown names are
#' rejected with an informative error. Requesting baseline-dependent indices
#' (`cfi`, `tli`, `cfi.robust`, `tli.robust`) requires per-cluster baseline
#' chi-square/df columns, which `cluster_fit()` collects only when
#' baseline-relative measures were requested; when the needed columns are
#' absent, an error with actionable guidance is raised. Robust indices
#' additionally require provenance (Stage D evaluates eligibility).
#'
#' @param fit_indices Character vector or NULL.
#' @param results The cluster_results input (used to check column availability).
#' @param for_lrt Logical. TRUE when called on a cluster_lrt object.
#'
#' @return NULL invisibly; errors on invalid requests.
#' @keywords internal
.validate_fit_indices <- function(fit_indices, results, for_lrt = FALSE) {
    if (is.null(fit_indices)) {
        return(invisible(NULL))
    }
    supported <- c(
        "rmsea.robust",
        "cfi", "tli",
        "cfi.robust", "tli.robust",
        "srmr.rms"
    )
    if (!is.character(fit_indices) || anyNA(fit_indices) || any(!nzchar(fit_indices))) {
        stop("fit_indices must be NULL or a character vector of index names.")
    }
    unknown <- setdiff(fit_indices, supported)
    if (length(unknown) > 0L) {
        stop(
            "Unknown fit_indices: ", paste(unknown, collapse = ", "), ". ",
            "Supported optional indices: ", paste(supported, collapse = ", "), "."
        )
    }
    if (for_lrt) {
        stop(
            "Optional fit_indices are not supported for cluster_lrt objects; ",
            "the pooled LRT RMSEA is based on the difference statistic and ",
            "optional absolute-fit indices do not apply."
        )
    }
    baseline_required <- c("cfi", "tli", "cfi.robust", "tli.robust")
    if (any(baseline_required %in% fit_indices)) {
        needed <- c("baseline.chisq", "baseline.df")
        missing_cols <- setdiff(needed, names(results))
        if (length(missing_cols) > 0L) {
            stop(
                "Cannot compute pooled CFI/TLI: baseline statistics are missing ",
                "(", paste(missing_cols, collapse = ", "), "). ",
                "Re-run cluster_fit() with fit_measures requesting a ",
                "baseline-relative index (e.g., fit_measures = c('chisq', 'df', ",
                "'pvalue', 'rmsea', 'cfi')) so the per-cluster baseline ",
                "chi-square and df are collected."
            )
        }
    }
    invisible(NULL)
}



#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.cluster_fit <- function(cluster_results, use_swain = TRUE,
                                           chisq_col = NULL, fit_indices = NULL, ...) {
    .validate_fit_indices(fit_indices, cluster_results)
    pooled <- pool_cluster_chisq.default(cluster_results, use_swain = use_swain,
                                          chisq_col = chisq_col)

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
            pooled$p.value <- pchisq(
                pooled[[pooled_chisq_col]],
                df = pooled$df,
                lower.tail = FALSE
            )

            if ("rmsea" %in% names(pooled) && !is.na(pooled$rmsea)) {
                # The default method already gated RMSEA on per-cluster
                # n_j validity for the same pooling cohort (a non-NA rmsea
                # here implies every retained n_j is finite and positive).
                pooled$rmsea <- .pooled_rmsea(
                    chisq = pooled[[pooled_chisq_col]],
                    df = pooled$df,
                    n = .pool_effective_n(pooled$n_total, pooled$n_clusters,
                                          attr(cluster_results, "likelihood")),
                    n_groups = pooled$n_clusters
                )
            }
        }
    }

    structure(
        pooled,
        class = c("cluster_fit_pooled", "data.frame"),
        n_clusters = pooled$n_clusters,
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
                                           chisq_col = NULL, fit_indices = NULL, ...) {
    .validate_fit_indices(fit_indices, cluster_results, for_lrt = TRUE)
    if (!is.null(chisq_col)) {
        stop("`chisq_col` is not supported for cluster_lrt objects; use NULL.")
    }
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

    valid <- is.finite(cluster_results[[chisq_col]]) & cluster_results[[chisq_col]] >= 0 &
        is.finite(cluster_results[[df_col]]) & cluster_results[[df_col]] > 0

    if (sum(valid) == 0) {
        stop("No valid clusters available for pooling.")
    }

    J <- sum(valid)
    global_chisq <- sum(cluster_results[[chisq_col]][valid])
    n_constrained <- attr(cluster_results, "n_constrained") %||% 0L
    global_df <- max(0, sum(cluster_results[[df_col]][valid]) - n_constrained)

    if ("n_j" %in% names(cluster_results)) {
        total_n <- sum(cluster_results[["n_j"]][valid])
    } else {
        total_n <- NA_real_
    }

    rmsea_n <- .pool_effective_n(total_n, J, attr(cluster_results, "likelihood"))

    result_df <- data.frame(
        n_clusters = J,
        chisq.diff.pooled = global_chisq,
        df = global_df,
        scaling.factor = NA_real_,
        p.value = if (global_df > 0) pchisq(global_chisq, df = global_df, lower.tail = FALSE) else NA_real_
    )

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
        result_df$n_total <- total_n
    }

    structure(
        result_df,
        class = c("cluster_fit_pooled", "data.frame"),
        n_clusters = J,
        chisq_col = "chisq.diff.pooled",
        df = global_df,
        adjust = attr(cluster_results, "adjust"),
        n_constrained = n_constrained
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
#' Looks for known chi-square columns. Prioritizes:
#' 1. Swain-corrected columns (chisq.scaled.swain, chisq.diff.swain, chisq.swain)
#' 2. Scaled columns (chisq.scaled, chisq.diff.pooled)
#' 3. Unscaled columns (chisq)
#'
#' @param df A data frame from pool_cluster_chisq().
#' @return Character string naming the chi-square column.
#' @keywords internal
.identify_chisq_col <- function(df) {
    candidates <- c(
        "chisq.scaled.swain", "chisq.diff.swain", "chisq.swain",
        "chisq.scaled", "chisq.diff.pooled",
        "chisq"
    )
    candidates <- candidates[candidates %in% names(df)]
    if (length(candidates) > 0L) {
        return(candidates[1L])
    }

    stop("Could not identify chi-square column in pooled results.")
}

# Compatibility with R < 4.4.0.
if (!exists("%||%", where = asNamespace("base"))) {
    `%||%` <- function(a, b) if (!is.null(a)) a else b
}
