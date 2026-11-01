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
#' @param fit_indices Character or NULL. Optional pooled fit indices to compute.
#'   Supported names: `"cfi"` and `"tli"` (computed from pooled target and
#'   baseline totals, honoring the `use_swain` selection with a separate,
#'   model-specific baseline Swain factor), and `"srmr.rms"` (a sample-size-weighted
#'   RMS summary of per-cluster SRMR). `"rmsea.robust"`, `"cfi.robust"`, and
#'   `"tli.robust"` are reserved for a later stage and currently produce `NA`
#'   with a diagnostic. `cluster_lrt` objects reject `fit_indices` entirely.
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
#' Pooled CFI/TLI are computed from pooled target and baseline totals over the
#' same included cluster IDs (not by averaging per-cluster CFI/TLI values):
#' `CFI = 1 - max(T - D, 0) / max(T - D, T0 - D0, 0)` (CFI is 1 when the
#' denominator is zero) and `TLI = 1 - ((T - D)/D) / ((T0 - D0)/D0)` (TLI is
#' `NA` when a required df or the baseline ratio denominator is nonpositive or
#' undefined, and is not truncated to the interval from 0 to 1). When `use_swain = TRUE` and the
#' selected statistic is Swain-corrected, target and baseline Swain factors are
#' computed separately (model-specific: they depend on each model's df, the
#' cluster sample sizes, and P); the baseline target-model factor is never
#' reused. `cfi` and `tli` require per-cluster `baseline.chisq` and
#' `baseline.df` columns (collected by [cluster_fit()] when baseline-relative
#' measures were requested) and `n_j` sample sizes. `srmr.rms` is a
#' sample-size-weighted residual summary, `sqrt(sum(w_j * srmr_j^2) /
#' sum(w_j))` with `w_j = n_j - 1` under Wishart and `w_j = n_j` under normal
#' likelihood; it is not automatically the conventional multilevel
#' SRMR-within and is computed over its own cohort of clusters with finite,
#' nonnegative SRMR values.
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
#'   * Optional columns requested via `fit_indices`: `cfi`, `tli`, `srmr.rms`
#'     (and reserved robust names as `NA` with diagnostics).
#'
#' When called on a `cluster_fit` or `cluster_lrt` object, the result has class
#' `"cluster_fit_pooled"` and metadata attributes. When `fit_indices` are
#' requested, the result also carries `fit_index_methods` (how each index was
#' computed) and `fit_index_notes` (why an unavailable index is `NA`) named
#' attributes.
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

    result_df <- .apply_stage_c_indices(
        cluster_results, result_df, fit_indices, columns, use_swain
    )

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
#' Stage B/C validation for the `fit_indices` argument. The supported
#' optional index names are fixed by the API contract; unknown names are
#' rejected with an informative error. Requesting `cfi` or `tli` requires
#' per-cluster baseline chi-square/df columns, which `cluster_fit()` collects
#' only when baseline-relative measures were requested; when the needed
#' columns are absent, an error with actionable guidance is raised. The
#' reserved robust indices (`rmsea.robust`, `cfi.robust`, `tli.robust`) pass
#' validation and return `NA` columns with diagnostics (Stage D evaluates
#' eligibility).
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
    baseline_required <- c("cfi", "tli")
    if (any(baseline_required %in% fit_indices)) {
        # Scaled-family frames may carry only the scaled baseline pair; the
        # raw pair is required otherwise. (Real cluster_fit() results always
        # inject both families.)
        has_scaled_baseline <- all(c(
            "baseline.chisq.scaled", "baseline.df.scaled"
        ) %in% names(results))
        needed <- if (has_scaled_baseline) {
            character(0)
        } else {
            c("baseline.chisq", "baseline.df")
        }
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

# Stage C: pooled CFI/TLI and weighted-RMS SRMR ----------------------------

# Order fit_indices consistently for column/method/note bookkeeping.
.stage_c_index_order <- c("rmsea.robust", "cfi", "tli", "cfi.robust", "tli.robust", "srmr.rms")

#' Compute pooled CFI/TLI from pooled target and baseline totals
#'
#' Gate 0 approved formulas (boundary conventions included):
#' `CFI = 1 - max(T - D, 0) / max(T - D, T0 - D0, 0)` with CFI = 1 when the
#' denominator is zero; `TLI = 1 - ((T - D)/D) / ((T0 - D0)/D0)` with TLI = NA
#' when a required df or the baseline excess-ratio denominator is nonpositive
#' or undefined. TLI is not truncated.
#'
#' @param T_pooled Pooled target statistic.
#' @param D_pooled Pooled target df (positive).
#' @param T0_pooled Pooled baseline statistic.
#' @param D0_pooled Pooled baseline df (positive).
#'
#' @return A list with `cfi` and `tli` values (possibly NA).
#' @keywords internal
.pooled_cfi_tli <- function(T_pooled, D_pooled, T0_pooled, D0_pooled) {
    invalid <- !is.finite(T_pooled) || !is.finite(D_pooled) ||
        !is.finite(T0_pooled) || !is.finite(D0_pooled) ||
        T_pooled < 0 || T0_pooled < 0 || D_pooled <= 0 || D0_pooled <= 0
    if (invalid) {
        return(list(cfi = NA_real_, tli = NA_real_))
    }

    excess <- T_pooled - D_pooled
    excess0 <- T0_pooled - D0_pooled

    cfi_den <- max(excess, excess0, 0)
    cfi <- if (cfi_den == 0) {
        1
    } else {
        1 - max(excess, 0) / cfi_den
    }

    # TLI denominator is the baseline excess-ratio (T0 - D0)/D0; it is
    # nonpositive/undefined exactly when excess0 <= 0 (D0 > 0 is enforced).
    tli <- if (excess0 <= 0) NA_real_ else 1 - (excess / D_pooled) / (excess0 / D0_pooled)

    list(cfi = cfi, tli = tli)
}

#' Compute the sample-size-weighted RMS summary of per-cluster SRMR
#'
#' `sqrt(sum(w_j * srmr_j^2) / sum(w_j))` over a cohort of clusters with
#' finite, nonnegative SRMR values and positive finite weights.
#'
#' @param srmr Numeric vector of per-cluster SRMR values (may contain NA).
#' @param w Numeric vector of weights (same length as `srmr`).
#'
#' @return A list with `value` (the RMS summary or NA) and `n_used` (number
#'   of values entering the summary).
#' @keywords internal
.srmr_rms_summary <- function(srmr, w) {
    usable <- is.finite(srmr) & srmr >= 0 & is.finite(w) & w > 0
    n_used <- sum(usable)
    if (n_used == 0L) {
        return(list(value = NA_real_, n_used = 0L))
    }
    list(
        value = sqrt(sum(w[usable] * srmr[usable]^2) / sum(w[usable])),
        n_used = n_used
    )
}

#' Compute Stage C pooled indices for a cluster_fit-shaped input
#'
#' Matches target and baseline cohorts on cluster IDs (rows with finite target
#' AND baseline statistics/df AND valid n_j), pools the totals over that
#' matched cohort, and applies the selected-statistic Swain convention: when
#' `use_swain` is active and Swain-corrected columns exist, the corrected
#' target and baseline columns are used as-is (they were corrected once
#' per cluster); no factor is reapplied. The pooled target df D is the cohort
#' df sum minus `n_con` (the caller's `n_constrained` adjustment, which is a
#' global count of shared parameters and therefore applies to any cohort of
#' the same constrained fits).
#'
#' @param results A data frame with columns `cluster`, `n_j`, the selected
#'   target chi-square/df columns (base and, optionally, `.swain`), and
#'   `baseline.chisq`/`baseline.df` (plus Swain-corrected baseline columns
#'   when available).
#' @param chisq_col The selected base chi-square column ("chisq" or
#'   "chisq.scaled").
#' @param use_swain Logical. Whether Swain-corrected statistics are selected.
#' @param n_con Integer. Number of pooled parameters to subtract from the
#'   cohort target df (the `n_constrained` adjustment; 0 for unconstrained).
#' @param P Number of observed variables (required to compute the baseline
#'   Swain factor when a Swain-corrected target column is selected).
#' @param is_wishart Logical. TRUE when the Wishart likelihood is in effect
#'   (the baseline Swain factor then uses `n_j - 1` as the effective sample
#'   size).
#'
#' @return A list with:
#'   * `cfi`, `tli`: pooled values or NA with a `note` explaining NA results.
#'   * `methods`, `notes`: named character vectors keyed by requested index.
#' @keywords internal
.compute_pooled_cfi_tli <- function(results, chisq_col, use_swain, n_con = 0L,
                                    P = NULL, is_wishart = FALSE) {
    notes <- character(0)
    methods <- character(0)

    df_col <- if (chisq_col == "chisq.scaled") "df.scaled" else "df"
    target_col <- chisq_col
    # Family matching: the baseline must use the same statistic family as the
    # target (raw baseline for the unscaled family, scaled baseline columns
    # for the scaled family). Never mix raw and scaled families.
    baseline_target_col <- if (chisq_col == "chisq.scaled" &&
        "baseline.chisq.scaled" %in% names(results)) {
        "baseline.chisq.scaled"
    } else {
        "baseline.chisq"
    }
    baseline_df_col <- if (chisq_col == "chisq.scaled" &&
        "baseline.df.scaled" %in% names(results)) {
        "baseline.df.scaled"
    } else {
        "baseline.df"
    }
    # Swain selection: the target `.swain` column was already corrected once
    # per cluster at cluster_fit() time. The baseline chi-square is NOT
    # corrected, so its model-specific baseline Swain factor is computed here
    # (needs P; Gate 0: target and baseline factors are model-specific).
    apply_baseline_swain <- FALSE
    if (isTRUE(use_swain)) {
        swain_col <- paste0(chisq_col, ".swain")
        if (swain_col %in% names(results)) {
            target_col <- swain_col
            apply_baseline_swain <- TRUE
        }
    }

    # Cohort: finite target chisq/df AND baseline chisq/df AND valid n_j.
    required <- c(target_col, df_col, baseline_target_col, baseline_df_col, "n_j")
    ok <- rep(TRUE, nrow(results))
    for (col in required) {
        ok <- ok & is.finite(results[[col]])
    }
    ok <- ok & results[[df_col]] > 0 & results[[baseline_df_col]] > 0 &
        results[[target_col]] >= 0 & results[[baseline_target_col]] >= 0 &
        results[["n_j"]] > 0

    if (!any(ok)) {
        note <- paste(
            "No clusters have complete, finite target and baseline",
            "chi-square/df with positive df and n_j; pooled CFI/TLI unavailable."
        )
        notes <- c(notes, cfi = note, tli = note)
        return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
    }

    cohort <- results[ok, , drop = FALSE]
    n_j <- cohort[["n_j"]]
    df_t <- cohort[[df_col]]
    df_b <- cohort[[baseline_df_col]]
    T_vec <- cohort[[target_col]]
    T0_vec <- cohort[[baseline_target_col]]

    # Family-consistent totals: for the scaled family, the omnibus pooling
    # reconstructs raw statistics per cluster and divides by the df-weighted
    # mean scaling factor; CFI/TLI totals follow the same convention so the
    # incremental indices are consistent with the pooled omnibus statistic.
    scaled_family <- chisq_col == "chisq.scaled"
    T_scale <- T0_scale <- NA_real_
    if (scaled_family) {
        missing_scaled <- setdiff(
            c("chisq.scaling.factor", "baseline.chisq.scaling.factor"),
            names(results)
        )
        if (length(missing_scaled) > 0L) {
            note <- paste0(
                "Pooled CFI/TLI unavailable: the scaled family requires ",
                "per-cluster target and baseline scaling factors (missing: ",
                paste(missing_scaled, collapse = ", "),
                "). Re-run cluster_fit() requesting the baseline-relative ",
                "measures so the baseline scaling factor is collected."
            )
            notes <- c(notes, cfi = note, tli = note)
            return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
        }
        c_t <- results[["chisq.scaling.factor"]][ok]
        c_b <- results[["baseline.chisq.scaling.factor"]][ok]
        if (!all(is.finite(c_t) & c_t > 0) || !all(is.finite(c_b) & c_b > 0)) {
            note <- paste(
                "Pooled CFI/TLI unavailable: the scaled family requires finite,",
                "positive target and baseline scaling factors."
            )
            notes <- c(notes, cfi = note, tli = note)
            return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
        }
        D_t_sum <- sum(df_t)
        D_b_sum <- sum(df_b)
        T_scale <- if (D_t_sum > 0) sum(c_t * df_t) / D_t_sum else NA_real_
        T0_scale <- if (D_b_sum > 0) sum(c_b * df_b) / D_b_sum else NA_real_
        if (is.na(T_scale) || is.na(T0_scale) || T_scale <= 0 || T0_scale <= 0) {
            note <- paste(
                "Pooled CFI/TLI unavailable: the pooled scaling factors are",
                "invalid (nonpositive df or scaling factors)."
            )
            notes <- c(notes, cfi = note, tli = note)
            return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
        }
    }

    method_label <- paste0("pooled totals (", target_col, " over matched baseline cohort)")

    if (apply_baseline_swain) {
        # The target column is already Swain-corrected; compute the SEPARATE
        # baseline factor now from the baseline dfs (model-specific; the
        # target factor is never reused). Requires P.
        if (is.null(P)) {
            note <- paste(
                "Swain-selected pooled CFI/TLI unavailable: the number of",
                "observed variables (P) is required to compute the",
                "model-specific baseline Swain factor."
            )
            notes <- c(notes, cfi = note, tli = note)
            return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
        }
        c_baseline <- .swain_correction_factor(
            cohort[[baseline_df_col]], n_j, P, n_minus = is_wishart
        )
        if (anyNA(c_baseline)) {
            note <- paste(
                "Baseline Swain factors are NA for some cohort clusters",
                "(invalid df/n_j/P inputs); pooled Swain-selected CFI/TLI",
                "unavailable."
            )
            notes <- c(notes, cfi = note, tli = note)
            return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
        }
        T0_vec <- T0_vec * c_baseline
        method_label <- paste0(
            "pooled Swain-corrected totals (target ", target_col,
            " corrected per cluster; separate model-specific baseline Swain factor; ",
            if (isTRUE(is_wishart)) "n_j - 1" else "n_j",
            " effective sample size)"
        )
    } else {
        if (isTRUE(use_swain)) {
            method_label <- paste0(method_label, " (uncorrected: no Swain columns available)")
        }
    }

    T_pooled <- sum(T_vec)
    T0_pooled <- sum(T0_vec)
    if (scaled_family) {
        # Reconstruct the df-weighted scaled totals exactly like the omnibus
        # scaled pooling: sum(raw) / df-weighted mean scaling factor.
        T_pooled <- sum(T_vec * c_t) / T_scale
        T0_pooled <- sum(T0_vec * c_b) / T0_scale
    }
    D_final <- sum(df_t) - n_con
    D0_final <- sum(df_b)
    # When the caller adjusted the target df (n_constrained), the baseline df
    # is left unadjusted: the baseline independence model shares no pooled
    # parameters, so no subtraction applies to D0.
    vals <- .pooled_cfi_tli(T_pooled, D_final, T0_pooled, D0_final)
    methods <- c(cfi = method_label, tli = method_label)
    if (is.na(vals$cfi)) {
        notes <- c(notes, cfi = paste(
            "Pooled CFI is NA: the cohort target df is nonpositive after the",
            "n_constrained adjustment, or pooled totals/df are invalid."
        ))
    }
    if (is.na(vals$tli)) {
        note <- paste(
            "Pooled TLI is NA: the baseline excess ratio (T0 - D0)/D0 is",
            "nonpositive or undefined (including a zero baseline excess)."
        )
        notes <- c(notes, tli = note)
    }
    list(cfi = vals$cfi, tli = vals$tli, methods = methods, notes = notes)
}

#' Attach Stage C optional indices to a pooled result
#'
#' Computes the requested optional indices (pooled CFI/TLI, weighted-RMS SRMR)
#' and attaches `fit_index_methods` / `fit_index_notes` attributes. Reserved
#' robust names (`rmsea.robust`, `cfi.robust`, `tli.robust`) produce NA
#' columns with diagnostics (Stage D implements them).
#'
#' @param cluster_results The original input (cluster_fit or data frame).
#' @param pooled The pooled one-row data frame built so far (its `df` already
#'   includes the caller's n_constrained adjustment for cluster_fit objects).
#' @param fit_indices Character vector of requested optional indices (may be
#'   NULL or empty).
#' @param columns Output of `.pool_chisq_columns()` for the selected
#'   chi-square/df columns.
#' @param use_swain Logical as passed to `pool_cluster_chisq()`.
#' @param is_lrt Logical. TRUE for cluster_lrt inputs (indices are rejected
#'   earlier; this is a safety net).
#'
#' @return The pooled data frame with optional index columns and attributes
#'   added (returned unchanged when no indices are requested).
#' @keywords internal
.apply_stage_c_indices <- function(cluster_results, pooled, fit_indices,
                                   columns, use_swain, is_lrt = FALSE) {
    if (is.null(fit_indices) || length(fit_indices) == 0L || is_lrt) {
        return(pooled)
    }

    requested <- unique(fit_indices)
    requested <- .stage_c_index_order[.stage_c_index_order %in% requested]

    methods <- character(0)
    notes <- character(0)

    likelihood <- attr(cluster_results, "likelihood")
    is_wishart <- !identical(likelihood, "normal")
    P <- attr(cluster_results, "P")

    # --- pooled CFI/TLI ---
    if (any(c("cfi", "tli") %in% requested)) {
        # Scaled-family frames may carry only the scaled baseline pair;
        # the raw pair is required otherwise. (Real cluster_fit() results
        # always inject both families.)
        has_scaled_baseline <- all(c(
            "baseline.chisq.scaled", "baseline.df.scaled"
        ) %in% names(cluster_results))
        has_baseline <- if (has_scaled_baseline) {
            TRUE
        } else {
            all(c("baseline.chisq", "baseline.df") %in% names(cluster_results))
        }
        if (!has_baseline) {
            note <- paste(
                "Pooled CFI/TLI unavailable: baseline statistics are missing. ",
                "Re-run cluster_fit() with fit_measures requesting a ",
                "baseline-relative index (e.g., fit_measures = c('chisq', 'df', ",
                "'pvalue', 'rmsea', 'cfi')) so the per-cluster baseline ",
                "chi-square and df are collected."
            )
            if ("cfi" %in% requested) {
                pooled$cfi <- NA_real_
                notes[["cfi"]] <- note
            }
            if ("tli" %in% requested) {
                pooled$tli <- NA_real_
                notes[["tli"]] <- note
            }
        } else {
            # Pass the BASE chi-square column; .compute_pooled_cfi_tli performs
            # its own Swain-pair selection (columns$chisq may already be the
            # selected `.swain` column when use_swain is active). The pooled
            # target df is computed inside from the matched cohort minus the
            # n_constrained adjustment (a global count of shared parameters).
            base_chisq_col <- sub("\\.swain$", "", columns$chisq)
            n_con <- attr(cluster_results, "n_constrained") %||% 0L
            res <- .compute_pooled_cfi_tli(
                cluster_results, base_chisq_col, use_swain,
                n_con = n_con, P = P, is_wishart = is_wishart
            )
            if ("cfi" %in% requested) {
                pooled$cfi <- res$cfi
                if ("cfi" %in% names(res$methods)) methods[["cfi"]] <- res$methods[["cfi"]]
                if ("cfi" %in% names(res$notes)) notes[["cfi"]] <- res$notes[["cfi"]]
            }
            if ("tli" %in% requested) {
                pooled$tli <- res$tli
                if ("tli" %in% names(res$methods)) methods[["tli"]] <- res$methods[["tli"]]
                if ("tli" %in% names(res$notes)) notes[["tli"]] <- res$notes[["tli"]]
            }
        }
    }

    # --- srmr.rms ---
    if ("srmr.rms" %in% requested) {
        if ("srmr" %in% names(cluster_results)) {
            srmr <- cluster_results[["srmr"]]
            n_j <- cluster_results[["n_j"]]
            w <- if (is_wishart) n_j - 1 else n_j
            summ <- .srmr_rms_summary(srmr, w)
            pooled$srmr.rms <- summ$value
            methods[["srmr.rms"]] <- paste0(
                "sample-size-weighted RMS of per-cluster srmr (w_j = ",
                if (is_wishart) "n_j - 1" else "n_j",
                ", ", summ$n_used, " of ", nrow(cluster_results), " clusters used)"
            )
            if (is.na(summ$value)) {
                notes[["srmr.rms"]] <- paste(
                    "srmr.rms is NA: no clusters have finite, nonnegative srmr",
                    "values with positive finite weights."
                )
            } else if (summ$n_used < nrow(cluster_results)) {
                notes[["srmr.rms"]] <- sprintf(
                    "srmr.rms uses %d of %d clusters (excludes missing/nonfinite/invalid srmr or weights).",
                    summ$n_used, nrow(cluster_results)
                )
            }
        } else {
            pooled$srmr.rms <- NA_real_
            notes[["srmr.rms"]] <- paste(
                "srmr.rms is NA: no per-cluster 'srmr' column is available. ",
                "Re-run cluster_fit() with 'srmr' in fit_measures."
            )
        }
    }

    # --- reserved robust indices (Stage D) ---
    reserved <- intersect(requested, c("rmsea.robust", "cfi.robust", "tli.robust"))
    for (idx in reserved) {
        pooled[[idx]] <- NA_real_
        notes[[idx]] <- paste0(
            idx, " is not computed yet; robust pooled indices are planned for a later stage."
        )
    }

    if (length(methods) > 0L) {
        attr(pooled, "fit_index_methods") <- methods
    }
    if (length(notes) > 0L) {
        attr(pooled, "fit_index_notes") <- notes
    }
    pooled
}



#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.cluster_fit <- function(cluster_results, use_swain = TRUE,
                                           chisq_col = NULL, fit_indices = NULL, ...) {
    .validate_fit_indices(fit_indices, cluster_results)
    pooled <- pool_cluster_chisq.default(cluster_results, use_swain = use_swain,
                                         chisq_col = chisq_col, fit_indices = NULL)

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
            if ("cfi" %in% names(pooled)) {
                pooled$cfi <- NA_real_
            }
            if ("tli" %in% names(pooled)) {
                pooled$tli <- NA_real_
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

    # Stage C indices use the FINAL adjusted df (D includes the
    # n_constrained subtraction) and the full requested index set.
    columns <- .pool_chisq_columns(cluster_results, use_swain, chisq_col)
    pooled <- .apply_stage_c_indices(
        cluster_results, pooled, fit_indices, columns, use_swain
    )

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

    # Identify optional fit indices present in the result (NA values shown
    # as "unavailable" in the header; notes are printed after the table).
    index_cols <- intersect(
        c("cfi", "tli", "cfi.robust", "tli.robust", "rmsea.robust", "srmr.rms"),
        names(x)
    )
    for (idx in index_cols) {
        val <- x[[idx]]
        if (length(val) == 1L && is.na(val)) {
            header_parts <- paste0(header_parts, ", ", idx, " = NA")
        } else {
            header_parts <- paste0(
                header_parts, ", ", idx, " = ",
                format(val, digits = digits, scientific = FALSE)
            )
        }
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

    notes <- attr(x, "fit_index_notes")
    if (!is.null(notes) && length(notes) > 0L) {
        cat("\nFit-index notes:\n")
        for (i in seq_along(notes)) {
            cat(sprintf("  - %s: %s\n", names(notes)[i], notes[i]))
        }
    }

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
