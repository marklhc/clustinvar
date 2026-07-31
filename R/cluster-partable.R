#' Prepare cluster-level parameter table for per-cluster fitting
#'
#' Generalized version of `.prepare_within_partable()` that works with both
#' two-level MCFA fits (has a `level` column in the partable) and single-level
#' fits. If the partable has a `level` column, it filters to level == 1;
#' otherwise uses the whole table.
#'
#' @param fit A fitted lavaan object.
#' @param constraint One of `"none"`, `"loadings"`, or `"all"` indicating the
#'   level of invariance to impose. Must already be resolved to a single
#'   string (e.g. via `match.arg()` in the caller); this function does not
#'   perform argument matching itself.
#' @param vars Character vector of observed variable names.
#' @param lv_names Character vector of latent variable names, or `NULL`.
#'
#' @return A list with:
#'   * `pta`: The cleaned parameter table ready for fitting.
#'   * `run_do_fit`: Logical. If `FALSE`, use `do.fit = FALSE` (evaluating at estimates).
#'   * `int_idx`: Indices of intercept parameters in the parameter table.
#' @keywords internal
.prepare_cluster_partable <- function(fit, constraint, vars, lv_names = NULL) {
    # Extract partable from fit object
    pta <- lavaan::partable(fit)

    # Filter to within level if it's a two-level model; otherwise use as-is
    if ("level" %in% names(pta)) {
        pta <- pta[pta$level == 1, ]
    }

    # Prepare intercept indices for FIML bypass
    int_idx <- which(pta$op == "~1" & pta$lhs %in% vars)

    if (length(int_idx) > 0) {
        pta$free[int_idx] <- 1
        pta$ustart[int_idx] <- NA
    }

    # Apply constraint logic
    run_do_fit <- TRUE
    if (constraint == "none") {
        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "loadings") {
        load_idx <- which(pta$op == "=~")
        pta$free[load_idx] <- 0
        pta$ustart[load_idx] <- pta$est[load_idx]

        if (!is.null(lv_names) && length(lv_names) > 0) {
            lv_cov_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names
            )
            pta$free[lv_cov_idx] <- 1
            pta$ustart[lv_cov_idx] <- NA
        }

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "all") {
        # Use reference estimates directly without refitting
        pta$start <- pta$est
        run_do_fit <- FALSE
    }

    # Renumber free parameters for lavaan compatibility
    free_idx <- which(pta$free > 0)
    pta$free[free_idx] <- seq_along(free_idx)

    # Reset level/block/group to 1 for single-level fitting
    if ("level" %in% names(pta)) {
        pta$level <- pta$block <- pta$group <- 1
    } else {
        pta$group <- 1
    }

    list(
        pta = pta,
        run_do_fit = run_do_fit,
        int_idx = int_idx
    )
}

#' Prepare within-level parameter table for cluster-specific fitting
#'
#' Thin wrapper around `.prepare_cluster_partable()` for backward compatibility.
#' This is the original function name used in earlier versions of the package.
#'
#' @param fit A fitted lavaan multilevel CFA object.
#' @param constraint One of `"none"`, `"loadings"`, or `"all"` indicating the
#'   level of invariance to impose. Must already be resolved to a single
#'   string (e.g. via `match.arg()` in the caller); this function does not
#'   perform argument matching itself.
#' @param vars Character vector of observed variable names (level-1).
#' @param lv_names Character vector of latent variable names.
#'
#' @return A list with:
#'   * `pta_within`: The cleaned within-level parameter table ready for fitting.
#'   * `run_do_fit`: Logical. If `FALSE`, use `do.fit = FALSE` (evaluating at MCFA estimates).
#'   * `int_idx`: Indices of intercept parameters in the parameter table.
#' @keywords internal
.prepare_within_partable <- function(fit, constraint, vars, lv_names) {
    res <- .prepare_cluster_partable(fit, constraint, vars, lv_names)
    # Preserve original return name for any downstream callers
    res$pta_within <- res$pta
    res[["pta"]] <- NULL
    res
}
