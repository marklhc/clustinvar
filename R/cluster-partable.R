#' Prepare cluster-level parameter table for per-cluster fitting
#'
#' Generalized wrapper that works with both
#' two-level MCFA fits (has a `level` column in the partable) and single-level
#' fits. If the partable has a `level` column, it filters to level == 1;
#' otherwise uses the whole table.
#'
#' @param fit A fitted lavaan object.
#' @param constraint One of `"none"`, `"loadings"`, `"lv.variances"`, `"residuals"`, or `"all"` indicating the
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
#'   * `n_constrained`: Integer count of distinct pooled free parameters fixed to
#'     reference estimates and reused across clusters (for pooled df adjustment).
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

    # Save original free parameter indices before any modifications.
    # We need these for counting distinct constrained parameters, since
    # the constraint logic zeroes out free values which would make
    # post-hoc counting return 0.
    orig_free <- pta$free

    # Count of distinct pooled free parameters fixed to reference estimates
    # and reused across clusters (for pooled df adjustment).
    n_constrained <- 0L

    if (constraint == "none") {
        pta$est <- pta$start <- pta$se <- NULL
        # n_constrained stays 0
    } else if (constraint == "loadings") {
        load_idx <- which(pta$op == "=~")
        pta$free[load_idx] <- 0
        pta$ustart[load_idx] <- pta$est[load_idx]

        # Count distinct free loading parameters from reference model (excludes marker with free == 0)
        if (any(load_idx)) {
            n_constrained <- length(unique(orig_free[load_idx][orig_free[load_idx] > 0]))
        }

        if (!is.null(lv_names) && length(lv_names) > 0) {
            lv_cov_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names
            )
            pta$free[lv_cov_idx] <- 1
            pta$ustart[lv_cov_idx] <- NA
        }

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "lv.variances") {
        # Fix loadings to MCFA estimates (same as "loadings")
        load_idx <- which(pta$op == "=~")
        pta$free[load_idx] <- 0
        pta$ustart[load_idx] <- pta$est[load_idx]

        if (!is.null(lv_names) && length(lv_names) > 0) {
            # Fix latent VARIANCES to MCFA estimates
            lv_var_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names &
                pta$lhs == pta$rhs
            )
            pta$free[lv_var_idx] <- 0
            pta$ustart[lv_var_idx] <- pta$est[lv_var_idx]

            # Free latent COVARIANCES (allow to vary across clusters)
            lv_cov_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names &
                pta$rhs %in% lv_names & pta$lhs != pta$rhs
            )
            if (length(lv_cov_idx) > 0) {
                pta$free[lv_cov_idx] <- 1
                pta$ustart[lv_cov_idx] <- NA
            }
        }

        # Count constrained params: distinct free loadings + distinct free latent variances
        constrained_ids <- integer(0)
        if (any(load_idx)) {
            constrained_ids <- c(constrained_ids, orig_free[load_idx][orig_free[load_idx] > 0])
        }
        # Add distinct free latent variance parameters estimated in reference model
        if (!is.null(lv_names) && length(lv_names) > 0) {
            lv_var_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names &
                pta$lhs == pta$rhs & orig_free > 0
            )
            constrained_ids <- c(constrained_ids, orig_free[lv_var_idx])
        }
        n_constrained <- length(unique(constrained_ids))

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "residuals") {
        # Fix loadings to MCFA estimates (same as "loadings")
        load_idx <- which(pta$op == "=~")
        pta$free[load_idx] <- 0
        pta$ustart[load_idx] <- pta$est[load_idx]

        # Fix residual (unique) variances to MCFA estimates
        resid_var_idx <- which(
            pta$op == "~~" & pta$lhs %in% vars & pta$lhs == pta$rhs
        )
        pta$free[resid_var_idx] <- 0
        pta$ustart[resid_var_idx] <- pta$est[resid_var_idx]

        # Free latent variances/covariances (same as "loadings")
        if (!is.null(lv_names) && length(lv_names) > 0) {
            lv_cov_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names
            )
            pta$free[lv_cov_idx] <- 1
            pta$ustart[lv_cov_idx] <- NA
        }

        # Count constrained params: distinct free loadings + distinct free residual variances
        constrained_ids <- integer(0)
        if (any(load_idx)) {
            constrained_ids <- c(constrained_ids, orig_free[load_idx][orig_free[load_idx] > 0])
        }
        # Add distinct free residual variance parameters estimated in reference model
        if (any(resid_var_idx)) {
            constrained_ids <- c(constrained_ids, orig_free[resid_var_idx][orig_free[resid_var_idx] > 0])
        }
        n_constrained <- length(unique(constrained_ids))

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "all") {
        # Use reference estimates directly without refitting
        pta$start <- pta$est
        run_do_fit <- FALSE
        # Count all distinct free within-level parameters, excluding intercepts
        # (intercepts are re-injected per cluster and are not pooled)
        non_int <- rep(TRUE, nrow(pta))
        non_int[int_idx] <- FALSE
        n_constrained <- length(unique(pta$free[pta$free > 0 & non_int]))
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
        int_idx = int_idx,
        n_constrained = n_constrained
    )
}
