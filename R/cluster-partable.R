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
    if (constraint != "none" && !isTRUE(lavaan::lavInspect(fit, "converged"))) {
        stop("Reference model did not converge; constrained fits require converged estimates.")
    }
    pta <- lavaan::partable(fit)

    if ("level" %in% names(pta)) {
        pta <- pta[pta$level == 1, ]
    }

    orig_free <- pta$free
    count_parameters <- function(indices) {
        indices <- indices[orig_free[indices] > 0L]
        keys <- paste0("free:", orig_free[indices])
        labeled <- nzchar(pta$label[indices])
        keys[labeled] <- paste0("label:", pta$label[indices][labeled])
        length(unique(keys))
    }

    # Cluster means remain local under every covariance constraint.
    int_idx <- which(pta$op == "~1" & pta$lhs %in% vars)

    if (length(int_idx) > 0) {
        pta$free[int_idx] <- 1
        pta$ustart[int_idx] <- NA
    }

    run_do_fit <- TRUE

    n_constrained <- 0L

    if (constraint == "none") {
        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "loadings") {
        load_idx <- which(pta$op == "=~")
        pta$free[load_idx] <- 0
        pta$ustart[load_idx] <- pta$est[load_idx]

        n_constrained <- count_parameters(load_idx)

        if (!is.null(lv_names) && length(lv_names) > 0) {
            lv_cov_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names
            )
            pta$free[lv_cov_idx] <- 1
            pta$ustart[lv_cov_idx] <- NA
        }

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "lv.variances") {
        load_idx <- which(pta$op == "=~")
        pta$free[load_idx] <- 0
        pta$ustart[load_idx] <- pta$est[load_idx]

        if (!is.null(lv_names) && length(lv_names) > 0) {
            lv_var_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names &
                pta$lhs == pta$rhs
            )
            pta$free[lv_var_idx] <- 0
            pta$ustart[lv_var_idx] <- pta$est[lv_var_idx]

            lv_cov_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names &
                pta$rhs %in% lv_names & pta$lhs != pta$rhs
            )
            if (length(lv_cov_idx) > 0) {
                pta$free[lv_cov_idx] <- 1
                pta$ustart[lv_cov_idx] <- NA
            }
        }

        lv_var_idx <- which(pta$op == "~~" & pta$lhs %in% lv_names & pta$lhs == pta$rhs)
        n_constrained <- count_parameters(c(load_idx, lv_var_idx))

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "residuals") {
        load_idx <- which(pta$op == "=~")
        pta$free[load_idx] <- 0
        pta$ustart[load_idx] <- pta$est[load_idx]

        resid_var_idx <- which(
            pta$op == "~~" & pta$lhs %in% vars & pta$lhs == pta$rhs
        )
        pta$free[resid_var_idx] <- 0
        pta$ustart[resid_var_idx] <- pta$est[resid_var_idx]

        if (!is.null(lv_names) && length(lv_names) > 0) {
            lv_cov_idx <- which(
                pta$op == "~~" & pta$lhs %in% lv_names
            )
            pta$free[lv_cov_idx] <- 1
            pta$ustart[lv_cov_idx] <- NA
        }

        n_constrained <- count_parameters(c(load_idx, resid_var_idx))

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "all") {
        pta$start <- pta$est
        pta$ustart <- pta$est
        run_do_fit <- FALSE
        fixed_idx <- setdiff(seq_len(nrow(pta)), int_idx)
        n_constrained <- count_parameters(fixed_idx)
        pta$free[fixed_idx] <- 0L
    }

    free_idx <- which(pta$free > 0)
    pta$free[free_idx] <- seq_along(free_idx)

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
