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
#' @param fiml_sb_test Whether the local fit requires a mean structure even
#'   if the reference was fitted without one.
#'
#' @return A list with:
#'   * `pta`: The cleaned parameter table ready for fitting.
#'   * `run_do_fit`: Logical. If `FALSE`, use `do.fit = FALSE` (evaluating at estimates).
#'   * `int_idx`: Indices of intercept parameters in the parameter table.
#'   * `n_constrained`: Integer count of distinct pooled free parameters fixed to
#'     reference estimates and reused across clusters (for pooled df adjustment).
#' @keywords internal
.prepare_cluster_partable <- function(fit, constraint, vars, lv_names = NULL,
                                      fiml_sb_test = FALSE) {
    if (constraint != "none" && !isTRUE(lavaan::lavInspect(fit, "converged"))) {
        stop("Reference model did not converge; constrained fits require converged estimates.")
    }
    pta <- lavaan::partable(fit)

    if ("level" %in% names(pta)) {
        pta <- pta[pta$level == 1, ]
    }

    if (fiml_sb_test) {
        # A parameter table bypasses lavaan's syntax defaults. Supply any
        # missing intercept rows explicitly when inheriting a covariance-only
        # reference (or within-level block).
        missing_means <- setdiff(c(vars, lv_names), pta$lhs[pta$op == "~1"])
        if (length(missing_means)) {
            j <- seq_along(missing_means)
            ints <- pta[rep(1L, length(j)), , drop = FALSE]
            ints$id <- j + max(pta$id)
            ints$plabel <- paste0(".p", ints$id, ".")
            ints$lhs <- missing_means
            ints$op <- "~1"
            ints$rhs <- ints$label <- ""
            ints$user <- ints$exo <- ints$free <- 0L
            ints$ustart <- ints$start <- ints$est <- ints$se <- 0
            if ("lower" %in% names(ints)) ints$lower <- -Inf
            if ("upper" %in% names(ints)) ints$upper <- Inf
            pta <- rbind(pta, ints[, names(pta), drop = FALSE])
        }
    }

    orig_free <- pta$free
    count_parameters <- function(indices) {
        indices <- indices[orig_free[indices] > 0L]
        if (length(indices) == 0L) return(0L)
        keys <- paste0("free:", orig_free[indices])
        labeled <- nzchar(pta$label[indices])
        keys[labeled] <- paste0("label:", pta$label[indices][labeled])
        length(unique(keys))
    }

    # Cluster means remain local under every covariance constraint.
    int_idx <- which(pta$op == "~1" & pta$lhs %in% vars)

    if (fiml_sb_test) {
        # Retain explicit restrictions, but free automatically fixed means
        # such as the within-level intercepts in a multilevel reference.
        auto_fixed <- int_idx[pta$free[int_idx] == 0L & pta$user[int_idx] == 0L]
        pta$free[auto_fixed] <- max(pta$free) + seq_along(auto_fixed)
        pta$ustart[auto_fixed] <- NA_real_
    } else if (length(int_idx) > 0) {
        pta$free[int_idx] <- 1
        pta$ustart[int_idx] <- NA
    }

    run_do_fit <- TRUE

    n_constrained <- 0L
    free_latent_covariances <- function(idx) {
        if (!fiml_sb_test) return(rep.int(1L, length(idx)))
        # Preserve any existing ties for the eligibility guard; allocate
        # fresh IDs only for entries that this constraint level frees.
        ids <- pta$free[idx]
        fixed <- ids == 0L
        ids[fixed] <- max(pta$free) + seq_len(sum(fixed))
        ids
    }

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
            pta$free[lv_cov_idx] <- free_latent_covariances(lv_cov_idx)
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
                pta$free[lv_cov_idx] <- free_latent_covariances(lv_cov_idx)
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
            pta$free[lv_cov_idx] <- free_latent_covariances(lv_cov_idx)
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
    pta$free[free_idx] <- if (fiml_sb_test) {
        match(pta$free[free_idx], unique(pta$free[free_idx]))
    } else seq_along(free_idx)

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
