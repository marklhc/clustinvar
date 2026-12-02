#' Prepare cluster-level parameter table for per-cluster fitting
#'
#' Generalized wrapper that works with both
#' multilevel MCFA fits and single-level fits. For multilevel references it
#' keeps the within-level block.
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
#'   * `int_idx`: Indices of observed intercepts eligible for the local
#'     sample-mean plug-in when not refitting.
#'   * `n_constrained`: Integer count of distinct pooled free parameters fixed to
#'     reference estimates and reused across clusters (for pooled df adjustment).
#' @keywords internal
.prepare_cluster_partable <- function(fit, constraint, vars, lv_names = NULL,
                                      fiml_sb_test = FALSE) {
    if (constraint != "none" && !isTRUE(lavaan::lavInspect(fit, "converged"))) {
        stop("Reference model did not converge; constrained fits require converged estimates.")
    }
    pta <- lavaan::partable(fit)
    multilevel <- lavaan::lavInspect(fit, "nlevels") > 1L
    categorical <- lavaan::lavNames(fit, "ov.ord")
    if (constraint == "all" && length(categorical)) {
        stop('`constraint = "all"` is not supported for ordinal reference models.', call. = FALSE)
    }

    if (multilevel) {
        pta <- pta[pta$level == 1, ]
    }

    added_means <- integer(0)
    if (fiml_sb_test) {
        # A parameter table bypasses lavaan's syntax defaults. Supply any
        # missing intercept rows explicitly when inheriting a covariance-only
        # reference (or within-level block).
        missing_means <- setdiff(c(vars, lv_names), pta$lhs[pta$op == "~1"])
        if (length(missing_means)) {
            j <- seq_along(missing_means)
            added_means <- nrow(pta) + j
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

    # A multilevel reference allocates means to the between level. Free only
    # automatic continuous within-level zeros, or means just added for FIML.
    observed_means <- which(pta$op == "~1" & pta$lhs %in% setdiff(vars, categorical) &
                                pta$exo == 0L)
    auto_fixed <- observed_means[
        pta$free[observed_means] == 0L & pta$user[observed_means] == 0L &
            (multilevel | observed_means %in% added_means)
    ]
    pta$free[auto_fixed] <- max(pta$free) + seq_along(auto_fixed)
    pta$ustart[auto_fixed] <- NA_real_

    run_do_fit <- TRUE
    int_idx <- integer(0)

    n_constrained <- 0L
    release_latent_covariances <- function(idx) {
        # Loadings set the scale now, so drop automatic continuous
        # identification fixes, but keep user restrictions and existing ties.
        idx <- idx[pta$free[idx] == 0L & pta$user[idx] == 0L]
        if (length(categorical)) idx <- integer(0)
        pta$free[idx] <<- max(pta$free) + seq_along(idx)
        pta$ustart[idx] <<- NA_real_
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
            release_latent_covariances(lv_cov_idx)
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
                release_latent_covariances(lv_cov_idx)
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
            release_latent_covariances(lv_cov_idx)
        }

        n_constrained <- count_parameters(c(load_idx, resid_var_idx))

        pta$est <- pta$start <- pta$se <- NULL
    } else if (constraint == "all") {
        int_idx <- observed_means[pta$free[observed_means] > 0L]
        fixed_idx <- setdiff(seq_len(nrow(pta)), int_idx)
        n_constrained <- count_parameters(fixed_idx)

        # Retain restrictions on the local means. Equations involving only
        # fixed parameters are redundant at the reference estimates.
        constraints <- which(pta$op %in% c("==", "<", ">"))
        keys <- function(i) setdiff(c(pta$label[i], pta$plabel[i]), "")
        local_keys <- keys(int_idx)
        fixed_keys <- keys(fixed_idx)
        symbols <- lapply(constraints, function(i) {
            all.vars(str2lang(paste(pta$lhs[i], pta$op[i], pta$rhs[i])))
        })
        local <- vapply(symbols, function(x) any(x %in% local_keys), logical(1))
        shared_ids <- intersect(pta$free[int_idx], pta$free[fixed_idx])
        if (length(shared_ids) || length(intersect(local_keys, fixed_keys)) ||
            any(vapply(symbols[local], function(x) any(x %in% fixed_keys), logical(1)))) {
            stop('`constraint = "all"` cannot separate restrictions linking local intercepts ',
                 'to parameters fixed at the reference estimates.', call. = FALSE)
        }
        # Plugging in sample means is not a conditional optimum if intercepts
        # are fixed/tied or model terms also contribute to the implied means.
        mean_offset <- any(pta$op == "~") ||
            any(pta$op[fixed_idx] == "~1" & pta$est[fixed_idx] != 0)
        bounded_means <- any(is.finite(pta$lower[int_idx])) ||
            any(is.finite(pta$upper[int_idx]))
        run_do_fit <- length(int_idx) > 0L &&
            (length(int_idx) != length(observed_means) ||
                anyDuplicated(pta$free[int_idx]) > 0L || any(local) ||
                mean_offset || bounded_means)

        pta$start <- pta$est
        pta$ustart <- pta$est
        pta$free[fixed_idx] <- 0L
        if (run_do_fit) {
            pta$est <- pta$start <- pta$se <- NULL
            int_idx <- integer(0)
        }
        if (any(!local)) {
            keep <- setdiff(seq_len(nrow(pta)), constraints[!local])
            int_idx <- match(int_idx, keep)
            pta <- pta[keep, , drop = FALSE]
        }
    }

    if (constraint %in% c("loadings", "lv.variances", "residuals")) {
        # Fixing one member of a simple equality also fixes its tied peers.
        fixed <- which(orig_free > 0L & pta$free == 0L)
        peers <- which(pta$free > 0L & orig_free %in% orig_free[fixed])
        pta$ustart[peers] <- pta$ustart[fixed[match(orig_free[peers], orig_free[fixed])]]
        pta$free[peers] <- 0L
    }

    # lavaan's partable completion preserves shared IDs only in integer columns.
    pta$free <- as.integer(pta$free)
    free_idx <- which(pta$free > 0L)
    pta$free[free_idx] <- match(pta$free[free_idx], unique(pta$free[free_idx]))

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
