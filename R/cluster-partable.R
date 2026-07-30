#' Prepare within-level parameter table for cluster-specific fitting
#'
#' Given a fitted MCFA model, prepares the within-level parameter table and
#' applies constraint logic based on the requested invariance level.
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
    # Extract within-level partable
    pta <- lavaan::partable(fit)
    pta_within <- pta[pta$level == 1, ]

    # Prepare intercept indices for FIML bypass
    int_idx <- which(pta_within$op == "~1" & pta_within$lhs %in% vars)

    if (length(int_idx) > 0) {
        pta_within$free[int_idx] <- 1
        pta_within$ustart[int_idx] <- NA
    }

    # Apply constraint logic
    run_do_fit <- TRUE
    if (constraint == "none") {
        pta_within$est <- pta_within$start <- pta_within$se <- NULL
    } else if (constraint == "loadings") {
        load_idx <- which(pta_within$op == "=~")
        pta_within$free[load_idx] <- 0
        pta_within$ustart[load_idx] <- pta_within$est[load_idx]

        lv_cov_idx <- which(
            pta_within$op == "~~" & pta_within$lhs %in% lv_names
        )
        pta_within$free[lv_cov_idx] <- 1
        pta_within$ustart[lv_cov_idx] <- NA

        pta_within$est <- pta_within$start <- pta_within$se <- NULL
    } else if (constraint == "all") {
        # Use MCFA estimates directly without refitting
        pta_within$start <- pta_within$est
        run_do_fit <- FALSE
    }

    # Renumber free parameters for lavaan compatibility
    free_idx <- which(pta_within$free > 0)
    pta_within$free[free_idx] <- seq_along(free_idx)
    pta_within$level <- pta_within$block <- pta_within$group <- 1

    list(
        pta_within = pta_within,
        run_do_fit = run_do_fit,
        int_idx = int_idx
    )
}
