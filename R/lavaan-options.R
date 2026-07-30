#' Clean lavaan options for cluster-level fitting
#'
#' Extracts the option list from a fitted model and removes internal dot-prefixed
#' options that should not be passed to subsequent `lavaan()` calls.
#'
#' @param fit A fitted lavaan object.
#'
#' @return List of cleaned options (without dot-prefixed keys).
#' @keywords internal
.clean_lavaan_options <- function(fit) {
    lav_opts <- lavaan::lavInspect(fit, "options")
    lav_opts[!grepl("^\\.", names(lav_opts))]
}

#' Build fast-fit option list for cluster-level fitting
#'
#' When only fit measures are needed (not standard errors or other diagnostics),
#' these options speed up the fitting process significantly.
#'
#' @param fit_measures Character vector of requested fit measure names. Used to
#'   determine whether log-likelihood is required.
#'
#' @return List of fast-fit options for `lavaan()`.
#' @keywords internal
.fast_lavaan_options <- function(fit_measures) {
    fast_opts <- list(
        se = "none",
        check.gradient = FALSE,
        check.post = FALSE,
        check.vcov = FALSE,
        store.vcov = FALSE,
        warn = FALSE
    )

    # Omit log-likelihood if not requested (speeds up MLR fitting)
    if (!any(grepl("aic|bic|logl", fit_measures, ignore.case = TRUE))) {
        fast_opts$loglik <- FALSE
    }

    fast_opts
}
