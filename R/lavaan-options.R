#' Clean lavaan options for cluster-level fitting
#'
#' Removes internal options and restores the original estimator name, so robust
#' estimators retain their estimator-specific settings in subsequent fits.
#'
#' @param fit A fitted lavaan object.
#'
#' @return List of cleaned options (without dot-prefixed keys, `"cmd"`,
#'   `"model.type"`, `"optim.bounds"`, `"estimator.orig"`, and `"rotation.args"`).
#' @keywords internal
.clean_lavaan_options <- function(fit) {
    lav_opts <- lavaan::lavInspect(fit, "options")
    lav_opts$estimator <- lav_opts$estimator.orig %||% lav_opts$estimator
    lav_opts <- lav_opts[!grepl("^\\.", names(lav_opts))]
    lav_opts[!names(lav_opts) %in% c(
        "cmd",
        "model.type",
        "estimator.orig",
        "optim.bounds",
        "rotation.args"
    )]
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
        warn = FALSE,
        rotation = "none"
    )

    fast_opts$loglik <- any(grepl("aic|bic|logl", fit_measures, ignore.case = TRUE))

    fast_opts
}
