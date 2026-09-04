#' Clean lavaan options for cluster-level fitting
#'
#' Extracts the option list from a fitted model and removes internal dot-prefixed
#' options that should not be passed to subsequent `lavaan()` calls, along with
#' `"cmd"`, `"model.type"`, and `"optim.bounds"`.
#'
#' * `"cmd"`/`"model.type"` record how the reference model was originally fit
#'   (e.g., `cmd = "cfa"`, `model.type = "efa"`); wrapper functions like
#'   `lavaan::cfa()`/`lavaan::sem()` overwrite these by name when re-fitting,
#'   but `lavaan::efa()` does not, so passing them through causes a "duplicated
#'   snake_cased name" error for per-cluster EFA fits.
#' * `"optim.bounds"` is the internal, expanded form of the user-facing
#'   `"bounds"` option (populated automatically e.g. by `bounds = "pos.var"`,
#'   the default for `lavaan::efa()`). Supplying both simultaneously to a new
#'   fit call raises a "bounds and optim.bounds arguments can not be used
#'   together" error; `"bounds"` alone is sufficient to re-derive it.
#' * `"rotation.args"` (from EFA reference fits) holds the reference fit's
#'   rotation arguments. Per-cluster fits always rotate with
#'   `rotation = "none"` (see `.fast_lavaan_options()`), so these arguments
#'   are irrelevant for re-fits, and passing them through makes
#'   `lavaan::efa()` warn that `rotation_args` is deprecated (lavaan >= 0.7-2).
#'
#' @param fit A fitted lavaan object.
#'
#' @return List of cleaned options (without dot-prefixed keys, `"cmd"`,
#'   `"model.type"`, `"optim.bounds"`, and `"rotation.args"`).
#' @keywords internal
.clean_lavaan_options <- function(fit) {
    lav_opts <- lavaan::lavInspect(fit, "options")
    lav_opts <- lav_opts[!grepl("^\\.", names(lav_opts))]
    lav_opts[!names(lav_opts) %in% c(
        "cmd",
        "model.type",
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

    # Omit log-likelihood if not requested (speeds up MLR fitting)
    if (!any(grepl("aic|bic|logl", fit_measures, ignore.case = TRUE))) {
        fast_opts$loglik <- FALSE
    }

    fast_opts
}
