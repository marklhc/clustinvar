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

# Names carried by lavaan's scaled test records, not robust estimator aliases.
.lavaan_scaled_tests <- c(
    "satorra.bentler", "yuan.bentler", "yuan.bentler.mplus", "yuan.chan",
    "mean.var.adjusted", "scaled.shifted",
    "mean.var.adjusted.corrected", "scaled.shifted.corrected"
)

.lavaan_browne_tests <- c(
    "browne.residual.nt", "browne.residual.nt.model",
    "browne.residual.adf", "browne.residual.adf.model"
)

# For comparisons only. Leave refit options and the test records (including
# the scaled statistic's actual base) unchanged. A Browne test can accompany
# a standard/scaled test or itself be selected in one of the statistic roles.
.comparable_lavaan_tests <- function(test, standard.test = NULL, scaled.test = NULL) {
    if (is.null(test)) return(character())
    if (!is.character(test)) return(NA_character_)
    tests <- trimws(unlist(strsplit(test, ",", fixed = TRUE), use.names = FALSE))
    selected <- intersect(c(standard.test, scaled.test), .lavaan_browne_tests)
    if (any(tests %in% c("standard", .lavaan_scaled_tests))) {
        tests <- tests[!tests %in% setdiff(.lavaan_browne_tests, selected)]
    }
    c(tests, setdiff(selected, tests))
}

.provenance_test_parts <- function(p) {
    .comparable_lavaan_tests(p$test, p[["standard.test"]], p[["scaled.test"]])
}

.lavaan_has_sampling_weights <- function(fit) {
    if (!inherits(fit, "lavaan")) return(FALSE)
    data <- fit@Data
    length(data@sampling.weights) > 0L ||
        any(lengths(data@weights) > 0L) ||
        any(vapply(data@Lp, function(level) {
            length(level[["cluster_weights"]]) > 0L ||
                length(level[["unit_weights"]]) > 0L
        }, logical(1)))
}

.reject_cluster_weights <- function(options = list(), fit = NULL) {
    keys <- chartr("_", ".", tolower(names(options) %||% character()))
    weights <- options[keys %in% c("sampling.weights", "sampling.weights.cluster")]
    if (any(!vapply(weights, is.null, logical(1))) || .lavaan_has_sampling_weights(fit)) {
        stop("Sampling weights are not supported by cluster_fit(). ",
             "Omit sampling weights and use an unweighted reference fit.",
             call. = FALSE)
    }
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
