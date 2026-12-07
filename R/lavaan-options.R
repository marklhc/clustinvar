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
    lav_opts <- .normalize_lavaan_args(lavaan::lavInspect(fit, "options"))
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

# Canonicalize each source before merging it with another. Use lavaan's
# public option names (mostly dotted), which our option readers also use,
# and the installed version's fitter formals for non-option arguments.
# Do not recurse into option values or rename arbitrary custom arguments.
.lavaan_arg_key <- function(x) chartr("A-Z_", "a-z.", x)

.custom_lavaan_fitter_formals <- function(fitter) {
    if (is.null(fitter) || any(vapply(
        list(lavaan::cfa, lavaan::sem, lavaan::lavaan, lavaan::efa, lavaan::growth),
        identical, logical(1), y = fitter
    ))) return(character())
    setdiff(names(formals(fitter)), "...")
}

.normalize_lavaan_args <- function(args, fitter = NULL) {
    supplied <- names(args)
    if (is.null(supplied)) return(args)
    canonical <- names(lavaan::lavOptions())
    custom_formals <- .custom_lavaan_fitter_formals(fitter)
    if (!is.null(fitter) && !length(custom_formals)) {
        canonical <- c(canonical, setdiff(names(formals(fitter)), "..."))
    }
    match_idx <- match(.lavaan_arg_key(supplied), .lavaan_arg_key(canonical))
    replace <- !is.na(match_idx) & !supplied %in% custom_formals
    normalized <- supplied
    normalized[replace] <- canonical[match_idx[replace]]
    aliases <- intersect(
        normalized[normalized != supplied], normalized[duplicated(normalized)]
    )
    if (length(aliases)) {
        stop("Supply each lavaan argument only once per source; conflicting spellings for `",
             paste(aliases, collapse = "`, `"), "`.", call. = FALSE)
    }
    names(args) <- normalized
    args
}

# :~ can be in model syntax, a separate constraints argument, or a
# parameter table. Ignore comments and quoted text in syntax.
.has_data_defined_parameters <- function(model) {
    if (is.list(model)) return(isTRUE(any(model[["op"]] == ":~", na.rm = TRUE)))
    if (!is.character(model)) return(FALSE)
    syntax <- paste(model, collapse = "\n")
    tokens <- "\"(?:[^\"\\\\]|\\\\.)*\"|'(?:[^'\\\\]|\\\\.)*'|[#!][^\n]*"
    grepl(":~", gsub(tokens, " ", syntax, perl = TRUE), fixed = TRUE)
}

.reject_unsupported_lavaan_scope <- function(args = list(), model = NULL, fit = NULL,
                                             fitter = NULL) {
    opts <- if (inherits(fit, "lavaan")) lavaan::lavInspect(fit, "options") else list()
    # Exact custom formals are consumed by the wrapper, not passed via `...`.
    # Guard all other spellings, even if this lavaan predates the option.
    lavaan_args <- args[!names(args) %in% .custom_lavaan_fitter_formals(fitter)]
    keys <- .lavaan_arg_key(names(lavaan_args) %||% character())
    if (any(!vapply(lavaan_args[keys == "panel"], is.null, logical(1)))) {
        stop("`panel =` preprocessing is not supported for cluster analysis. ",
             "For ordinary repeated-measures CFA, reshape to wide data before fitting ",
             "and supply cluster IDs for the wide rows.", call. = FALSE)
    }
    if (any(vapply(list(model, args[["model"]], args[["constraints"]],
                        if (inherits(fit, "lavaan")) lavaan::parTable(fit)),
                   .has_data_defined_parameters, logical(1))) || isTRUE(opts[[".dv"]])) {
        stop("Data-defined parameters (`:~`) are not supported for cluster analysis.",
             call. = FALSE)
    }
    external <- function(backend) !is.null(backend) && !identical(backend, "lavaan")
    if (any(vapply(lavaan_args[keys == "backend"], external, logical(1))) ||
        external(opts[["backend"]]) ||
        (inherits(fit, "lavaan") && !is.null(fit@optim[["backend"]]))) {
        stop("External lavaan estimation backends are not supported for cluster analysis. ",
             "Use lavaan's built-in estimator.", call. = FALSE)
    }
    if (isTRUE(opts[[".within_x_cond"]]) || isTRUE(opts[[".casewise"]]) ||
        isTRUE(opts[[".rv"]])) {
        stop("Fitted lavaan references with a casewise likelihood ",
             "(e.g., long-panel lags or random slopes) are not supported for cluster analysis.",
             call. = FALSE)
    }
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
.lavaan_test_names <- function(test) {
    if (is.null(test)) return(character())
    if (!is.character(test)) return(NA_character_)
    trimws(unlist(strsplit(test, ",", fixed = TRUE), use.names = FALSE))
}

.comparable_lavaan_tests <- function(test, standard.test = NULL, scaled.test = NULL) {
    tests <- .lavaan_test_names(test)
    selected <- intersect(c(standard.test, scaled.test), .lavaan_browne_tests)
    if (any(tests %in% c("standard", .lavaan_scaled_tests))) {
        tests <- tests[!tests %in% setdiff(.lavaan_browne_tests, selected)]
    }
    c(tests, setdiff(selected, tests))
}

.lavaan_browne_roles <- function(opts) {
    roles <- c("standard.test", "scaled.test")
    stats::setNames(vapply(roles, function(role) {
        paste(intersect(opts[[role]], .lavaan_browne_tests), collapse = ",")
    }, character(1)), roles)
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
