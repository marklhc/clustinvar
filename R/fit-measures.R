#' Build default fit measures vector based on estimator type
#'
#' @param is_scaled Logical. If `TRUE`, return scaled (robust) measures;
#'   otherwise return unscaled (ML) measures.
#'
#' @return Character vector of fit measure names.
#' @keywords internal
.default_fit_measures <- function(is_scaled) {
    if (is_scaled) {
        c(
            "chisq.scaled",
            "df.scaled",
            "pvalue.scaled",
            "rmsea.scaled",
            "chisq.scaling.factor"
        )
    } else {
        c("chisq", "df", "pvalue", "rmsea")
    }
}

#' Inject dependent fit measures for chi-square-based requests
#'
#' When a user requests chi-square (or its scaled variant), this ensures that
#' df and pvalue are also included. Additionally, if scaling is needed,
#' the scaling factor is injected.
#'
#' @param fit_measures Character vector of requested fit measures.
#' @param is_scaled Logical indicating whether the estimator is robust/scaled.
#'
#' @return Character vector with dependency measures added as needed.
#' @keywords internal
.inject_dependent_fit_measures <- function(fit_measures, is_scaled) {
    # Robust RMSEA is defined from the raw chi-square, original df, and the
    # model's own scaling factor. Collect these components when it is requested
    # directly; unlike CFI/TLI it does not require a baseline fit.
    if ("rmsea.robust" %in% fit_measures) {
        fit_measures <- unique(c(
            fit_measures,
            "chisq", "df", "chisq.scaling.factor"
        ))
    }

    if ("chisq" %in% fit_measures) {
        fit_measures <- unique(c(fit_measures, "df", "pvalue"))
    }

    if ("chisq.scaled" %in% fit_measures) {
        fit_measures <- unique(c(
            fit_measures,
            "df.scaled",
            "pvalue.scaled"
        ))
    }

    if (is_scaled || "chisq.scaled" %in% fit_measures) {
        if (!("chisq.scaling.factor" %in% fit_measures)) {
            fit_measures <- c(fit_measures, "chisq.scaling.factor")
        }
    }

    fit_measures
}

#' Detect which chi-square family is present in the requested measures
#'
#' Identifies which chi-square triple (unscaled vs scaled) is present and
#' returns the literal lavaan names that should be used, without renaming
#' anything.
#'
#' @param fit_measures Character vector of requested fit measure names.
#'
#' @return A list with:
#'   * `family`: `"ml"` if unscaled, `"scaled"` if scaled, or `NULL` if neither.
#'   * `chisq`: Raw name for chi-square (e.g., `"chisq"` or `"chisq.scaled"`), or `NULL`.
#'   * `df`: Raw name for df (e.g., `"df"` or `"df.scaled"`), or `NULL`.
#'   * `pvalue`: Raw name for p-value, or `NULL`.
#'   * `rmsea`: Raw name for RMSEA, or `NULL`.
#'   * `rmsea.robust`: Raw name for robust RMSEA (e.g., `"rmsea.robust"`), or `NULL`.
#'   * `scaling.factor`: Raw name for scaling factor, or `NULL`.
#' @keywords internal
.detect_chisq_family <- function(fit_measures) {
    has_scaled <- "chisq.scaled" %in% fit_measures
    has_unscaled <- "chisq" %in% fit_measures

    if (has_scaled) {
        family <- "scaled"
        chisq <- "chisq.scaled"
        df <- if ("df.scaled" %in% fit_measures) "df.scaled" else NULL
        pvalue <- if ("pvalue.scaled" %in% fit_measures) "pvalue.scaled" else NULL
        rmsea <- if ("rmsea.scaled" %in% fit_measures) "rmsea.scaled" else NULL
        rmsea.robust <- if ("rmsea.robust" %in% fit_measures) "rmsea.robust" else NULL
    } else if (has_unscaled) {
        family <- "ml"
        chisq <- "chisq"
        df <- if ("df" %in% fit_measures) "df" else NULL
        pvalue <- if ("pvalue" %in% fit_measures) "pvalue" else NULL
        rmsea <- if ("rmsea" %in% fit_measures) "rmsea" else NULL
        rmsea.robust <- NULL
    } else {
        family <- NULL
        chisq <- NULL
        df <- NULL
        pvalue <- NULL
        rmsea <- NULL
        rmsea.robust <- NULL
    }

    scaling.factor <- if ("chisq.scaling.factor" %in% fit_measures) {
        "chisq.scaling.factor"
    } else {
        NULL
    }

    list(
        family = family,
        chisq = chisq,
        df = df,
        pvalue = pvalue,
        rmsea = rmsea,
        rmsea.robust = rmsea.robust,
        scaling.factor = scaling.factor
    )
}

#' Detect if baseline fit measures are requested
#'
#' @param fit_measures Character vector of requested fit measure names.
#'
#' @return Logical indicating whether any baseline-relative indices (cfi, tli,
#'   nfi, nnfi, pnfi, rfi, ifi, rni) are present.
#' @keywords internal
.needs_baseline_measures <- function(fit_measures) {
    any(grepl(
        "^(cfi|tli|nfi|nnfi|pnfi|rfi|ifi|rni|baseline)(\\.|$)",
        fit_measures,
        ignore.case = TRUE
    ))
}

#' Capture fitting provenance from a lavaan fit
#'
#' Records the estimator/test/likelihood/data-mode identity needed later to
#' verify that pooled indices (Stage C/D) combine statistics from compatible
#' fits. Reads the *effective* options of the fit actually used, so overrides
#' and fallback behavior are reflected.
#'
#' @param fit A fitted lavaan object, or `NULL` when the fit failed.
#' @param lav_opts Resolved lavaan options used for the fit (from
#'   `.resolve_fit_measures()`), used as a fallback when `fit` is unavailable.
#' @param is_wishart Logical. `TRUE` if the resolved options intended the
#'   Wishart likelihood. Used only as a fallback when the fit's effective
#'   options are unavailable.
#'
#' @return A named list with character elements:
#'   * `estimator`: The original estimator requested (e.g., `"ML"`, `"MLR"`).
#'   * `estimator.effective`: The effective lavaan estimator (usually `"ML"`
#'     for supported robust ML-family fits).
#'   * `test`: The robust test family (e.g., `"standard"`,
#'     `"yuan.bentler.mplus"`, `"satorra.bentler"`, `"scaled.shifted"`).
#'   * `likelihood`: `"wishart"` or `"normal"` (from the effective fit's
#'     options when available).
#'   * `missing`: The lavaan missing-data mode (`"listwise"`, `"ml"`, ...).
#'   * `categorical`: `"TRUE"`, `"FALSE"`, or `NA_character_` when the status
#'     is unknown.
#' @keywords internal
.fit_provenance <- function(fit, lav_opts, is_wishart) {
    opts <- if (inherits(fit, "lavaan")) {
        try(lavaan::lavInspect(fit, "options"), silent = TRUE)
    } else {
        NULL
    }
    effective <- !inherits(opts, "try-error") && !is.null(opts)
    if (!effective) {
        opts <- lav_opts
    }
    estimator <- opts$estimator.orig %||% opts$estimator %||% NA_character_
    estimator_effective <- opts$estimator %||% NA_character_
    test <- .comparable_lavaan_tests(opts$test %||% NA_character_,
                                    opts$standard.test, opts$scaled.test)
    if (length(test) > 1L && !anyNA(test)) test <- paste(test, collapse = ",")
    if (length(test) != 1L) test <- NA_character_
    # Prefer the effective fit's likelihood option; fall back to the resolved
    # convention only when the fit's options are unavailable. lavaan may
    # normalize the option casing, so compare case-insensitively.
    likelihood_eff <- opts$likelihood %||% NULL
    likelihood <- if (effective && !is.null(likelihood_eff) &&
                      length(likelihood_eff) == 1L && !is.na(likelihood_eff)) {
        tolower(likelihood_eff)
    } else {
        if (isTRUE(is_wishart)) "wishart" else "normal"
    }
    # Unknown categorical status must stay unknown, not be coerced to FALSE.
    categorical <- opts$categorical %||% NA
    list(
        estimator = as.character(estimator),
        estimator.effective = as.character(estimator_effective),
        test = as.character(test),
        standard.test = opts$standard.test,
        scaled.test = opts$scaled.test,
        likelihood = as.character(likelihood),
        missing = as.character(opts$missing %||% NA_character_),
        std.ov = as.character(opts$std.ov %||% NA),
        unweighted = if (effective) as.character(!.lavaan_has_sampling_weights(fit)) else NA_character_,
        single.group = if (effective) as.character(fit@Data@ngroups == 1L) else NA_character_,
        single.level = if (effective) as.character(fit@Data@nlevels == 1L) else NA_character_,
        unbounded = if (effective) {
            pt <- lavaan::parTable(fit)
            as.character(identical(opts$bounds, "none") &&
                !any(pt$op %in% c("<", ">")) &&
                !any(vapply(intersect(c("lower", "upper"), names(pt)), function(nm) {
                    any(is.finite(pt[[nm]][pt$free > 0L]))
                }, logical(1))))
        } else NA_character_,
        categorical = if (is.null(categorical) || is.na(categorical)) {
            NA_character_
        } else {
            as.character(isTRUE(categorical))
        }
    )
}

#' Check whether robust pooled-index provenance is eligible
#'
#' Conservative Stage D guard mirroring the Gate 0 support table: robust
#' pooled indices require complete continuous data, an effective ML estimator,
#' an original estimator in ML/MLM/MLR, and a supported mean-bias robust test
#' (`yuan.bentler`, `yuan.bentler.mplus`, `satorra.bentler`). Shifted tests
#' (`scaled.shifted`, `mean.var.adjusted`), FIML missing-data handling (and
#' its variants), categorical outcomes, and any missing or unknown provenance
#' field are NOT eligible and must produce `NA` with a diagnostic in Stage D.
#' Unknown categorical status is not treated as continuous.
#'
#' @param provenance A named list as returned by `.fit_provenance()`.
#'
#' @return A list with `eligible` (logical) and `reason` (character,
#'   empty when eligible).
#' @keywords internal
.robust_provenance_guard <- function(provenance) {
    if (is.null(provenance) || !is.list(provenance)) {
        return(list(eligible = FALSE, reason = "No provenance available"))
    }
    required <- c("estimator", "estimator.effective", "test", "likelihood",
                  "missing", "categorical")
    if (!all(required %in% names(provenance))) {
        return(list(eligible = FALSE, reason = "Missing provenance fields"))
    }
    # Every field must be a single, nonmissing, recognized value.
    for (field in required) {
        val <- provenance[[field]]
        if (!is.character(val) || length(val) != 1L || is.na(val) || !nzchar(val)) {
            return(list(
                eligible = FALSE,
                reason = paste0("Unknown '", field, "' provenance")
            ))
        }
    }
    if (!provenance$likelihood %in% c("wishart", "normal")) {
        return(list(
            eligible = FALSE,
            reason = paste0("Unknown likelihood convention '", provenance$likelihood, "'")
        ))
    }
    if (!isTRUE(provenance$categorical == "FALSE")) {
        return(list(eligible = FALSE, reason = "Categorical outcomes not supported"))
    }
    # Only explicit non-FIML missing-data handling is supported; this rejects
    # FIML variants such as "ml.x", "fiml.x", and "direct.x" as well.
    if (!provenance$missing %in% c("listwise")) {
        return(list(
            eligible = FALSE,
            reason = paste0("Missing-data handling '", provenance$missing, "' not supported")
        ))
    }
    if (!identical(provenance$estimator.effective, "ML")) {
        return(list(
            eligible = FALSE,
            reason = paste0("Effective estimator '", provenance$estimator.effective,
                            "' not supported")
        ))
    }
    if (!provenance$estimator %in% c("ML", "MLM", "MLR")) {
        return(list(
            eligible = FALSE,
            reason = paste0("Original estimator '", provenance$estimator,
                            "' not supported")
        ))
    }
    # The lavaan `test` option may be a vector (e.g., c("standard",
    # "yuan.bentler.mplus")). The robust family is the non-standard component.
    test_parts <- .provenance_test_parts(provenance)
    nonstandard <- test_parts[test_parts != "standard"]
    supported_tests <- c("yuan.bentler", "yuan.bentler.mplus", "satorra.bentler")
    if (length(nonstandard) != 1L || !nonstandard %in% supported_tests) {
        return(list(
            eligible = FALSE,
            reason = paste0("Robust test '", provenance$test, "' not supported")
        ))
    }
    list(eligible = TRUE, reason = "")
}

#' Inject baseline chi-square/df measures for pooled CFI/TLI support
#'
#' When the user requests fit measures that need a baseline model (CFI, TLI,
#' and friends), pooled CFI/TLI computation (a later stage) needs BOTH the
#' target statistics and the baseline statistics. This ensures the target
#' chi-square/df (raw and, for robust estimators, scaled variants and scaling
#' factors) and the baseline chi-square/df (with matching family columns) are
#' collected too. No additional refits are triggered: the baseline statistics
#' ride on the per-cluster fits, which lavaan computes in the same fit when
#' `baseline = TRUE`.
#'
#' @param fit_measures Character vector of resolved fit measure names.
#' @param is_scaled Logical indicating whether the estimator is robust/scaled.
#'
#' @return Character vector with target and baseline columns added as needed.
#' @keywords internal
.inject_baseline_measures <- function(fit_measures, is_scaled) {
    if (!.needs_baseline_measures(fit_measures)) {
        return(fit_measures)
    }
    # Target statistics needed for pooled CFI/TLI: raw chi-square and df are
    # always required (Gate 0 robust support uses raw statistics); robust
    # requests additionally need the scaled statistics and scaling factor.
    fit_measures <- unique(c(fit_measures, "chisq", "df"))
    if (is_scaled || "chisq.scaled" %in% fit_measures) {
        fit_measures <- unique(c(
            fit_measures,
            "chisq.scaled", "df.scaled",
            "chisq.scaling.factor",
            "baseline.chisq", "baseline.df",
            "baseline.chisq.scaled", "baseline.df.scaled",
            "baseline.chisq.scaling.factor"
        ))
    } else {
        fit_measures <- unique(c(fit_measures, "baseline.chisq", "baseline.df"))
    }
    fit_measures
}

#' Estimators supported by the robust separate-cluster invariance extension
#'
#' These continuous-data ML aliases retain ordinary ML point estimation while
#' changing the robust test and standard-error calculations. WLS/ULS and categorical
#' estimators are outside this extension.
#'
#' @keywords internal
.robust_estimators <- c("MLM", "MLR", "MLMV", "MLMVS")

#' Map a robust ML estimator alias to its lavaan test family
#'
#' @param estimator Character scalar estimator name.
#' @return Character scalar test name, or `NULL` when the estimator is not a
#'   supported robust ML alias.
#' @keywords internal
.robust_test_family <- function(estimator) {
    if (!is.character(estimator) || length(estimator) != 1L || is.na(estimator)) {
        return(NULL)
    }
    switch(estimator,
        MLM = "satorra.bentler",
        MLR = "yuan.bentler.mplus",
        MLMV = "scaled.shifted",
        MLMVS = "mean.var.adjusted",
        NULL
    )
}

#' Resolve estimator and likelihood controls for invariance fitting
#'
#' Ordinary ML keeps the package's Wishart default. Robust ML aliases default to the
#' normal likelihood used by lavaan's robust corrections. Covariance-moment input
#' cannot identify a robust covariance, so robust estimators are rejected there.
#'
#' @param estimator `NULL` (ordinary ML) or a supported robust ML alias.
#' @param likelihood `NULL`, `"wishart"`, or `"normal"`.
#' @param moments Logical. `TRUE` when fitting from covariance moments.
#'
#' @return A list with `estimator`, `likelihood`, and `robust`.
#' @keywords internal
.resolve_invariance_estimator <- function(estimator = NULL, likelihood = NULL,
                                         moments = FALSE) {
    supported <- c("ML", .robust_estimators)
    if (is.null(estimator)) estimator <- "ML"
    if (!is.character(estimator) || length(estimator) != 1L || is.na(estimator) ||
        !nzchar(estimator) || !estimator %in% supported) {
        stop(
            "`estimator` must be one of: ",
            paste(supported, collapse = ", "), ".",
            call. = FALSE
        )
    }
    robust <- estimator != "ML"
    if (moments && robust) {
        stop(
            "Robust estimators require raw data: covariance, mean, and sample-size ",
            "input does not identify a robust covariance. Use `estimator = \"ML\"` ",
            "or supply raw data.",
            call. = FALSE
        )
    }
    if (is.null(likelihood)) {
        likelihood <- if (robust) "normal" else "wishart"
    }
    if (!is.character(likelihood) || length(likelihood) != 1L ||
        is.na(likelihood) || !likelihood %in% c("normal", "wishart")) {
        stop("`likelihood` must be \"normal\" or \"wishart\".", call. = FALSE)
    }
    if (!robust && !identical(likelihood, "wishart")) {
        stop(
            "Ordinary `estimator = \"ML\"` requires `likelihood = \"wishart\"`.",
            call. = FALSE
        )
    }
    list(estimator = estimator, likelihood = likelihood, robust = robust)
}

#' Extract robust test information from a fitted lavaan object
#'
#' Reads lavaan's effective test list rather than guessing from fit-measure
#' column names. Returns `NULL` when the fit does not expose the robust test
#' expected for its estimator.
#'
#' @param fit A fitted lavaan object.
#' @param estimator Optional estimator name; defaults to the fit's original
#'   estimator.
#'
#' @return A list with `estimator`, `test`, `statistic`, `df`, `p_value`,
#'   `scaling_factor`, and `shift_parameter`, or `NULL`.
#' @keywords internal
.robust_test_info <- function(fit, estimator = NULL) {
    if (!inherits(fit, "lavaan")) return(NULL)
    opts <- tryCatch(lavaan::lavInspect(fit, "options"), error = function(e) NULL)
    tests <- tryCatch(lavaan::lavInspect(fit, "test"), error = function(e) NULL)
    if (is.null(opts) || is.null(tests)) return(NULL)
    estimator <- estimator %||% opts$estimator.orig %||% opts$estimator
    family <- .robust_test_family(estimator)
    if (is.null(family) || is.null(tests[[family]])) return(NULL)
    z <- tests[[family]]
    list(
        estimator = as.character(estimator),
        test = family,
        statistic = as.numeric(z$stat %||% NA_real_),
        df = as.numeric(z$df %||% NA_real_),
        p_value = as.numeric(z$pvalue %||% NA_real_),
        scaling_factor = as.numeric(z$scaling.factor %||% NA_real_),
        shift_parameter = as.numeric(z$shift.parameter %||% NA_real_)
    )
}

#' Detect shifted or mean/variance-adjusted test families in provenance
#'
#' @param provenance A named list of per-cluster provenance lists, or `NULL`.
#'
#' @return Logical scalar: `TRUE` when any known shifted test is present.
#' @keywords internal
.has_shifted_test <- function(provenance) {
    if (is.null(provenance) || !is.list(provenance)) return(FALSE)
    any(vapply(provenance, function(z) {
        if (is.null(z) || !is.list(z) || is.null(z$test)) return(FALSE)
        parts <- unlist(strsplit(as.character(z$test), "[,[:space:]]+"))
        any(parts %in% c("scaled.shifted", "mean.var.adjusted"))
    }, logical(1)))
}

#' Detect shifted tests from either provenance or retained robust-test metadata
#'
#' @param x A `cluster_fit`-like object with optional `provenance` and
#'   `robust_test` attributes.
#'
#' @return Logical scalar: `TRUE` when any known shifted test is identified.
#' @keywords internal
.has_shifted_test_object <- function(x) {
    if (.has_shifted_test(attr(x, "provenance"))) return(TRUE)
    robust <- attr(x, "robust_test")
    if (is.list(robust) && any(vapply(robust, function(z) {
        if (is.null(z) || !is.list(z) || is.null(z$test)) return(FALSE)
        parts <- unlist(strsplit(as.character(z$test), "[,[:space:]]+"))
        any(parts %in% c("scaled.shifted", "mean.var.adjusted"))
    }, logical(1)))) {
        return(TRUE)
    }
    components <- attr(x, "test_components")
    if (is.list(components) && any(vapply(components, function(z) {
        !is.null(z) && is.list(z) &&
            identical(z$selected_test, "mean.var.adjusted")
    }, logical(1)))) {
        return(TRUE)
    }
    # Some older or manually assembled cluster_fit objects retain the lavaan
    # fits but lack the newer provenance attributes. The effective fit options
    # are still sufficient to identify shifted test families for this guard.
    fits <- attr(x, "lavaan_fits", exact = TRUE)
    if (!is.list(fits)) return(FALSE)
    any(vapply(fits, function(fit) {
        if (!inherits(fit, "lavaan")) return(FALSE)
        opts <- tryCatch(lavaan::lavInspect(fit, "options"),
                         error = function(e) NULL)
        if (is.null(opts) || is.null(opts$test)) return(FALSE)
        parts <- unlist(strsplit(paste(opts$test, collapse = ","),
                                 "[,[:space:]]+"))
        any(parts %in% c("scaled.shifted", "mean.var.adjusted"))
    }, logical(1)))
}

# Keep package-derived columns out of lavaan's request. They are added only
# by the relevant postprocessor, so placeholders cannot mask a correction.
.yuan2005_index_names <- c("cfi.yuan2005", "tli.yuan2005")
.yuan2017_columns <- c(chisq.scaled.yuan2017 = "statistic",
                       pvalue.scaled.yuan2017 = "p_value", c.yuan2017 = "factor")

.yuan2017_fiml_columns <- c(chisq.sb.fiml.yuan2017 = "statistic",
                            pvalue.sb.fiml.yuan2017 = "p_value",
                            c.sb.fiml.yuan2017 = "factor")

.yuan2017_cfi_columns <- c(cfi.scaled.yuan2017 = "cfi_scaled",
                           cfi.robust.yuan2017 = "cfi_robust")
.yuan2017_index_columns <- c(rmsea.scaled.yuan2017 = "rmsea_scaled",
                             rmsea.robust.yuan2017 = "rmsea_robust",
                             .yuan2017_cfi_columns)

.prepare_fit_measure_request <- function(measures, fiml_sb_test = FALSE, yuan2005_requested = FALSE,
                                          yuan2015_requested = FALSE, yuan2017_requested = FALSE) {
    if (is.null(measures)) {
        return(list(measures = NULL, swain = character(), yuan2005 = character()))
    }
    if (!is.character(measures) || !is.null(dim(measures)) ||
        anyNA(measures) || any(!nzchar(measures))) {
        stop("`fit_measures` must be NULL or a character vector of fit measure names.",
             call. = FALSE)
    }
    measures <- unique(tolower(measures))
    .reject_unversioned_yuan_columns(measures)
    if ("all" %in% measures) {
        stop("`fit_measures` does not support lavaan's \"all\" selector; ",
             "list the desired measures or use NULL for defaults.",
             call. = FALSE)
    }
    if (any(measures %in% c("cluster", "n_j", "note", "admissible",
                            "admissibility_note", "swain_issue"))) {
        stop("`fit_measures` must not include reserved cluster result names.", call. = FALSE)
    }
    if ("srmr.rms" %in% measures) {
        warning("`srmr.rms` is a pooled index. Request `srmr` in `fit_measures` ",
                "and `fit_indices = \"srmr.rms\"` in `pool_cluster_chisq()`.",
                call. = FALSE)
    }
    swain <- measures[grepl("\\.swain($|\\.adj$)", measures)]
    yuan2005 <- measures[grepl("\\.yuan2005($|\\.adj$)", measures)]
    yuan2015 <- measures[grepl("\\.yuan2015($|\\.adj$)", measures)]
    if (length(yuan2015) && !yuan2015_requested) {
        stop('Yuan2015 measures require `small_sample_correction = "yuan2015"`.',
             call. = FALSE)
    }
    yuan2017 <- measures[grepl("\\.yuan2017($|\\.adj$)", measures)]
    yuan2017_base <- sub("\\.adj$", "", yuan2017)
    if (fiml_sb_test && any(!grepl("^(chisq|pvalue|c)\\.", yuan2017_base))) {
        stop("Yuan 2017 fit indices are not yet supported for SB-FIML.", call. = FALSE)
    }
    if (fiml_sb_test && any(yuan2017_base %in% names(.yuan2017_columns))) {
        stop("Wishart Yuan 2017 measure names are not supported for SB-FIML; use the ",
             "`.sb.fiml.yuan2017` family.", call. = FALSE)
    }
    if (!fiml_sb_test && any(yuan2017_base %in% names(.yuan2017_fiml_columns))) {
        stop("SB-FIML Yuan 2017 measure names require `test = \"fiml.sb\"`.", call. = FALSE)
    }
    if (length(yuan2017) && !yuan2017_requested) {
        stop('Yuan 2017 measures require `small_sample_correction = "yuan2017"`.',
             call. = FALSE)
    }
    allowed <- if (fiml_sb_test) {
        c(names(.yuan2017_fiml_columns), "pvalue.sb.fiml.yuan2017.adj")
    } else {
        c(names(.yuan2017_columns), names(.yuan2017_index_columns), "pvalue.scaled.yuan2017.adj")
    }
    unsupported <- setdiff(yuan2017, allowed)
    if (length(unsupported)) {
        stop("Unsupported Yuan 2017 measure(s): ", paste(unsupported, collapse = ", "),
             ".", call. = FALSE)
    }
    if (fiml_sb_test) {
        measures <- setdiff(measures, .fiml_sb_columns())
    }
    base <- setdiff(measures, c(swain, yuan2005, yuan2015, yuan2017))
    yuan2015_base <- sub("\\.yuan2015(\\.adj)?$", "", yuan2015)
    yuan2015_base <- setdiff(yuan2015_base, c("c", .fiml_sb_columns()))
    yuan2015_base <- sub("^pvalue", "chisq", yuan2015_base)
    if ("rmsea.scaled" %in% yuan2015_base) yuan2015_base <- c(yuan2015_base, "chisq.scaled")
    base <- unique(c(base, yuan2015_base))
    if ("rmsea.yuan2005" %in% yuan2005) base <- unique(c(base, "rmsea"))
    if (yuan2005_requested && !fiml_sb_test && any(.yuan2005_index_names %in% yuan2005)) {
        base <- unique(c(base, "baseline.chisq", "baseline.df"))
    }
    list(measures = base, swain = swain, yuan2005 = yuan2005, yuan2015 = yuan2015,
         yuan2017_indices = intersect(yuan2017, names(.yuan2017_index_columns)))
}

.report_unavailable_yuan2015_measures <- function(results, requested) {
    missing <- setdiff(requested, names(results))
    if (length(missing)) {
        warning("Yuan2015-derived fit measure(s) not produced: ",
                paste(missing, collapse = ", "), ".", call. = FALSE)
    }
}

.report_unavailable_swain_measures <- function(results, requested) {
    missing <- setdiff(requested, names(results))
    if (length(missing)) {
        warning("Swain-derived fit measure(s) not produced: ", paste(missing, collapse = ", "),
                ". Request the corresponding base measures and set `swain_correction = TRUE`.",
                call. = FALSE)
    }
}

.report_unavailable_yuan2005_measures <- function(results, requested) {
    missing <- setdiff(requested, names(results))
    if (length(missing)) {
        warning("Yuan 2005-derived fit measure(s) not produced: ", paste(missing, collapse = ", "),
                 if (isTRUE(attr(results, "yuan2005_correction"))) {
                     ". The requested measures are not available for this statistic family."
                  } else '. Use `small_sample_correction = "yuan2005"` for eligible fits.',
                 call. = FALSE)
    }
}

.extract_lavaan_fit_measures <- function(fit, measures, warn = TRUE) {
    measures <- setdiff(measures, "srmr.rms")
    if (!length(measures)) return(NULL)
    if (!isTRUE(fit@Options$categorical) || !any(grepl("\\.robust$", measures))) {
        return(lavaan::fitMeasures(fit, measures))
    }
    # This warning describes only optional categorical robust indices. Lavaan
    # already returns NA for them; a promoted warning must not discard the
    # base measures. Do not intercept other warnings or extraction errors.
    optional_note <- ""
    values <- withCallingHandlers(lavaan::fitMeasures(fit, measures),
        warning = function(w) {
            msg <- conditionMessage(w)
            if (grepl("lav_fit_catml_warn()", msg, fixed = TRUE) ||
                grepl("The robust fit measures (eg cfi.robust, rmsea.robust) are not",
                      msg, fixed = TRUE)) {
                optional_note <<- "Categorical robust fit indices unavailable"
                if (identical(warn, FALSE) || getOption("warn", 0) >= 2) {
                    invokeRestart("muffleWarning")
                }
            }
        })
    if (nzchar(optional_note)) attr(values, "optional_fit_measure_note") <- optional_note
    values
}

.normalize_fit_measures <- function(values, measures) {
    result <- stats::setNames(rep(NA_real_, length(measures)), measures)
    if (is.numeric(values)) {
        available <- intersect(measures, names(values))
        result[available] <- as.numeric(values[available])
    }
    result
}

.fit_measure_note <- function(values, measures) {
    available <- if (is.numeric(values)) names(values)
    missing <- setdiff(measures, c(available, "srmr.rms"))
    missing_note <- if (!length(missing)) "" else
        paste0("Unavailable lavaan fit measures: ", paste(missing, collapse = ", "))
    .append_fit_note(missing_note, attr(values, "optional_fit_measure_note") %||% "")
}
