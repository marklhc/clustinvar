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
    # Ensure df and pvalue are returned if chi-square is requested (unscaled)
    if ("chisq" %in% fit_measures) {
        fit_measures <- unique(c(fit_measures, "df", "pvalue"))
    }

    # Ensure df.scaled/pvalue.scaled are returned if chisq.scaled is requested
    if ("chisq.scaled" %in% fit_measures) {
        fit_measures <- unique(c(
            fit_measures,
            "df.scaled",
            "pvalue.scaled"
        ))
    }

    # Forcibly inject the scaling factor if estimator is robust or scaled is requested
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
#'   nfi, rfi, ifi, rni) are present.
#' @keywords internal
.needs_baseline_measures <- function(fit_measures) {
    any(grepl(
        "cfi|tli|nfi|rfi|ifi|rni",
        fit_measures,
        ignore.case = TRUE
    ))
}
