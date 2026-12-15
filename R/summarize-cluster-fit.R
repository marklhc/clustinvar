#' Summarize the Distribution of Per-Cluster Fit Measures
#'
#' Summarizes the distribution of one or more per-cluster fit measures from a
#' [cluster_fit()] result: one row per measure with counts (total clusters,
#' eligible clusters, values used, unusable values, admissibility counts),
#' distribution quantiles (`q25`, `median`, `q75`, `q90`, `iqr`), and, when a
#' cutoff is supplied, the proportion of used values at or below the cutoff.
#'
#' This is a descriptive distribution summary, distinct from the pooled
#' omnibus results returned by [summary.cluster_fit()] /
#' [pool_cluster_chisq()]. Measure names refer to the actual columns in `x`;
#' `"rmsea"`, `"rmsea.scaled"`, and `"rmsea.robust"` are treated as distinct
#' measures and are never substituted for one another.
#'
#' @param x A `cluster_fit` object produced by [cluster_fit()].
#' @param measures Character or NULL. Measure (column) names to summarize.
#'   `NULL` (default) selects every RMSEA variant column present in `x`
#'   (the `.yuan2015` variants, `rmsea.sb.fiml.yuan2005`, `rmsea.sb.fiml.swain`, `rmsea.sb.fiml`,
#'   `rmsea.scaled.swain`, `rmsea.robust.swain`, `rmsea.swain`, `rmsea.yuan2005`,
#'   `rmsea.scaled`, `rmsea.robust`, `rmsea`), plus `srmr` when present. Each
#'   requested name must be an actual column of `x`; explicit names select
#'   exactly those columns and never silently fall back to another variant.
#'   Measure columns must be real numeric vectors; legacy untyped vectors
#'   consisting entirely of logical `NA` are also accepted.
#' @param admissible One non-missing logical. If `TRUE` (default), only rows where the
#'   `admissible` column is explicitly `TRUE` are eligible. Set to `FALSE` to
#'   make all rows eligible (the admissibility counts still describe the full
#'   input). Requires an `admissible` column when `TRUE`; if present, the
#'   column must be a logical vector even when filtering is disabled.
#' @param cutoffs Named numeric vector or NULL. Measure names mapped to
#'   thresholds; each named measure must be in `measures`. The reported
#'   `proportion_at_or_below` is the fraction of `n_used` values `<= cutoff`.
#'   Defaults to `NULL` (the `cutoff` and `proportion_at_or_below` columns are
#'   then `NA` for every measure).
#'
#' @return A data frame with one row per measure and columns:
#'   * `measure`: The measure (column) name.
#'   * `n_total`: Number of rows in `x`.
#'   * `n_eligible`: Rows remaining after the optional admissibility filter.
#'   * `n_used`: Number of finite, valid values used in the summaries.
#'   * `n_unusable`: Missing/nonfinite/invalid values among eligible rows
#'     (`n_used + n_unusable == n_eligible`).
#'   * `n_inadmissible`: Rows in the full input whose `admissible` value is
#'     explicitly `FALSE` (0 when the column is absent).
#'   * `n_admissibility_unknown`: Rows in the full input whose `admissible`
#'     value is missing (0 when the column is absent).
#'   * `q25`, `median`, `q75`, `q90`: Quantiles of the used values
#'     (`quantile(..., type = 7)`); `NA` when no values are used.
#'   * `iqr`: `q75 - q25`; `NA` when no values are used.
#'   * `cutoff`: The supplied threshold, or `NA` when none was supplied for
#'     the measure.
#'   * `proportion_at_or_below`: Fraction of `n_used` values at or below
#'     `cutoff`; `NA` when no cutoff applies or no values are used.
#'
#' Negative values of the nonnegative measures (RMSEA variants and SRMR) are
#' treated as unusable. Other explicitly selected measures are summarized as
#' provided.
#'
#' @examples
#' \dontrun{
#' fit <- cfa(model, data = demo_subset, cluster = "cluster")
#' res <- cluster_fit(
#'   fit, constraint = "none",
#'   fit_measures = c("chisq", "df", "pvalue", "rmsea", "srmr"),
#'   warn = FALSE
#' )
#' summarize_cluster_fit(res)
#'
#' # Explicit measures with cutoffs
#' summarize_cluster_fit(
#'   res,
#'   measures = c("rmsea", "srmr"),
#'   cutoffs = c(rmsea = 0.10)
#' )
#' }
#'
#' @export
summarize_cluster_fit <- function(x, measures = NULL, admissible = TRUE,
                                  cutoffs = NULL) {
    if (!inherits(x, "cluster_fit")) {
        stop("'x' must be a 'cluster_fit' object produced by cluster_fit().")
    }
    .reject_unversioned_yuan_result(x)
    .validate_logical_flag(admissible, "admissible")

    # --- resolve measures -------------------------------------------------
    rmsea_variants <- c(
        "rmsea.sb.fiml.yuan2015", "rmsea.scaled.yuan2015",
        "rmsea.robust.yuan2015", "rmsea.yuan2015",
        "rmsea.sb.fiml.yuan2005", "rmsea.sb.fiml.swain", "rmsea.sb.fiml",
        "rmsea.scaled.swain", "rmsea.robust.swain", "rmsea.swain", "rmsea.yuan2005",
        "rmsea.scaled", "rmsea.robust", "rmsea"
    )
    if (is.null(measures)) {
        measures <- c(rmsea_variants, "srmr")
        measures <- measures[measures %in% names(x)]
    } else {
        if (!is.character(measures) || length(measures) == 0L ||
            anyNA(measures) || any(!nzchar(measures))) {
            stop("measures must be NULL or a nonempty character vector of column names.")
        }
        .reject_unversioned_yuan_columns(measures)
        if (anyDuplicated(measures)) {
            stop("measures must not contain duplicate names.")
        }
        missing_cols <- setdiff(measures, names(x))
        if (length(missing_cols) > 0L) {
            stop(
                "Unknown measures: ", paste(missing_cols, collapse = ", "), ". ",
                "Each requested measure must be a column of 'x'; RMSEA variants ",
                "('rmsea', 'rmsea.scaled', 'rmsea.robust', ...) are never ",
                "substituted for one another."
            )
        }
        measures <- unique(measures)
    }
    if (length(measures) == 0L) {
        stop(
            "No fit-measure columns available in 'x'. Re-run cluster_fit() ",
            "with fit_measures requesting e.g. 'rmsea' or 'srmr'."
        )
    }

    n_total <- nrow(x)
    for (m in measures) {
        values <- x[[m]]
        # Older all-failure results used untyped NA for entire measure columns.
        legacy_missing <- is.logical(values) && !is.object(values) && all(is.na(values))
        if (length(values) != n_total || !is.null(dim(values)) ||
            !((is.numeric(values) && !is.complex(values)) || legacy_missing)) {
            stop("Measure column '", m, "' must be a real numeric vector.",
                 call. = FALSE)
        }
    }

    # --- validate cutoffs -------------------------------------------------
    if (!is.null(cutoffs)) {
        if (!is.numeric(cutoffs) || is.null(names(cutoffs)) ||
            any(!nzchar(names(cutoffs))) || anyNA(cutoffs) ||
            any(!is.finite(cutoffs))) {
            stop(
                "cutoffs must be NULL or a named numeric vector of finite ",
                "thresholds (e.g., c(rmsea = 0.10))."
            )
        }
        unknown <- setdiff(names(cutoffs), measures)
        if (length(unknown) > 0L) {
            stop(
                "cutoffs name measures not requested: ",
                paste(unknown, collapse = ", "), "."
            )
        }
        if (anyDuplicated(names(cutoffs))) {
            stop("cutoffs must not contain duplicate names.")
        }
    }

    # --- admissibility bookkeeping over the FULL input --------------------
    if ("admissible" %in% names(x)) {
        adm <- x[["admissible"]]
        if (!is.logical(adm) || !is.null(dim(adm)) || length(adm) != n_total) {
            stop("The 'admissible' column must be a logical vector.", call. = FALSE)
        }
        n_inadmissible <- sum(!is.na(adm) & !adm)
        n_unknown <- sum(is.na(adm))
    } else {
        adm <- NULL
        n_inadmissible <- 0L
        n_unknown <- 0L
    }

    if (admissible) {
        if (is.null(adm)) {
            stop(
                "admissible = TRUE requires an 'admissible' column in 'x'. ",
                "Set admissible = FALSE to skip the filter."
            )
        }
        keep <- !is.na(adm) & adm
    } else {
        keep <- rep_len(TRUE, n_total)
    }

    n_eligible <- sum(keep)

    # RMSEA variants and SRMR are nonnegative measures by definition; negative
    # values are invalid and count as unusable. Other explicitly selected
    # measures are not assumed nonnegative.
    nonnegative <- function(m) {
        grepl("^rmsea", m) || identical(m, "srmr")
    }

    # --- per-measure distribution summaries -------------------------------
    rows <- lapply(measures, function(m) {
        vals <- x[[m]][keep]
        usable <- is.finite(vals) & !is.na(vals) & (!nonnegative(m) | vals >= 0)
        n_used <- sum(usable)
        used <- vals[usable]
        if (n_used > 0L) {
            qs <- unname(stats::quantile(used, c(0.25, 0.5, 0.75, 0.9), type = 7, na.rm = TRUE))
            q25 <- qs[1]; med <- qs[2]; q75 <- qs[3]; q90 <- qs[4]
            iqr <- q75 - q25
        } else {
            q25 <- med <- q75 <- q90 <- iqr <- NA_real_
        }
        cutoff <- if (!is.null(cutoffs) && m %in% names(cutoffs)) {
            as.numeric(cutoffs[[m]])
        } else {
            NA_real_
        }
        prop <- if (!is.na(cutoff) && n_used > 0L) {
            sum(used <= cutoff) / n_used
        } else {
            NA_real_
        }
        data.frame(
            measure = m,
            n_total = n_total,
            n_eligible = n_eligible,
            n_used = n_used,
            n_unusable = n_eligible - n_used,
            n_inadmissible = n_inadmissible,
            n_admissibility_unknown = n_unknown,
            q25 = q25,
            median = med,
            q75 = q75,
            q90 = q90,
            iqr = iqr,
            cutoff = cutoff,
            proportion_at_or_below = prop,
            stringsAsFactors = FALSE
        )
    })

    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}
