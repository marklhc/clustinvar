#' Cluster-Level Likelihood Ratio Tests
#'
#' Performs likelihood ratio tests (LRT) for each cluster, comparing two nested
#' models fitted via [cluster_fit()]. Both inputs must be `cluster_fit` objects
#' created with `return_lavaan = TRUE`.
#'
#' @param fit0 A `cluster_fit` object produced with `return_lavaan = TRUE`.
#'   Typically the more restricted (e.g., fewer factors) model.
#' @param fit1 A `cluster_fit` object produced with `return_lavaan = TRUE`.
#'   Typically the less restricted (e.g., more factors) model.
#' @param swain_correction A single `TRUE` or `FALSE`. If `TRUE` (default), applies Swain's (1975)
#'   small-sample correction to the difference chi-square. The correction factor
#'   is computed from the difference degrees of freedom (`df.diff`), the cluster
#'   sample size (`n_j`), and the number of observed variables (`P`):
#'   `chisq.diff.swain = chisq.diff * c_swain(df.diff, n_j, P)`.
#'   Under Wishart likelihood the effective sample size is `n_j - 1`.
#'   This difference-df correction is a heuristic extension of Swain's
#'   covariance-model correction, including when applied to robust LRTs.
#'   Both endpoint tests must be verified covariance-only tests. Mean-only
#'   differences and endpoints with restricted or unverified means do not
#'   receive the correction: the corrected columns are `NA` for those
#'   clusters, with an explanation in `note`. The lavaan LRT is unchanged.
#' @param adjust `NULL` or a single p-value adjustment method (or unambiguous
#'   prefix) across clusters,
#'   passed to [stats::p.adjust()]. Defaults to `"BH"` (Benjamini-Hochberg).
#'   Set to `NULL` or `"none"` to skip adjustment. Each p-value column is
#'   adjusted separately over its nonmissing values without an explicit `n`.
#'   Missing entries remain missing; selecting or filtering results later
#'   does not recompute the adjustment.
#'
#' @return A data frame with class `"cluster_lrt"` and one row per cluster,
#'   containing:
#'   \describe{
#'     \item{cluster}{Cluster identifier}
#'     \item{n_j}{Sample size shared by the two per-cluster fits}
#'     \item{chisq.diff}{Chi-square difference between models}
#'     \item{df.diff}{Degrees of freedom difference}
#'     \item{pvalue}{P-value for the LRT}
#'     \item{note}{Diagnostics; empty string if no issues}
#'   }
#'   If `swain_correction = TRUE`, additional columns are appended:
#'   \describe{
#'     \item{chisq.diff.swain}{Swain-corrected chi-square difference}
#'     \item{pvalue.swain}{Swain-corrected p-value}
#'   }
#'   If adjustment is enabled, adjusted p-value columns (`pvalue.adj` and/or
#'   `pvalue.swain.adj`) are also added.
#'
#' @details Orders models by their median degrees of freedom and delegates each
#'   comparison to [lavaan::lavTestLRT()]. The caller must supply nested models;
#'   degrees of freedom alone do not establish nesting. Models must use the same
#'   observed variables, observations or sample moments, likelihood, and
#'   compatible estimators. For covariance-input fits, sufficient statistics
#'   (covariance, means when present, and sample size) must match.
#'   Auxiliary Browne residual tests do not affect compatibility. If a Browne
#'   test is selected as `standard.test` or `scaled.test`, that role must match
#'   between models. With common scaled tests, the first common family in the
#'   less restricted fit's test order is passed to lavaan by name. Without a
#'   scaled test, matched Browne selections still give the ordinary likelihood
#'   ratio for ML fits, not a difference of Browne residual statistics. The
#'   reported endpoint statistics and retained fits are not changed. To
#'   request a Browne residual difference test for eligible models, call
#'   [lavaan::lavTestLRT()] with the corresponding `type` on the retained fits.
#'   Failed or unmatched clusters appear with `NA` statistics and a diagnostic
#'   note. If lavaan's NET check indicates non-nesting, the warning is also
#'   recorded in `note` for the affected cluster without changing its results.
#'   Stored lavaan fits supply df even when it was not requested as a fit
#'   measure. The result records likelihood and the difference in `n_constrained`
#'   counts for subsequent pooling. It also verifies provenance for the
#'   optional multigroup RMSEA-D in [pool_cluster_chisq()]. Subsetting with
#'   `[` retains cluster IDs and this metadata whenever the result is still
#'   a `cluster_lrt` data frame, even if the `cluster` column is dropped.
#'
#'   Cluster IDs are matched exactly as character keys and returned as character
#'   labels. If both inputs have numeric IDs, rows are ordered numerically; if
#'   both have factor IDs, rows follow the first input's factor levels, then
#'   any additional levels from the second. Otherwise rows are ordered by
#'   character key. Column subsetting that retains the `cluster_fit` class
#'   preserves the IDs and their type, even if the `cluster` column is dropped.
#' @importFrom stats median
#' @importFrom utils tail
#'
#' @examples
#' library(lavaan)
#' data(Demo.twolevel)
#' demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
#'
#' efa_1 <- cluster_fit(
#'   demo_subset[, c("cluster", "y1", "y2", "y3", "y4", "y5", "y6")],
#'   cluster = "cluster",
#'   fit_function = lavaan::efa,
#'   fit_function_args = list(nfactors = 1),
#'   constraint = "none",
#'   return_lavaan = TRUE,
#'   warn = FALSE
#' )
#' efa_2 <- cluster_fit(
#'   demo_subset[, c("cluster", "y1", "y2", "y3", "y4", "y5", "y6")],
#'   cluster = "cluster",
#'   fit_function = lavaan::efa,
#'   fit_function_args = list(nfactors = 2),
#'   constraint = "none",
#'   return_lavaan = TRUE,
#'   warn = FALSE
#' )
#'
#' cluster_lrt(efa_1, efa_2)
#'
#' @export
cluster_lrt <- function(fit0, fit1, swain_correction = TRUE, adjust = "BH") {
    .validate_logical_flag(swain_correction, "swain_correction")
    .validate_adjust(adjust)
    if (!inherits(fit0, "cluster_fit")) {
        stop("`fit0` must be a cluster_fit object.")
    }
    if (!inherits(fit1, "cluster_fit")) {
        stop("`fit1` must be a cluster_fit object.")
    }

    .reject_fiml_sb_inference(fit0)
    .reject_fiml_sb_inference(fit1)
    if (length(attr(fit0, "cluster_partial", exact = TRUE)) ||
        length(attr(fit1, "cluster_partial", exact = TRUE))) {
        stop("`cluster_lrt()` does not support partial metric reference fits. ",
             "For distributed partial metric profiles, use `anova()` on ",
             "`cluster_invariance()` results.", call. = FALSE)
    }
    fits0 <- .stored_cluster_lavaan_fits(fit0)
    fits1 <- .stored_cluster_lavaan_fits(fit1)
    if (is.null(fits0)) {
        stop("`fit0` was not created with return_lavaan = TRUE.")
    }
    if (is.null(fits1)) {
        stop("`fit1` was not created with return_lavaan = TRUE.")
    }
    n_constrained_diff <- .cluster_fit_constraint_count(fit0) -
        .cluster_fit_constraint_count(fit1)

    likelihood0 <- attr(fit0, "likelihood") %||% "normal"
    likelihood1 <- attr(fit1, "likelihood") %||% "normal"
    if (!identical(likelihood0, likelihood1)) {
        stop("Cannot compute LRT: fits use different likelihoods (",
             likelihood0, " vs ", likelihood1,
             "). Re-fit both with the same likelihood option.")
    }
    P0 <- attr(fit0, "P")
    P1 <- attr(fit1, "P")
    if (!is.null(P0) && !is.null(P1) && P0 != P1) {
        stop("Cannot compute LRT: models have different observed variables.")
    }
    P <- P0 %||% P1
    if (!identical(attr(fit0, "is_scaled"), attr(fit1, "is_scaled"))) {
        stop("Cannot compute LRT: models use different estimators (scaled vs unscaled).")
    }
    sig0 <- .lrt_estimator_signature(fits0)
    sig1 <- .lrt_estimator_signature(fits1)
    .check_lrt_signatures(sig0, sig1)

    clusters0 <- .cluster_row_ids(fit0)
    clusters1 <- .cluster_row_ids(fit1)

    keys0 <- as.character(clusters0)
    keys1 <- as.character(clusters1)
    rmsea_issue <- .lrt_rmsea_endpoint_issue(fit0, fit1, keys0, keys1)
    cluster_names <- union(keys0[!is.na(keys0)], keys1[!is.na(keys1)])
    if (is.factor(clusters0) && is.factor(clusters1)) {
        cluster_names <- intersect(union(levels(clusters0), levels(clusters1)), cluster_names)
    } else if (is.numeric(clusters0) && is.numeric(clusters1) &&
               !is.complex(clusters0) && !is.complex(clusters1)) {
        numeric_ids <- c(clusters0, clusters1)[match(cluster_names, c(keys0, keys1))]
        cluster_names <- cluster_names[order(numeric_ids)]
    } else {
        cluster_names <- sort(cluster_names)
    }

    fits0 <- fits0[keys0]
    fits1 <- fits1[keys1]
    fit_df <- function(fit) {
        if (!inherits(fit, "lavaan")) return(NA_real_)
        tryCatch(unname(lavaan::fitMeasures(fit, "df")), error = function(e) NA_real_)
    }
    # Use stored fits so LRTs also work when df was not requested in cluster_fit().
    median_df0 <- median(vapply(fits0, fit_df, numeric(1)), na.rm = TRUE)
    median_df1 <- median(vapply(fits1, fit_df, numeric(1)), na.rm = TRUE)

    if (is.na(median_df0) || is.na(median_df1)) {
        stop("Cannot determine nesting order: no valid degrees of freedom in one or both fits.")
    }

    if (median_df0 >= median_df1) {
        restricted_fits <- fits0
        unrestricted_fits <- fits1
    } else {
        restricted_fits <- fits1
        unrestricted_fits <- fits0
        n_constrained_diff <- -n_constrained_diff
    }

    restricted_index <- match(cluster_names, names(restricted_fits))
    unrestricted_index <- match(cluster_names, names(unrestricted_fits))
    results <- vector("list", length(cluster_names))
    swain_issue <- rep("", length(cluster_names))
    rmsea_checks <- stats::setNames(vector("list", length(cluster_names)), cluster_names)
    for (i in seq_along(cluster_names)) {
        cl_chr <- cluster_names[i]

        if (is.na(restricted_index[i]) || is.na(unrestricted_index[i])) {
            results[[i]] <- list(
                cluster = cl_chr,
                n_j = NA_integer_,
                chisq.diff = NA_real_,
                df.diff = NA_integer_,
                pvalue = NA_real_,
                note = "Cluster not in both fits"
            )
            next
        }

        fit_r <- restricted_fits[[restricted_index[i]]]
        fit_u <- unrestricted_fits[[unrestricted_index[i]]]

        if (is.null(fit_r) || is.null(fit_u) ||
            inherits(fit_r, "try-error") || inherits(fit_u, "try-error")) {
            results[[i]] <- list(
                cluster = cl_chr,
                n_j = NA_integer_,
                chisq.diff = NA_real_,
                df.diff = NA_integer_,
                pvalue = NA_real_,
                note = "One or both per-cluster fits failed"
            )
            next
        }

        .check_lrt_signatures(.lrt_fit_signature(fit_r), .lrt_fit_signature(fit_u))
        vars_r <- lavaan::lavNames(fit_r, "ov")
        vars_u <- lavaan::lavNames(fit_u, "ov")
        if (!setequal(vars_r, vars_u)) {
            stop("Cannot compute LRT for cluster '", cl_chr,
                 "': models have different observed variables.")
        }
        data_r <- tryCatch(lavaan::lavInspect(fit_r, "data"), error = function(e) NULL)
        data_u <- tryCatch(lavaan::lavInspect(fit_u, "data"), error = function(e) NULL)
        if (!is.null(data_r) && !is.null(data_u)) {
            data_r <- data_r[, vars_r, drop = FALSE]
            data_u <- data_u[, vars_r, drop = FALSE]
            compatible_input <- isTRUE(all.equal(data_r, data_u,
                check.attributes = FALSE, tolerance = 0))
        } else {
            moments_r <- .lrt_sample_moments(fit_r, vars_r)
            moments_u <- .lrt_sample_moments(fit_u, vars_r)
            compatible_input <- !is.null(moments_r) && !is.null(moments_u) &&
                isTRUE(all.equal(moments_r, moments_u,
                    check.attributes = FALSE, tolerance = 1e-12))
        }
        if (!compatible_input) {
            stop("Cannot compute LRT for cluster '", cl_chr,
                 "': models were fitted to different data or sample moments.")
        }

        n_j <- tryCatch(
            lavaan::lavInspect(fit_u, "nobs"),
            error = function(e) NA_integer_
        )

        # lavaan's default can use an index from one model to select a test
        # from the other. Resolve the first shared scaled family by name,
        # without changing the order or contents of either retained fit.
        scaled_r <- .lrt_scaled_test_names(fit_r)
        scaled_u <- .lrt_scaled_test_names(fit_u)
        common_scaled <- intersect(scaled_u, scaled_r)
        lrt_test <- if (length(common_scaled)) common_scaled[[1L]] else "default"
        lrt_r <- if (length(common_scaled)) .lrt_comparison_fit(fit_r) else fit_r
        lrt_u <- if (length(common_scaled)) .lrt_comparison_fit(fit_u) else fit_u
        net_note <- ""
        lrt <- tryCatch(
            withCallingHandlers(lavaan::lavTestLRT(lrt_r, lrt_u, test = lrt_test), warning = function(w) {
                # Record the diagnostic without suppressing lavaan's warning.
                message <- conditionMessage(w)
                if (grepl("NET check", message, fixed = TRUE) &&
                    grepl("does not appear to be nested", message, fixed = TRUE)) {
                    net_note <<- "Lavaan's NET check indicates the endpoint models are not nested."
                }
            }),
            error = function(e) NULL
        )

        if (is.null(lrt)) {
            results[[i]] <- list(
                cluster = cl_chr,
                n_j = as.integer(n_j),
                chisq.diff = NA_real_,
                df.diff = NA_integer_,
                pvalue = NA_real_,
                note = .append_fit_note("lavTestLRT failed", net_note)
            )
            next
        }

        lrt_row <- tail(lrt, 1)

        chisq_diff <- as.numeric(lrt_row[["Chisq diff"]])
        df_diff <- as.integer(lrt_row[["Df diff"]])
        pval <- as.numeric(lrt_row[["Pr(>Chisq)"]])

        # lavaan can return an ordinary difference when a requested scaled
        # difference is undefined. Check the retained test records for this
        # pair: an estimator alias alone does not establish a scaled test.
        scaled_fallback <- identical(attr(lrt, "scaled", exact = TRUE), FALSE) &&
            length(c(scaled_r, scaled_u)) > 0L
        if (scaled_fallback) {
            chisq_diff <- pval <- NA_real_
        }
        if (!is.finite(df_diff) || df_diff <= 0L) pval <- NA_real_

        if (!nzchar(rmsea_issue) && is.finite(df_diff) && df_diff > 0 &&
            is.finite(chisq_diff) && chisq_diff >= 0) {
            issue <- .lrt_rmsea_pair_issue(
                fit_r, fit_u, likelihood0, chisq_diff, df_diff
            )
            if (!nzchar(issue)) issue <- net_note
            rmsea_checks[[i]] <- list(
                issue = issue,
                values = c(chisq_diff, df_diff, as.integer(n_j))
            )
        }

        if (isTRUE(swain_correction) && !is.null(P) &&
            is.finite(df_diff) && df_diff > 0 && is.finite(chisq_diff) && chisq_diff >= 0) {
            swain_issue[i] <- .ordinary_swain_issue(fit_r)
            if (!nzchar(swain_issue[i])) swain_issue[i] <- .ordinary_swain_issue(fit_u)
        }

        note <- if (!is.finite(df_diff) || df_diff <= 0) {
            "No positive difference degrees of freedom"
        } else if (scaled_fallback) {
            "Robust chi-square difference unavailable; unscaled fallback not reported"
        } else if (!is.finite(chisq_diff) || chisq_diff < 0) {
            "Invalid chi-square difference"
        } else ""
        results[[i]] <- list(
            cluster = cl_chr,
            n_j = as.integer(n_j),
            chisq.diff = chisq_diff,
            df.diff = df_diff,
            pvalue = pval,
            note = .append_fit_note(note, net_note)
        )
    }

    result_df <- do.call(rbind, lapply(results, function(x) as.data.frame(x, stringsAsFactors = FALSE)))

    n_minus <- identical(likelihood0, "wishart")
    if (isTRUE(swain_correction) && !is.null(P)) {
        result_df <- .apply_swain_to_lrt(result_df, P, n_minus = n_minus,
                                         eligible = !nzchar(swain_issue))
        result_df$note <- .append_fit_note(result_df$note, swain_issue)
    }

    if (!is.null(adjust)) {
        result_df <- .adjust_cluster_pvalues(result_df, adjust)
    }

    result <- new_cluster_lrt(result_df,
        swain_correction = isTRUE(swain_correction) && !is.null(P), adjust = adjust)
    attr(result, "likelihood") <- likelihood0
    attr(result, "n_constrained") <- n_constrained_diff
    attr(result, "lrt_rmsea_endpoint_issue") <- rmsea_issue
    attr(result, "lrt_rmsea_checks") <- rmsea_checks
    result
}

.lrt_rmsea_endpoint_issue <- function(fit0, fit1, keys0, keys1) {
    # A zero difference in counts cannot rule out reuse in both models.
    for (fit in list(fit0, fit1)) {
        count <- attr(fit, "n_constrained", exact = TRUE)
        constraint <- attr(fit, "constraint", exact = TRUE)
        if (isTRUE(count > 0) || (!is.null(constraint) && !identical(constraint, "none"))) {
            return('Both endpoint fits must use constraint = "none" and no reused reference estimates.')
        }
        if (!identical(constraint, "none") || !isTRUE(count == 0) ||
            !isTRUE(attr(fit, "likelihood", exact = TRUE) %in% c("normal", "wishart"))) {
            return("Missing endpoint likelihood or reference-constraint provenance; refit both models.")
        }
    }
    valid_keys <- function(keys) length(keys) && !anyNA(keys) &&
        all(nzchar(trimws(keys))) && !anyDuplicated(keys)
    if (!valid_keys(keys0) || !valid_keys(keys1)) {
        return("Both endpoint fits must have unique, known cluster IDs.")
    }
    ""
}

.lrt_rmsea_pair_issue <- function(fit_r, fit_u, likelihood, chisq, df) {
    # The first-fit signature used for compatibility checks is not evidence
    # about every pair, and "chisq.diff" can contain a scaled difference.
    tests <- lapply(list(fit_r, fit_u), function(fit) tryCatch({
        opts <- lavaan::lavInspect(fit, "options")
        test <- lavaan::lavInspect(fit, "test")
        if (!identical(opts$estimator.orig, "ML") || !identical(opts$estimator, "ML") ||
            !identical(opts$likelihood, likelihood) ||
            !identical(opts$missing, "listwise") || !identical(opts$categorical, FALSE) ||
            !identical(opts$bounds, "none") ||
            !isTRUE(lavaan::lavInspect(fit, "ngroups") == 1L) ||
            !isTRUE(lavaan::lavInspect(fit, "nlevels") == 1L) ||
            .lavaan_has_sampling_weights(fit) ||
            !identical(.comparable_lavaan_tests(names(test), opts$standard.test,
                                                opts$scaled.test), "standard")) {
            return(NULL)
        }
        test[["standard"]]
    }, error = function(e) NULL))
    if (any(vapply(tests, is.null, logical(1)))) {
        return(paste("Both fits must be verified ordinary unscaled ML fits",
                     "with matching likelihood, continuous listwise input,",
                     "one group and level, and no parameter bounds."))
    }
    for (fit in list(fit_r, fit_u)) {
        pt <- lavaan::parTable(fit)
        bounds <- intersect(c("lower", "upper"), names(pt))
        has_bounds <- any(vapply(bounds, function(nm) {
            any(is.finite(pt[[nm]][pt$free > 0L]))
        }, logical(1)))
        if (has_bounds || any(pt$op %in% c("<", ">"))) {
            return("Explicit parameter bounds and inequality constraints are unsupported.")
        }
    }
    if (!isTRUE(all.equal(chisq, tests[[1L]]$stat - tests[[2L]]$stat,
                          tolerance = 1e-8)) ||
        !isTRUE(df == tests[[1L]]$df - tests[[2L]]$df)) {
        return("The reported LRT does not match the unscaled standard ML difference.")
    }
    ""
}

.lrt_sample_moments <- function(fit, variables) {
    options <- tryCatch(lavaan::lavInspect(fit, "options"), error = function(e) NULL)
    if (is.null(options) || !identical(options$missing, "listwise") ||
        isTRUE(options$categorical) ||
        !identical(options$estimator.orig %||% options$estimator, "ML")) return(NULL)
    sample_stats <- tryCatch(lavaan::lavInspect(fit, "sampstat"), error = function(e) NULL)
    if (is.null(sample_stats) || is.null(sample_stats$cov)) return(NULL)
    covariance <- tryCatch(sample_stats$cov[variables, variables, drop = FALSE],
                           error = function(e) NULL)
    if (is.null(covariance)) return(NULL)
    mean <- sample_stats$mean
    if (!is.null(mean)) {
        mean <- tryCatch(mean[variables], error = function(e) NULL)
        if (is.null(mean) || any(!is.finite(mean))) return(NULL)
    }
    nobs <- tryCatch(as.numeric(lavaan::lavInspect(fit, "nobs")), error = function(e) NULL)
    if (is.null(nobs) || any(!is.finite(nobs))) return(NULL)
    list(covariance = covariance, mean = mean, nobs = unname(nobs))
}

#' Extract the estimator signature from stored cluster fits
#'
#' Used to verify that two `cluster_fit` objects used compatible estimators
#' before a likelihood-ratio comparison. Reads the original estimator choice
#' (`estimator.orig`) and the robust `test` from the first valid per-cluster
#' lavaan fit. The resolved `estimator` option is not used because lavaan
#' collapses all robust variants (MLR, MLM, ...) to `"ML"`.
#'
#' @param fits Named list of per-cluster lavaan objects (some possibly `NULL`
#'   or `"try-error"`).
#'
#' @return A named character vector with elements `estimator`, `test`,
#'   `standard.test`, and `scaled.test`. The last two elements identify a
#'   selected Browne test (empty otherwise). Returns `NULL` if no valid lavaan
#'   fit is available.
#' @keywords internal
.lrt_estimator_signature <- function(fits) {
    valid <- Filter(function(f) inherits(f, "lavaan"), fits)
    if (length(valid) == 0L) {
        return(NULL)
    }
    .lrt_fit_signature(valid[[1L]])
}

.lrt_fit_signature <- function(fit) {
    opts <- lavaan::lavInspect(fit, "options")
    est <- opts$estimator.orig %||% opts$estimator
    c(
        estimator = if (is.null(est)) "" else as.character(est),
        test = paste(.comparable_lavaan_tests(opts$test, opts$standard.test,
                                             opts$scaled.test), collapse = ","),
        .lavaan_browne_roles(opts)
    )
}

.check_lrt_signatures <- function(sig0, sig1) {
    if (is.null(sig0) || is.null(sig1) || identical(sig0, sig1)) return(invisible())
    describe <- function(sig) {
        roles <- sig[c("standard.test", "scaled.test")]
        selected <- nzchar(roles)
        details <- if (any(selected)) {
            paste0("; ", paste(names(roles[selected]), roles[selected],
                               sep = " = ", collapse = ", "))
        }
        paste0(sig[["estimator"]], "/", sig[["test"]], details)
    }
    stop("Cannot compute LRT: models use different estimators or robust tests (",
         describe(sig0), " vs ", describe(sig1),
         "). Re-fit both with the same estimator and test options.")
}

.lrt_scaled_test_names <- function(fit) {
    tests <- vapply(fit@test, function(test) {
        (test$test %||% NA_character_)[1L]
    }, character(1))
    intersect(unname(tests), .lavaan_scaled_tests)
}

.lrt_comparison_fit <- function(fit) {
    # lavaan 0.7-3/4 also reads a positional default before honoring `test`.
    # Put auxiliary Browne records last on the comparison copy so that index
    # remains valid when the other endpoint has no auxiliary record.
    auxiliary <- setdiff(.lavaan_browne_tests, .lavaan_browne_roles(fit@Options))
    move <- names(fit@test) %in% auxiliary
    if (any(move)) fit@test <- fit@test[c(which(!move), which(move))]
    fit
}

#' Apply Swain correction to LRT results
#'
#' Computes `chisq.diff.swain = chisq.diff * c_swain(df.diff, n_j, P)` where
#' the Swain correction factor is derived from the difference degrees of freedom,
#' the cluster sample size, and the number of observed variables.
#'
#' @param result_df Data frame with LRT results.
#' @param P Number of observed variables.
#' @param n_minus Logical. If `TRUE`, use `n_j - 1` as the effective sample
#'   size (coherent with the Wishart likelihood).
#' @param eligible Logical vector indicating verified covariance-only rows.
#'
#' @return Data frame with added Swain-corrected difference columns.
#' @keywords internal
.apply_swain_to_lrt <- function(result_df, P, n_minus = FALSE,
                                eligible = rep(TRUE, nrow(result_df))) {
    valid <- is.finite(result_df$df.diff) & result_df$df.diff > 0 &
        is.finite(result_df$n_j) & is.finite(result_df$chisq.diff) & result_df$chisq.diff >= 0
    c_swain_diff <- .swain_correction_factor(
        replace(result_df$df.diff, !eligible, NA_real_),
        result_df$n_j,
        P,
        n_minus = n_minus
    )

    valid <- valid & eligible
    result_df$chisq.diff.swain <- NA_real_
    result_df$pvalue.swain <- NA_real_

    result_df$chisq.diff.swain[valid] <- result_df$chisq.diff[valid] * c_swain_diff[valid]
    result_df$pvalue.swain[valid] <- pchisq(
        result_df$chisq.diff.swain[valid],
        df = result_df$df.diff[valid],
        lower.tail = FALSE
    )

    result_df
}

#' Create a cluster_lrt object
#'
#' Wraps a data frame of per-cluster LRT results with metadata attributes.
#'
#' @param df Data frame with one row per cluster.
#' @param swain_correction Logical. Whether Swain correction was applied.
#' @param adjust Character. P-value adjustment method used.
#'
#' @return A `data.frame` with additional class `"cluster_lrt"` and metadata attributes.
#' @keywords internal
new_cluster_lrt <- function(df, swain_correction, adjust) {
    structure(
        df,
        class = c("cluster_lrt", "data.frame"),
        swain_correction = swain_correction,
        adjust = adjust
    )
}

#' @export
`[.cluster_lrt` <- function(x, i, j, drop) {
    n_args <- nargs() - !missing(drop)
    row_subset <- n_args >= 3L && !missing(i)
    out <- NextMethod("[")
    if (!inherits(out, "cluster_lrt")) return(out)

    for (key in c("likelihood", "n_constrained", "swain_correction", "adjust",
                  "lrt_rmsea_endpoint_issue", "lrt_rmsea_checks")) {
        attr(out, key) <- attr(x, key, exact = TRUE)
    }
    ids <- .cluster_row_ids(x)
    if (row_subset) {
        index <- if (is.character(i)) pmatch(i, row.names(x), duplicates.ok = TRUE) else i
        rows <- seq_len(nrow(x))[index]
        out <- .align_cluster_metadata(out, as.character(ids), rows, nrow(x))
        if (!is.null(ids)) ids <- ids[rows]
    }
    attr(out, "cluster_row_ids") <- if (!"cluster" %in% names(out)) ids
    out
}
