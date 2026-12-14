#' Estimate common loading ratios and intercept contrasts across clusters
#'
#' Estimates scalar invariance for independent single-factor configural fits.
#' The minimum-distance (MD) method pools the full covariance of loading-ratio
#' and intercept-contrast estimates. The profile method starts from that MD
#' estimate and refines it using separate conditional cluster fits. For
#' loadings only, see [cluster_metric()]; for a single entry point covering
#' the configural, metric, and scalar stages, see [cluster_invariance()].
#'
#' @param x A configural [cluster_fit()] result with stored lavaan fits.
#' @param marker Observed indicator used to normalize loadings and intercepts.
#' @param method `"md"` or `"profile"`.
#' @param clusters Optional cluster IDs to select and re-estimate the pattern.
#' @param max_steps Maximum profile scoring updates. Zero is allowed.
#' @param control Named profile-control list; see [cluster_metric()].
#' @param return_lavaan Retain final conditional lavaan fits (profile only).
#' @inheritParams cluster_metric
#' @details
#' The common coordinates are the loading ratios `lambda_i/lambda_marker` and
#' intercept contrasts `nu_i - (lambda_i/lambda_marker) * nu_marker` for each
#' non-marker indicator. This uses marker-loading-one, marker-intercept-zero
#' identification; cluster-specific factor means remain free. MD uses the full
#' delta-method covariance of all coordinates. The profile method independently
#' refits each cluster at common loadings and intercepts and refines the
#' coordinates by damped expected-information scoring. A likelihood-ratio test
#' against configural fits is reported only after score convergence. Profiling
#' verifies a near-zero gradient and the full Wishart discrepancy (covariance
#' and means) at each configural endpoint, and rejects forced convergence.
#'
#' Requires converged, admissible configural fits with stored
#' covariance matrices. The `"profile"` method requires ordinary ML Wishart fits
#' with expected-information standard errors. The `"md"` method additionally
#' supports the continuous-data robust ML aliases `"MLM"`, `"MLR"`, `"MLMV"`, and
#' `"MLMVS"`, using the full joint loading/intercept delta-method covariance
#' including the loading-intercept cross-blocks. The resulting Q statistic is an
#' asymptotic Wald/minimum-distance equality test against the configural model, not
#' scalar versus metric and not a scaled likelihood-ratio test; no configural
#' scaling factor, shift, Swain correction, or multiple-testing adjustment is
#' applied to Q. A mean structure with freely estimated observed intercepts and
#' factor means fixed to zero is required. Sampling weights, bounds, EFA,
#' additional equality restrictions, and unsupported model structures are
#' rejected. The procedure estimates a cluster-common scalar pattern; it does not
#' impose equal latent means or variances.
#' Regular local identification, interior parameters, independent clusters, and
#' common observed units/origins are assumed; `std.ov = TRUE` is rejected.
#' Robust fits require effective ML, continuous outcomes, and unweighted
#' single-group single-level structure. MD accepts listwise fits or retained
#' MLR fits with normal-likelihood FIML and observed-Hessian, first-order HC0
#' Huber–White covariance. See [cluster_metric()] for the FIML fit settings
#' and assumptions. Do not mix listwise and FIML fits. Complete-case and cluster
#' selection can change the inferential target; `post.check` is not proof of
#' regularity. See [cluster_invariance()] for these assumptions in detail.
#'
#' @return An object of class `cluster_scalar`. `common` contains MD and final
#'   estimates and model-based uncertainty; `md` contains Q, degrees of
#'   freedom, tail probabilities, covariance, and descriptive contributions.
#'   `profile` contains optimization diagnostics and (at score convergence) a
#'   configural-versus-scalar likelihood-ratio test. Negative LR differences
#'   within a small machine-precision tolerance scaled by the underlying sample
#'   size are treated as zero; a more negative difference gives a
#'   `likelihood_ratio_note` instead of a test. The profile's `likelihood_ratio`
#'   entry is `NULL` when the test is unavailable. `trace` records accepted
#'   states. Optional `lavaan_fits` contains conditional fits. With
#'   `configural_diagnostics = "yuan2005"`, `diagnostics$configural_yuan2005` is the
#'   selected Yuan 2005 configural table; `"yuan"` or `"yuan2015"` instead returns
#'   `diagnostics$configural_yuan2015` with the Yuan 2015 columns.
#'   Both tables have stored records and adjusted p-values
#'   preserved, but without the retained configural lavaan fits. Profile
#'   statuses include `finite_step`, `score_converged`, `maximum_steps`,
#'   `objective_stalled`, `line_search_failed`, `nuisance_not_converged`,
#'   `initial_inadmissible`, and `initial_profile_failed`.
#' @examples
#' \dontrun{
#' cfg <- cluster_fit(dat, cluster = "country", model = model,
#'   constraint = "none", estimator = "ML", likelihood = "wishart",
#'   meanstructure = TRUE, se = "standard", information = "expected",
#'   store.vcov = TRUE, return_lavaan = TRUE,
#'   swain_correction = FALSE, adjust = NULL)
#' scalar <- cluster_scalar(cfg, marker = "item1")
#' }
#' @export
cluster_scalar <- function(x, marker, method = c("profile", "md"),
                           clusters = NULL, max_steps = 10L, control = list(),
                           return_lavaan = FALSE, configural_diagnostics = NULL) {
    call <- match.call()
    .reject_invariance_wrapper(x, "`x`")
    method <- match.arg(method)
    if (!inherits(x, "cluster_fit")) stop("`x` must be a cluster_fit object.", call. = FALSE)
    .reject_fiml_sb_inference(x)
    if (!identical(attr(x, "constraint"), "none")) stop("`x` must contain independent configural fits (`constraint = \"none\").", call. = FALSE)
    if (length(marker) != 1L || !is.character(marker) || is.na(marker) || !nzchar(marker)) stop("`marker` must be one observed-indicator name.", call. = FALSE)
    if (!is.numeric(max_steps) || length(max_steps) != 1L || is.na(max_steps) ||
        !is.finite(max_steps) || max_steps < 0 || max_steps > .Machine$integer.max ||
        max_steps != floor(max_steps)) {
        stop("`max_steps` must be a finite nonnegative integer.", call. = FALSE)
    }
    if (!is.logical(return_lavaan) || length(return_lavaan) != 1L || is.na(return_lavaan)) {
        stop("`return_lavaan` must be TRUE or FALSE.", call. = FALSE)
    }
    if (isTRUE(return_lavaan) && method != "profile") {
        stop("`return_lavaan = TRUE` is available only with `method = \"profile\"`.", call. = FALSE)
    }
    selected <- .select_cluster_rows(x, clusters)
    if (nrow(selected) < 2L) stop("At least two selected clusters are required.", call. = FALSE)
    configural_diagnostics <- .resolve_configural_diagnostics(configural_diagnostics)
    stored_diagnostics <- .invariance_configural_diagnostics(selected, configural_diagnostics)
    controls <- .metric_control(control)
    collected <- .metric_collect(selected, marker, verify_endpoint = method == "profile")
    summaries <- collected$summaries
    covariance_mode <- collected$covariance_mode
    if (method == "profile" && identical(covariance_mode, "robust")) {
        stop(
            "Robust estimators are supported only with `method = \"md\"`; the ",
            "profile optimizer remains ordinary-ML Wishart machinery.",
            call. = FALSE
        )
    }
    if (!all(vapply(summaries, `[[`, logical(1), "mean_structure"))) {
        stop("`cluster_scalar()` requires a mean structure with freely estimated observed intercepts.", call. = FALSE)
    }
    fits <- .stored_cluster_lavaan_fits(selected)
    ids <- collected$ids
    scalar_summaries <- lapply(ids, function(id) {
        fit <- fits[[id]]
        pt <- lavaan::parTable(fit)
        vars <- summaries[[id]]$indicators
        marker_i <- match(marker, vars)
        ord <- c(marker_i, setdiff(seq_along(vars), marker_i))
        vars <- vars[ord]
        load_rows <- which(pt$op == "=~")
        load_rows <- load_rows[match(vars, pt$rhs[load_rows])]
        int_rows <- which(pt$op == "~1" & pt$lhs %in% vars)
        int_rows <- int_rows[match(vars, pt$lhs[int_rows])]
        if (anyNA(load_rows) || anyNA(int_rows) || any(pt$free[int_rows] == 0L)) {
            stop("Every cluster must freely estimate all observed intercepts for scalar MD.", call. = FALSE)
        }
        lambda <- pt$est[load_rows]
        nu <- pt$est[int_rows]
        if (!is.finite(nu[1])) stop("Observed intercept estimates are unavailable for cluster '", id, "'.", call. = FALSE)
        vc <- tryCatch(lavaan::lavInspect(fit, "vcov"), error = function(e) NULL)
        if (is.null(vc)) stop("Loading/intercept covariance is unavailable for cluster '", id, "'.", call. = FALSE)
        .md_validate_vcov(vc, pt, id, names(lavaan::coef(fit)))
        parameter_rows <- c(load_rows, int_rows)
        free <- pt$free[parameter_rows]
        cov_parameter <- matrix(0, 2L * length(vars), 2L * length(vars))
        active <- which(free > 0L)
        cov_parameter[active, active] <- vc[free[active], free[active], drop = FALSE]
        p <- length(vars); q <- p - 1L
        ratios <- lambda[-1L] / lambda[1L]
        contrast <- nu[-1L] - ratios * nu[1L]
        d_ratio <- cbind(-lambda[-1L] / lambda[1L]^2, diag(1 / lambda[1L], q))
        d_common <- matrix(0, 2L * q, 2L * p)
        d_common[seq_len(q), seq_len(p)] <- d_ratio
        d_common[q + seq_len(q), seq_len(p)] <- -nu[1L] * d_ratio
        d_common[q + seq_len(q), p + 1L] <- -ratios
        d_common[q + seq_len(q), p + 1L + seq_len(q)] <- diag(q)
        covariance <- d_common %*% cov_parameter %*% t(d_common)
        names_common <- c(paste0("ratio_", vars[-1L]), paste0("intercept_", vars[-1L]))
        dimnames(covariance) <- list(names_common, names_common)
        if (any(!is.finite(covariance)) || inherits(try(chol(covariance), silent = TRUE), "try-error")) {
            stop("Joint loading-ratio/intercept-contrast covariance is not positive definite for cluster '", id, "'.", call. = FALSE)
        }
        summary <- summaries[[id]]
        summary$indicators <- vars
        if (!is.null(summary$moments)) {
            summary$moments$covariance <- summary$moments$covariance[vars, vars, drop = FALSE]
            summary$moments$mean <- summary$moments$mean[vars]
        }
        summary$ratios <- stats::setNames(ratios, vars[-1L])
        summary$intercept_contrasts <- stats::setNames(contrast, vars[-1L])
        summary$intercepts <- stats::setNames(nu, vars)
        summary$covariance <- covariance
        summary$marker <- marker
        summary
    })
    names(scalar_summaries) <- ids
    precision <- lapply(scalar_summaries, function(z) solve(z$covariance))
    md_cov <- solve(Reduce(`+`, precision))
    md <- drop(md_cov %*% Reduce(`+`, Map(function(w, z) {
        w %*% c(z$ratios, z$intercept_contrasts)
    }, precision, scalar_summaries)))
    md_names <- colnames(scalar_summaries[[1]]$covariance)
    md <- stats::setNames(md, md_names)
    contributions <- vapply(seq_along(ids), function(j) {
        z <- c(scalar_summaries[[j]]$ratios, scalar_summaries[[j]]$intercept_contrasts)
        d <- z - md
        drop(crossprod(d, precision[[j]] %*% d))
    }, numeric(1))
    names(contributions) <- ids
    q_stat <- sum(contributions)
    df <- length(md) * (length(ids) - 1L)
    covariance_source <- if (identical(covariance_mode, "robust")) {
        "robust parameter covariance from lavaan vcov"
    } else {
        "model-based parameter covariance from lavaan vcov"
    }
    result <- list(call = call, method = method, marker = marker,
        factor = scalar_summaries[[1]]$factor,
        indicators = scalar_summaries[[1]]$indicators, cluster = ids,
        provenance = attr(selected, "provenance"),
        common = list(md = md, md_se = sqrt(diag(md_cov)), final = md,
                      source = "joint loading-ratio/intercept-contrast MD",
                      md_se_source = covariance_source),
        md = list(Q = q_stat, df = df,
            p_value = stats::pchisq(q_stat, df, lower.tail = FALSE),
            log_p_value = stats::pchisq(q_stat, df, lower.tail = FALSE, log.p = TRUE),
            covariance = md_cov, contributions = contributions,
            inference = "asymptotic Wald/minimum-distance equality test",
            covariance_source = covariance_source),
        profile = list(status = "md_only", accepted_updates = 0L, evaluations = 0L),
        trace = data.frame(),
        diagnostics = list(loading_summaries = scalar_summaries,
                           covariance_mode = covariance_mode))
    if (method == "profile") {
        profiling <- .scalar_run_profile(md, scalar_summaries, selected, max_steps, controls,
                                         baseline = isTRUE(return_lavaan))
        result$common$final <- profiling$coordinates %||% md
        result$common$final_se <- profiling$se
        result$common$profile_covariance <- profiling$covariance
        result$common$profile_uncertainty_source <- "inverse expected efficient profile information; model-based, not robust to misspecification"
        result$profile <- profiling$summary
        result$profile$score <- profiling$score
        result$profile$expected_profile_information <- profiling$information
        result$trace <- profiling$trace
        result$diagnostics$profile_failures <- profiling$failures
        result$diagnostics$cluster_profile <- profiling$cluster_diagnostics
        if (isTRUE(return_lavaan) && !is.null(profiling$fits)) result$lavaan_fits <- profiling$fits
        result$profile["likelihood_ratio"] <- list(profiling$lr)
        if (!is.null(profiling$lr_note)) result$profile$likelihood_ratio_note <- profiling$lr_note
    }
    if (!is.null(stored_diagnostics)) {
        result$diagnostics[[paste0("configural_", configural_diagnostics)]] <- stored_diagnostics
    }
    class(result) <- "cluster_scalar"
    result
}

#' Print a cluster_scalar object
#'
#' @param x A `cluster_scalar` object from [cluster_scalar()].
#' @param ... Unused.
#' @return Invisibly returns `x`. Prints a header (method, marker, number of
#'   clusters), the MD Q test, and, for the profile method, the status and
#'   accepted updates.
#' @export
print.cluster_scalar <- function(x, ...) {
    cat("<cluster_scalar>", x$method, "method; marker =", x$marker,
        ";", length(x$cluster), "clusters\n")
    cat("Scalar MD: Q =", format(x$md$Q), "on", x$md$df,
        "df; p =", format.pval(x$md$p_value), "\n")
    if (x$method == "profile") cat("Profile status:", x$profile$status,
        "; accepted updates =", x$profile$accepted_updates, "\n")
    if (!is.null(x$profile$likelihood_ratio_note)) cat(x$profile$likelihood_ratio_note, "\n")
    invisible(x)
}

#' Summarize a cluster_scalar object
#'
#' @param object A `cluster_scalar` object from [cluster_scalar()].
#' @param ... Unused.
#' @return The object, unchanged. The detailed content is accessible through
#'   its elements (`common`, `md`, `profile`, `diagnostics`).
#' @export
summary.cluster_scalar <- function(object, ...) object
