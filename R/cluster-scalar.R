#' Estimate common loading ratios and intercept contrasts across clusters
#'
#' Estimates scalar invariance for independent single-factor configural fits.
#' The minimum-distance (MD) method pools the full covariance of loading-ratio
#' and intercept-contrast estimates. The profile method starts from that MD
#' estimate when available and refines it using separate conditional cluster fits. For
#' loadings only, see [cluster_metric()]; for a single entry point covering
#' the configural, metric, and scalar stages, see [cluster_invariance()].
#'
#' @param x A configural [cluster_fit()] result with stored lavaan fits.
#' @param marker Observed indicator used to normalize loadings and intercepts.
#' @param method `"md"` or `"profile"`.
#' @param clusters Optional cluster IDs to select and re-estimate the pattern.
#' @param max_steps Maximum scoring updates for the nominal profile. Zero is
#'   allowed. Verified MLM inference may separately polish the robust endpoints.
#' @param control Named profile-control list; see [cluster_metric()].
#' @param return_lavaan Retain final conditional lavaan fits (profile only).
#' @param scalar_rmsea_swain Logical. Request a separate experimental Swain
#'   sensitivity estimate for absolute robust scalar RMSEA in a verified MLM
#'   Wishart profile. Default `FALSE`, independent of configural or metric
#'   Swain settings.
#' @inheritParams cluster_metric
#' @details
#' With `profile_e20 = TRUE`, scalar e20 uses the full mean–covariance residual
#' spectrum, including its cross-covariances, with common ratios and contrasts
#' held fixed. This is an experimental extension to mean restrictions. The
#' package fits the metric reference internally on the same cohort and takes
#' the difference of the corrected sums at the certified n-weighted scalar
#' and metric endpoints. See [cluster_metric()] for the structure of
#' `profile$fit_indices$e20`, the strict cohort rule, and the nominal tail.
#' The comparison is stored in `profile$e20_comparisons$vs_metric`; it is not
#' an LR test and does not change standard inference.
#' Absolute e20 RMSEA and, if `cfi_robust = TRUE`, absolute e20 CFI
#' use the joint scalar trace and df and the uncorrected same-case
#' independence baseline for CFI. Like the scalar e20 endpoint itself,
#' these descriptive indices extrapolate to mean restrictions.
#'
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
#' For a marker with a large common offset, the solver changes its internal
#' coordinates to avoid numerical ill-conditioning. Estimates, uncertainty,
#' and retained fits still use the original observed origin.
#'
#' Requires converged, admissible configural fits. The `"profile"` method
#' requires ordinary ML or MLM Wishart fits with listwise handling.
#' MD requires a usable parameter covariance in every selected cluster.
#' When this requirement fails for an MLM profile, the starting coordinates
#' are componentwise medians of the available configural loading ratios and
#' intercept contrasts. The full selected cohort is still fitted; no MD test
#' or MD uncertainty is reported. This includes cohorts that differ only
#' in retained SE settings with otherwise compatible MLM tests. Ordinary ML
#' profiles still require MD.
#' The `"md"` method additionally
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
#' With MLM, the distributed optimizer still uses the ML Wishart discrepancy,
#' and its profile uncertainty remains model-based. The nominal profile uses
#' `n_j - 1` objective weights and its unscaled LR has only nominal tails.
#' For joint Satorra-Bentler (2001) inference, the scalar endpoint and a
#' separate internal metric endpoint are found by distributed profiling with
#' the `n_j` objective weights used by lavaan's multigroup optimizer. Their
#' reported Wishart discrepancies still use `n_j - 1` weights. No
#' multigroup refit or separate user metric profile is required.
#' The scalar trace projects out cluster-specific nuisance directions before
#' combining the information for the shared ratios and contrasts. It uses
#' default structured expected information and the full verified empirical
#' Gamma of the exact retained complete cases, including the cross-covariance
#' of the observed means and covariances. Custom `nacov` is unsupported.
#' Relaxing `control` does not relax the robust endpoint checks.
#' A comparison can be unavailable even when the scalar endpoint and its
#' absolute index are valid, including when a positive-df reference model
#' triggers lavaan's zero-statistic scaling override.
#'
#' Robust absolute RMSEA subtracts the scalar trace of `U Gamma` from the
#' unscaled scalar discrepancy. Robust RMSEA-D subtracts the difference of
#' the joint traces from the unscaled discrepancy difference for the named
#' reference model; it is not a difference of endpoint RMSEAs. Truncate the
#' resulting excess at zero, multiply by the number of groups `J`, divide
#' by `(N - J) * df`, and take the square root. `N` counts the exact complete
#' cases, and `df` is the endpoint or difference degrees of freedom,
#' respectively. The Wishart RMSEA-D denominator differs from the `N` used
#' in `lavaan::lavTestLRT()`. No intervals are computed.
#'
#' With `scalar_rmsea_swain = TRUE`, the experimental estimate multiplies
#' only the unscaled joint scalar discrepancy by the Swain factor before
#' subtracting the unchanged scalar robust trace. The factor uses the
#' indicator count, joint scalar degrees of freedom divided by `J`
#' (including the mean restrictions), and the harmonic mean of `n_j - 1`
#' for the retained complete-case group sizes `n_j`. The absolute RMSEA
#' denominator remains `(N - J) * df` using the full scalar endpoint `df`.
#' This extrapolates the covariance-only Swain algebra to a joint
#' mean-covariance test. It has no scalar simulation validation; the metric
#' pilots do not establish better bias or calibration for scalar models.
#' It does not change the unadjusted RMSEA, either RMSEA-D, any test, or any
#' p-value.
#'
#' Robust CFI uses the absolute scalar endpoint and the same analytic
#' independence baseline as the metric profile on the same cases (see
#' [cluster_metric()]). It does not require either nested comparison to
#' succeed. Experimental Swain CFI changes only the scalar target
#' discrepancy, using the same factor and eligibility as experimental
#' absolute scalar RMSEA, with the same unvalidated extrapolation to mean
#' restrictions. Both traces and the independence baseline are unchanged.
#'
#' @return An object of class `cluster_scalar`. `common` contains MD and final
#'   estimates and model-based uncertainty; `md` contains Q, degrees of
#'   freedom, tail probabilities, covariance, and descriptive contributions,
#'   or `status = "unavailable"` and a `note` when an MLM profile uses the
#'   covariance-free start. `common$source` describes the start.
#'   `profile` contains optimization diagnostics and (at score convergence) a
#'   configural-versus-scalar likelihood-ratio test. Negative LR differences
#'   within a small machine-precision tolerance scaled by the underlying sample
#'   size are treated as zero; a more negative difference gives a
#'   `likelihood_ratio_note` instead of a test. The profile's `likelihood_ratio`
#'   entry is `NULL` when the test is unavailable. With MLM, its tail areas
#'   are `nominal_p_value` and `nominal_log_p_value`.
#'   For MLM, `profile$likelihood_ratio_scaled` compares scalar against
#'   configural, and `profile$likelihood_ratio_scaled_vs_metric` compares
#'   scalar against metric. Each names the `reference` and `target` and
#'   reports `status = "ok"` with `method`, `statistic`, `df`, `p_value`,
#'   `log_p_value`, `scaling_factor`, `joint_reference_chisq`, and
#'   `joint_scalar_chisq`, `reference_trace`, and `scalar_trace`, or
#'   `status = "unavailable"` with a `reason`. `profile$robust_endpoints`
#'   records the successful scalar and metric endpoints' coordinates,
#'   objective weights, and convergence diagnostics.
#'   `profile$fit_indices` contains its own `status` and the absolute scalar
#'   `rmsea_robust` when available. Its `vs_configural` and `vs_metric`
#'   entries each give a `status` with `rmsea_diff_robust` or a `reason`.
#'   A failed reference endpoint or comparison does not suppress the absolute
#'   fit or the other comparison. If requested, `profile$fit_indices$swain`
#'   reports `status = "ok"`, `rmsea_robust`, `correction_factor`, `df_local`,
#'   and `effective_n`, or `status = "unavailable"` with a `reason`.
#'   The experimental estimate only requires the verified scalar endpoint,
#'   not a valid difference test. Requested `fit_indices$cfi` and
#'   `fit_indices$cfi_swain` entries use the same value and diagnostic
#'   fields as the metric profile. An unavailable baseline affects only CFI.
#'   With `profile_e20 = TRUE`, `profile$fit_indices$e20$rmsea_robust` and
#'   optionally `$cfi_robust` hold the corresponding descriptive indices
#'   when available. The `e20$rmsea` and optional `e20$cfi` entries give
#'   availability and provenance as in [cluster_metric()].
#'   `trace` records accepted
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
#' cfg_mlm <- cluster_fit(dat, cluster = "country", model = model,
#'   constraint = "none", estimator = "MLM", likelihood = "wishart",
#'   meanstructure = TRUE, return_lavaan = TRUE)
#' e20 <- cluster_scalar(cfg_mlm, marker = "item1", profile_e20 = TRUE,
#'   cfi_robust = TRUE)$profile$fit_indices$e20
#' e20[c("rmsea_robust", "cfi_robust")]
#' }
#' @export
cluster_scalar <- function(x, marker, method = c("profile", "md"),
                           clusters = NULL, max_steps = 10L, control = list(),
                           return_lavaan = FALSE, configural_diagnostics = NULL,
                           scalar_rmsea_swain = FALSE,
                           cfi_robust = FALSE, cfi_robust_swain = FALSE,
                           profile_e20 = FALSE) {
    call <- match.call()
    .reject_invariance_wrapper(x, "`x`")
    method <- match.arg(method)
    .validate_logical_flag(scalar_rmsea_swain, "scalar_rmsea_swain")
    .profile_validate_cfi(cfi_robust, cfi_robust_swain, method, "scalar")
    .profile_validate_e20(profile_e20, method, "scalar")
    if (scalar_rmsea_swain && method != "profile") {
        stop("`scalar_rmsea_swain = TRUE` requires `method = \"profile\"`.", call. = FALSE)
    }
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
    collected <- .metric_collect(selected, marker, verify_endpoint = method == "profile",
                                 allow_mlm = method == "profile",
                                 optional_mlm_covariance = method == "profile")
    summaries <- collected$summaries
    covariance_mode <- collected$covariance_mode
    if (method == "profile" && identical(covariance_mode, "robust") &&
        any(vapply(summaries, function(z) is.null(z$moments), logical(1)))) {
        stop("Robust estimators are supported only with `method = \"md\"`; ",
             "the only robust profiles supported use MLM with Wishart likelihood.",
             call. = FALSE)
    }
    if (!all(vapply(summaries, `[[`, logical(1), "mean_structure"))) {
        stop("`cluster_scalar()` requires a mean structure with freely estimated observed intercepts.", call. = FALSE)
    }
    fits <- .stored_cluster_lavaan_fits(selected)
    ids <- collected$ids
    optional_md <- method == "profile" && identical(covariance_mode, "robust")
    marker_origin <- if (method == "profile") .scalar_marker_origin(summaries) else 0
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
        nu_centered <- nu
        nu_centered[1L] <- nu[1L] - marker_origin
        get_covariance <- function() {
            .md_covariance_mode(lavaan::lavInspect(fit, "options"), id)
            .scalar_md_covariance(fit, pt, id, vars, load_rows, int_rows, lambda, nu_centered)
        }
        covariance <- if (optional_md) tryCatch(get_covariance(), error = identity) else get_covariance()
        ratios <- lambda[-1L] / lambda[1L]
        contrast <- nu[-1L] - ratios * nu_centered[1L]
        summary <- summaries[[id]]
        summary$indicators <- vars
        if (!is.null(summary$moments)) {
            summary$moments$covariance <- summary$moments$covariance[vars, vars, drop = FALSE]
            summary$moments$mean <- summary$moments$mean[vars]
        }
        summary$ratios <- stats::setNames(ratios, vars[-1L])
        summary$intercept_contrasts <- stats::setNames(contrast, vars[-1L])
        summary$intercepts <- stats::setNames(nu, vars)
        summary["covariance"] <- list(if (!inherits(covariance, "error")) covariance)
        if (inherits(covariance, "error")) summary$md_note <- conditionMessage(covariance)
        summary$marker <- marker
        summary
    })
    names(scalar_summaries) <- ids
    covariance_source <- if (identical(covariance_mode, "robust")) {
        "robust parameter covariance from lavaan vcov"
    } else {
        "model-based parameter covariance from lavaan vcov"
    }
    get_md <- function() .scalar_md(scalar_summaries, covariance_source)
    md_result <- if (optional_md) tryCatch(get_md(), error = function(e) {
        list(status = "unavailable", note = conditionMessage(e))
    }) else get_md()
    md <- md_result$coordinates
    md_result$coordinates <- NULL
    initial <- md
    source <- "joint loading-ratio/intercept-contrast MD"
    if (is.null(md)) {
        p <- length(scalar_summaries[[1L]]$indicators)
        starts <- lapply(scalar_summaries, function(s) c(s$ratios, s$intercept_contrasts))
        usable <- vapply(starts, function(z) length(z) == 2L * (p - 1L) && all(is.finite(z)), logical(1))
        if (!any(usable)) stop("No finite configural coordinates for a covariance-free scalar start.", call. = FALSE)
        vars <- scalar_summaries[[1L]]$indicators[-1L]
        initial <- stats::setNames(apply(do.call(rbind, starts[usable]), 2L, stats::median),
            c(paste0("ratio_", vars), paste0("intercept_", vars)))
        source <- "median configural ratios and intercept contrasts (no MD covariance)"
    }
    if (marker_origin != 0) {
        q <- length(initial) %/% 2L
        to_raw <- .scalar_origin_transform(q, -marker_origin)
        raw_coordinates <- function(x) stats::setNames(drop(to_raw %*% x), names(x))
        raw_covariance <- function(x) {
            if (is.null(x)) return(NULL)
            out <- to_raw %*% x %*% t(to_raw)
            dimnames(out) <- dimnames(x)
            out
        }
        initial <- raw_coordinates(initial)
        if (!is.null(md)) {
            md <- raw_coordinates(md)
            md_result$covariance <- raw_covariance(md_result$covariance)
        }
        scalar_summaries <- lapply(scalar_summaries, function(s) {
            s$intercept_contrasts <- s$intercept_contrasts - marker_origin * s$ratios
            s["covariance"] <- list(raw_covariance(s$covariance))
            s
        })
    }
    result <- list(call = call, method = method, marker = marker,
        factor = scalar_summaries[[1]]$factor,
        indicators = scalar_summaries[[1]]$indicators, cluster = ids,
        provenance = attr(selected, "provenance"),
        common = list(md = md, md_se = if (!is.null(md)) sqrt(diag(md_result$covariance)),
                      final = initial, source = source,
                      md_se_source = if (!is.null(md)) covariance_source),
        md = md_result,
        profile = list(status = "md_only", accepted_updates = 0L, evaluations = 0L),
        trace = data.frame(),
        diagnostics = list(loading_summaries = scalar_summaries,
                           covariance_mode = covariance_mode))
    if (method == "profile") {
        profiling <- .scalar_run_profile(initial, scalar_summaries, selected, max_steps, controls,
                                         baseline = isTRUE(return_lavaan))
        result$common$final <- profiling$coordinates %||% initial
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
        lr <- profiling$lr
        if (identical(covariance_mode, "robust")) {
            robust <- .scalar_mlm_inference(selected, scalar_summaries, profiling, scalar_rmsea_swain,
                                            cfi_robust, cfi_robust_swain, profile_e20)
            result$profile <- c(result$profile, robust)
            if (!is.null(lr)) {
                lr <- list(statistic = lr$statistic, df = lr$df,
                           nominal_p_value = lr$p_value, nominal_log_p_value = lr$log_p_value,
                           inference = "nominal unscaled chi-square reference under MLM")
            }
        } else if (scalar_rmsea_swain || cfi_robust || cfi_robust_swain) {
            indices <- .profile_cfi_unavailable("Robust CFI requires a verified MLM Wishart profile.",
                                                cfi_robust, cfi_robust_swain)
            if (scalar_rmsea_swain) {
                indices$swain <- .profile_index_unavailable(
                    "Experimental Swain scalar RMSEA requires a verified MLM Wishart profile.")
            }
            result$profile$fit_indices <- indices
        }
        if (profile_e20 && !identical(covariance_mode, "robust")) {
            result$profile <- .profile_attach_e20(result$profile, .profile_e20_unavailable(
                ids, "scalar", "Profile e20 requires a verified raw-case MLM Wishart profile.",
                cfi_robust = cfi_robust))
        }
        result$profile["likelihood_ratio"] <- list(lr)
        if (!is.null(profiling$lr_note)) result$profile$likelihood_ratio_note <- profiling$lr_note
    }
    if (!is.null(stored_diagnostics)) {
        result$diagnostics[[paste0("configural_", configural_diagnostics)]] <- stored_diagnostics
    }
    class(result) <- "cluster_scalar"
    result
}

.scalar_md_covariance <- function(fit, pt, id, vars, load_rows, int_rows, lambda, nu) {
    vc <- tryCatch(lavaan::lavInspect(fit, "vcov"), error = function(e) NULL)
    if (is.null(vc)) stop("Loading/intercept covariance is unavailable for cluster '", id, "'.", call. = FALSE)
    .md_validate_vcov(vc, pt, id, names(lavaan::coef(fit)))
    p <- length(vars)
    q <- p - 1L
    free <- pt$free[c(load_rows, int_rows)]
    cov_parameter <- matrix(0, 2L * p, 2L * p)
    active <- which(free > 0L)
    cov_parameter[active, active] <- vc[free[active], free[active], drop = FALSE]
    ratios <- lambda[-1L] / lambda[1L]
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
    covariance
}

.scalar_md <- function(summaries, covariance_source) {
    missing <- vapply(summaries, function(s) is.null(s$covariance), logical(1))
    if (any(missing)) {
        stop(sum(missing), " clusters lack usable scalar MD covariance. ",
             summaries[[which(missing)[1L]]]$md_note, call. = FALSE)
    }
    precision <- lapply(summaries, function(z) solve(z$covariance))
    md_cov <- solve(Reduce(`+`, precision))
    md <- drop(md_cov %*% Reduce(`+`, Map(function(w, z) {
        w %*% c(z$ratios, z$intercept_contrasts)
    }, precision, summaries)))
    md <- stats::setNames(md, colnames(summaries[[1L]]$covariance))
    contributions <- vapply(seq_along(summaries), function(j) {
        z <- c(summaries[[j]]$ratios, summaries[[j]]$intercept_contrasts)
        d <- z - md
        drop(crossprod(d, precision[[j]] %*% d))
    }, numeric(1))
    names(contributions) <- names(summaries)
    q_stat <- sum(contributions)
    df <- length(md) * (length(summaries) - 1L)
    list(coordinates = md, Q = q_stat, df = df,
         p_value = stats::pchisq(q_stat, df, lower.tail = FALSE),
         log_p_value = stats::pchisq(q_stat, df, lower.tail = FALSE, log.p = TRUE),
         covariance = md_cov, contributions = contributions,
         inference = "asymptotic Wald/minimum-distance equality test",
         covariance_source = covariance_source)
}

#' Print a cluster_scalar object
#'
#' @param x A `cluster_scalar` object from [cluster_scalar()].
#' @param ... Unused.
#' @return Invisibly returns `x`. Prints a header (method, marker, number of
#'   clusters), the MD Q test, and, for the profile method, the status, accepted
#'   updates, the unscaled LR, any joint MLM comparisons or unavailable
#'   diagnostics, and requested robust CFI estimates or their unavailability.
#' @export
print.cluster_scalar <- function(x, ...) {
    cat("<cluster_scalar>", x$method, "method; marker =", x$marker,
        ";", length(x$cluster), "clusters\n")
    if (identical(x$md$status, "unavailable")) {
        cat("Scalar MD unavailable:", x$md$note, "\n")
    } else {
        cat("Scalar MD: Q =", format(x$md$Q), "on", x$md$df,
            "df; p =", format.pval(x$md$p_value), "\n")
    }
    if (x$method == "profile") cat("Profile status:", x$profile$status,
        "; accepted updates =", x$profile$accepted_updates, "\n")
    if (!is.null(x$profile$likelihood_ratio_note)) cat(x$profile$likelihood_ratio_note, "\n")
    lr <- x$profile[["likelihood_ratio"]]
    if (!is.null(lr)) {
        cat("Profile LR =", format(lr$statistic), "on", lr$df,
            if (is.null(lr$nominal_p_value)) "df; p =" else "df; nominal unscaled p =",
            format.pval(lr$nominal_p_value %||% lr$p_value), "\n")
    }
    for (slot in c("likelihood_ratio_scaled", "likelihood_ratio_scaled_vs_metric")) {
        scaled <- x$profile[[slot]]
        if (is.null(scaled)) next
        reference <- if (slot == "likelihood_ratio_scaled") "configural" else "metric"
        if (identical(scaled$status, "ok")) {
            cat("Joint Satorra-Bentler scalar vs", reference, "LR =", format(scaled$statistic),
                "on", scaled$df, "df; p =", format.pval(scaled$p_value), "\n")
        } else {
            cat("Joint Satorra-Bentler scalar vs", reference, "LR unavailable:", scaled$reason, "\n")
        }
    }
    .profile_print_cfi(x$profile$fit_indices)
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
