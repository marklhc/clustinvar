# Common certification for the distributed MLM endpoints.
.profile_mlm_issue <- function(profiling) {
    defaults <- .metric_control(list())
    p <- profiling$summary
    if (is.null(profiling$lr) || !identical(p$status, "score_converged") ||
        !isTRUE(p$interior)) {
        return("A score-converged interior profile with a verified unscaled LR is required.")
    }
    if (!isTRUE(p$score_decrement < defaults$score_tolerance) ||
        !isTRUE(p$max_nuisance_decrement <= defaults$nuisance_tolerance)) {
        return(paste("The profile did not meet the default score and nuisance tolerances",
                     "required for the scaled test; relaxed profile controls do not change these requirements."))
    }
    NULL
}

.profile_mlm_sb <- function(reference, target, expected_df, n, level) {
    df <- target$df - reference$df
    scale <- (target$trace - reference$trace) / df
    invalid <- "Invalid joint Satorra-Bentler test or scaling factor."
    if (!isTRUE(df == expected_df && df > 0 && target$df > 0 &&
                ((reference$df == 0 && reference$trace == 0) ||
                 (reference$df > 0 && is.finite(reference$trace) && reference$trace > 0)) &&
                is.finite(target$trace) && target$trace > 0 &&
                is.finite(scale) && scale > 0)) stop(invalid, call. = FALSE)
    # lavaan's SB2001 drops the less restricted endpoint's trace at
    # positive-df perfect fit. This would not use the trace difference.
    if (reference$df > 0 && isTRUE(all.equal(reference$chisq, 0))) {
        stop(invalid, " The positive-df ", level, " statistic is numerically zero ",
             "and lavaan's perfect-fit override would drop its nonzero trace.", call. = FALSE)
    }
    if (!isTRUE(is.finite(reference$chisq) && reference$chisq >= 0 &&
                is.finite(target$chisq) && target$chisq >= 0)) stop(invalid, call. = FALSE)
    nested <- .profile_lr_test(target$chisq, reference$chisq, df, sum(n - 1))
    if (is.null(nested$test)) stop(nested$note, call. = FALSE)
    statistic <- nested$test$statistic / scale
    if (!is.finite(statistic)) stop(invalid, call. = FALSE)
    list(status = "ok", method = "satorra.bentler.2001", statistic = statistic, df = df,
         p_value = stats::pchisq(statistic, df, lower.tail = FALSE),
         log_p_value = stats::pchisq(statistic, df, lower.tail = FALSE, log.p = TRUE),
         scaling_factor = scale)
}

# Arithmetic only. Metric and scalar callers have different eligibility
# rules; the Swain formula is extrapolated to mean restrictions for scalar.
.profile_mlm_swain_index <- function(endpoint, n, p, level) {
    unavailable <- function(reason) list(status = "unavailable", reason = reason)
    j <- length(n)
    df_local <- endpoint$df / j
    effective_n <- 1 / mean(1 / (n - 1))
    # The harmonic size is already on the Wishart n_j - 1 scale.
    factor <- .swain_correction_factor(df_local, effective_n, p, n_minus = FALSE)
    if (!isTRUE(is.finite(factor) && factor > 0 && endpoint$chisq >= 0)) {
        return(unavailable(paste0("Invalid experimental Swain factor or joint ", level, " discrepancy.")))
    }
    rmsea <- sqrt(j * max(factor * endpoint$chisq - endpoint$trace, 0) /
        (sum(n - 1) * endpoint$df))
    if (!isTRUE(is.finite(rmsea))) {
        return(unavailable(paste0("Non-finite experimental Swain ", level, " RMSEA.")))
    }
    list(status = "ok", rmsea_robust = rmsea, correction_factor = factor,
         df_local = df_local, effective_n = effective_n)
}

.profile_mlm_polish_control <- function() {
    .metric_control(list(score_tolerance = 1e-8, objective_tolerance = .Machine$double.eps))
}

.profile_mlm_certify_polish <- function(polished, level) {
    issue <- .profile_mlm_issue(polished)
    if (!is.null(issue)) {
        stop("The n-weighted robust ", level, " endpoint could not be certified (",
             polished$summary$status, "; score decrement ",
             signif(polished$summary$score_decrement, 4), "). ", issue, call. = FALSE)
    }
}

.profile_mlm_endpoint_stats <- function(blocks, summaries, polished, q) {
    n <- vapply(summaries, function(s) s$moments$n, numeric(1))
    # The n_j / N factors in the pooled Schur information and meat cancel.
    weighted_sum <- function(key) Reduce(`+`, Map(function(b, size) size * b[[key]], blocks, n))
    trace <- sum(vapply(blocks, `[[`, numeric(1), "trace")) -
        sum(diag(.metric_mlm_solve(weighted_sum("information"), weighted_sum("meat"))))
    df <- sum(vapply(blocks, `[[`, numeric(1), "df")) - q
    chisq <- polished$summary$final_chisq
    tolerance <- .profile_discrepancy_tolerance(chisq, 0, sum(n - 1))
    if (!isTRUE(is.finite(chisq) && chisq >= -tolerance && is.finite(trace) && trace > 0 && df > 0)) {
        stop("Invalid robust endpoint discrepancy, trace, or degrees of freedom.", call. = FALSE)
    }
    list(chisq = max(0, chisq), trace = trace, df = df)
}

.profile_mlm_provenance <- function(polished) {
    list(estimation_weights = "n", discrepancy_weights = "n-1",
         trace_source = "distributed.expected.sb", gamma_source = "retained.empirical",
         accepted_updates = polished$summary$accepted_updates,
         evaluations = polished$summary$evaluations,
         initial_score_decrement = polished$trace$score_decrement[1L],
         score_decrement = polished$summary$score_decrement,
         max_nuisance_decrement = polished$summary$max_nuisance_decrement)
}

.profile_mlm_configural_endpoint <- function(fits, summaries, gammas) {
    blocks <- Map(.metric_mlm_configural_block, fits, summaries, names(summaries), gammas)
    sum_component <- function(key) sum(vapply(blocks, `[[`, numeric(1), key))
    list(chisq = sum_component("chisq"), trace = sum_component("trace"), df = sum_component("df"))
}

.scalar_mlm_endpoint <- function(cfg, summaries, profiling, gammas) {
    polished <- .scalar_run_profile(profiling$coordinates, summaries, cfg, max_steps = 30L,
        control = .profile_mlm_polish_control(), baseline = FALSE,
        initial_state = profiling$state, n_weighted = TRUE)
    .profile_mlm_certify_polish(polished, "scalar")
    # Center the common tangent basis at one marker origin for all groups.
    # This is a shared linear shear, not a change to any model moment.
    marker_origin <- mean(vapply(summaries, function(s) s$moments$mean[[s$marker]], numeric(1)))
    blocks <- Map(function(fit, s, gamma) {
        block <- .scalar_mlm_trace_block(fit, s, polished$coordinates, gamma, marker_origin)
        if (!isTRUE(lavaan::lavInspect(fit, "test")$standard$df == block$df)) {
            stop("Conditional scalar degrees of freedom do not match the scalar tangent.", call. = FALSE)
        }
        block
    }, polished$fits, summaries, gammas)
    list(stats = .profile_mlm_endpoint_stats(blocks, summaries, polished, length(profiling$coordinates)),
         endpoint = c(.profile_mlm_provenance(polished), list(coordinates = polished$coordinates)))
}

.scalar_mlm_trace_block <- function(fit, s, coordinates, gamma, marker_origin = 0) {
    vars <- s$indicators
    p <- length(vars)
    q <- p - 1L
    t <- .scalar_tangent(coordinates, fit, s$factor, vars, s$residual_pair_names, marker_origin)
    implied <- lavaan::lavInspect(fit, "implied")
    sd <- sqrt(diag(s$moments$covariance))
    if (!isTRUE(all(abs(implied$mean[vars] - t$mu) <= 1e-8 * sd) &&
                all(abs(implied$cov[vars, vars] - t$sigma) <= 1e-8 * outer(sd, sd)))) {
        stop("Conditional scalar moments do not match the shared ratios and contrasts.", call. = FALSE)
    }
    lower <- lower.tri(t$sigma, diag = TRUE)
    W <- matrix(0, nrow(gamma), ncol(gamma))
    means <- seq_len(p)
    W[means, means] <- t$precision
    W[-means, -means] <- .profile_mlm_cov_weight(t$precision, lower)
    D <- rbind(t$d_mu, vapply(t$derivatives, function(d) d[lower], numeric(sum(lower))))
    # Mean/covariance off-diagonals of W vanish, but those of Gamma do not.
    .profile_mlm_trace_block(W, D, 2L * q, gamma)
}

.scalar_mlm_inference <- function(cfg, summaries, profiling, scalar_rmsea_swain = FALSE) {
    unavailable <- function(reason) list(status = "unavailable", reason = reason)
    guarded <- function(expr) {
        handler <- function(e) unavailable(conditionMessage(e))
        tryCatch(expr, warning = handler, error = handler)
    }
    empty <- function(reason) {
        diagnostic <- unavailable(reason)
        indices <- c(diagnostic, list(vs_configural = diagnostic, vs_metric = diagnostic))
        if (scalar_rmsea_swain) indices$swain <- diagnostic
        list(likelihood_ratio_scaled = c(diagnostic, list(reference = "configural", target = "scalar")),
             likelihood_ratio_scaled_vs_metric = c(diagnostic, list(reference = "metric", target = "scalar")),
             fit_indices = indices)
    }
    issue <- .profile_mlm_issue(profiling)
    if (!is.null(issue)) return(empty(issue))
    fits <- .stored_cluster_lavaan_fits(cfg)[names(summaries)]
    gammas <- guarded(Map(.profile_mlm_case_gamma, fits, summaries, names(summaries)))
    if (identical(gammas$status, "unavailable")) return(empty(gammas$reason))
    n <- vapply(summaries, function(s) s$moments$n, numeric(1))
    vars <- summaries[[1L]]$indicators
    q <- length(vars) - 1L
    step_df <- q * (length(n) - 1L)
    if (!isTRUE(profiling$lr$df == 2L * step_df)) {
        return(empty("Scalar profile degrees of freedom do not match the two joint equality steps."))
    }
    scalar <- guarded(.scalar_mlm_endpoint(cfg, summaries, profiling, gammas))
    if (identical(scalar$status, "unavailable")) return(empty(scalar$reason))
    configural <- guarded(list(stats = .profile_mlm_configural_endpoint(fits, summaries, gammas)))
    metric <- guarded(.metric_mlm_endpoint(cfg, summaries,
        stats::setNames(scalar$endpoint$coordinates[seq_len(q)], vars[-1L]),
        Map(.profile_mlm_cov_gamma, gammas, summaries)))

    compare <- function(reference, level) {
        result <- if (identical(reference$status, "unavailable")) reference else guarded({
            s <- scalar$stats
            r <- reference$stats
            dif <- if (identical(level, "configural")) 2L * step_df else step_df
            ans <- .profile_mlm_sb(r, s, dif, n, level)
            ans$joint_reference_chisq <- r$chisq
            ans$joint_scalar_chisq <- s$chisq
            ans$reference_trace <- r$trace
            ans$scalar_trace <- s$trace
            ans
        })
        result$reference <- level
        result$target <- "scalar"
        result
    }
    vs_cfg <- compare(configural, "configural")
    vs_metric <- compare(metric, "metric")
    difference <- function(comparison, reference) {
        if (identical(comparison$status, "unavailable")) return(unavailable(comparison$reason))
        x <- .metric_mlm_fit_indices(reference$stats, scalar$stats, n)
        x$rmsea_robust <- NULL
        x
    }
    s <- scalar$stats
    rmsea <- sqrt(length(n) * max(s$chisq - s$trace, 0) / (sum(n - 1) * s$df))
    indices <- if (is.finite(rmsea)) list(status = "ok", rmsea_robust = rmsea) else
        unavailable("Non-finite joint robust scalar RMSEA.")
    indices$vs_configural <- difference(vs_cfg, configural)
    indices$vs_metric <- difference(vs_metric, metric)
    if (scalar_rmsea_swain) {
        indices$swain <- guarded(.profile_mlm_swain_index(s, n, length(vars), "scalar"))
    }
    list(likelihood_ratio_scaled = vs_cfg, likelihood_ratio_scaled_vs_metric = vs_metric,
         fit_indices = indices, robust_endpoints = list(scalar = scalar$endpoint, metric = metric$endpoint))
}
