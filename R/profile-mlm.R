# Common and level-specific inference for the distributed MLM endpoints.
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
    # lavaan's SB2001 uses the target's unscaled statistic instead of the
    # trace difference when the less restricted endpoint fits perfectly.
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

.profile_index_unavailable <- function(reason) list(status = "unavailable", reason = reason)

.profile_index_guard <- function(expr) {
    handler <- function(e) .profile_index_unavailable(conditionMessage(e))
    tryCatch(expr, warning = handler, error = handler)
}

.profile_validate_e20 <- function(profile_e20, method, level) {
    .validate_logical_flag(profile_e20, "profile_e20")
    if (profile_e20 && (method != "profile" || level == "configural")) {
        stop("`profile_e20 = TRUE` requires a metric or scalar model with `method = \"profile\"`.",
             call. = FALSE)
    }
}

# The conditional fits use moments (ordinary ML, without Gamma) from the
# very same configural cases. Compare the spectrum obtained with lavaan's
# conditional derivatives to the analytic conditional SB trace (the trace
# before the shared-coordinate projection), not the joint endpoint trace.
.profile_mlm_conditional_e20 <- function(fit, cases, block, level, mardia) {
    fail <- function(reason) stop(reason, call. = FALSE)
    vars <- lavaan::lavNames(fit, "ov")
    p <- length(vars)
    n <- nrow(cases)
    if (!isTRUE(n > p) || !setequal(vars, colnames(cases)) ||
        !isTRUE(lavaan::lavInspect(fit, "nobs") == n)) {
        fail("conditional fit does not match the retained cases")
    }
    x <- cases[, vars, drop = FALSE]
    sample <- lavaan::lavInspect(fit, "sampstat")
    implied <- lavaan::lavInspect(fit, "implied")
    has_means <- isTRUE(lavaan::lavInspect(fit, "options")$meanstructure)
    means <- seq_len(p)
    center <- colMeans(x)
    sd <- sqrt(diag(sample$cov[vars, vars]))
    x <- sweep(sweep(x, 2L, center, "-"), 2L, sd, "/")
    scale_cov <- function(s) s[vars, vars] / outer(sd, sd)
    sample_cor <- crossprod(x) / (n - 1)
    if (!isTRUE(all(abs(sample_cor - scale_cov(sample$cov)) <= 1e-8)) ||
        (has_means && !isTRUE(all(abs(center - sample$mean[vars]) <= 1e-8 * sd)))) {
        fail("conditional moments do not match the retained cases")
    }
    st <- lavaan::lavInspect(fit, "test")$standard
    df <- block$df
    if (!isTRUE(df > 0 && st$df == df && is.finite(block$trace) && block$trace > 0)) {
        fail("requires a verified positive-df conditional SB trace")
    }
    lower <- lower.tri(sample_cor, diag = TRUE)
    pairs <- which(lower, arr.ind = TRUE)
    cov_rows <- paste(vars[pairs[, 2L]], vars[pairs[, 1L]], sep = "~~")
    delta <- lavaan::lavInspect(fit, "delta")
    if (!is.matrix(delta) || !all(is.finite(delta)) ||
        !identical(rownames(delta), c(if (has_means) paste0(vars, "~1"), cov_rows))) {
        fail("conditional moment derivative ordering could not be verified")
    }
    full <- identical(level, "scalar")
    if (full && !has_means) fail("scalar e20 requires a mean structure")
    if (!full && has_means) {
        if (!.metric_mlm_swain_free_means(fit, vars, 1L)) {
            fail("conditional metric means are not freely varying")
        }
        delta <- delta[-means, , drop = FALSE]
        delta <- delta[, colSums(delta != 0) > 0, drop = FALSE]
    }
    cov_factor <- sd[pairs[, 1L]] * sd[pairs[, 2L]]
    delta <- delta / c(if (full) sd, cov_factor)
    spectrum <- .yuan2017_spectrum(x, delta, scale_cov(implied$cov), lower, n, df,
                                   mean_structure = full)
    if (!isTRUE(all.equal(spectrum$t1, block$trace, tolerance = 1e-7))) {
        fail("empirical residual spectrum does not reproduce the conditional SB trace")
    }
    scaling <- block$trace / df
    # Match the endpoint's verified Wishart discrepancy and its convention
    # for roundoff-sized negatives.
    chisq <- st$stat
    if (!isTRUE(is.finite(chisq) &&
                chisq >= -.profile_discrepancy_tolerance(chisq, 0, n - 1))) {
        fail("invalid conditional Wishart discrepancy")
    }
    base <- max(chisq, 0) / scaling
    correction <- .yuan2017_e20(n, p, df, spectrum$rank, spectrum$t1, spectrum$t2,
                                mardia[["skew"]], mardia[["kurt"]], base, spectrum$eigenvalues)
    c(list(n = n, df = df, base_statistic = base, scaling_factor = scaling,
           extrapolation = .yuan2017_extrapolation(n, p)),
      spectrum[c("rank", "t1", "t2")], correction)
}

.profile_e20_summary <- function(ids, level, compute, joint_df = NA_real_) {
    records <- lapply(ids, function(id) {
        info <- .profile_index_guard(compute(id))
        reason <- info$reason %||% info$issue %||% ""
        data.frame(cluster = id, endpoint = level,
                   n = info$n %||% NA_real_, df = info$df %||% NA_real_,
                   statistic = info$statistic %||% NA_real_, factor = info$factor %||% NA_real_,
                   base_statistic = info$base_statistic %||% NA_real_,
                   scaling_factor = info$scaling_factor %||% NA_real_,
                   rank = info$rank %||% NA_real_, t1 = info$t1 %||% NA_real_,
                   t2 = info$t2 %||% NA_real_, extrapolation = info$extrapolation %||% NA_character_,
                   reason = reason, stringsAsFactors = FALSE)
    })
    rows <- do.call(rbind, records)
    bad <- nzchar(rows$reason)
    issues <- rows[bad, c("cluster", "endpoint", "reason"), drop = FALSE]
    ok <- !any(bad) && length(ids) > 0L && is.finite(joint_df)
    list(status = if (ok) "ok" else "unavailable", endpoint = level,
         statistic = if (ok) sum(rows$statistic) else NA_real_,
         joint_df = joint_df, conditional_df = if (ok) sum(rows$df) else NA_real_,
         per_cluster = rows, issues = issues,
         interpretation = if (level == "scalar") "Experimental e20 extension to mean restrictions")
}

.profile_e20_compare <- function(target, reference, df) {
    issues <- rbind(target$issues, reference$issues)
    a <- target$per_cluster
    b <- reference$per_cluster
    j <- match(a$cluster, b$cluster)
    mismatch <- is.na(j) | (!is.na(a$n) & !is.na(b$n[j]) & a$n != b$n[j])
    differing <- union(a$cluster[mismatch], setdiff(b$cluster, a$cluster))
    if (length(differing)) {
        issues <- rbind(issues, data.frame(cluster = differing, endpoint = reference$endpoint,
            reason = "Endpoints do not use the same retained cohort; refit both endpoints."))
    }
    ok <- identical(target$status, "ok") && identical(reference$status, "ok") &&
        !nrow(issues) && isTRUE(df > 0 && df == target$joint_df - reference$joint_df)
    difference <- if (ok) target$statistic - reference$statistic else NA_real_
    list(status = if (ok) "ok" else "unavailable",
         method = "e20 chi-square difference (nominal)",
         target = target$endpoint, reference = reference$endpoint,
         target_statistic = target$statistic, reference_statistic = reference$statistic,
         statistic = difference, df = df,
         nominal_p_value = if (ok && difference >= 0) stats::pchisq(difference, df, lower.tail = FALSE) else NA_real_,
         issues = issues,
         reason = if (!ok) target$reason %||% reference$reason %||%
             if (!nrow(issues)) "Joint profile difference degrees of freedom could not be verified.")
}

.profile_e20_output <- function(target, reference, df) {
    comparison <- .profile_e20_compare(target, reference, df)
    target$reference <- reference
    list(e20 = target, e20_comparisons = stats::setNames(list(comparison),
                                                        paste0("vs_", reference$endpoint)))
}

.profile_e20_blocked <- function(ids, level, reason, issues = NULL) {
    # Preserve the full cohort without attributing a joint failure to each row.
    out <- .profile_e20_summary(ids, level, function(id) list())
    out$reason <- reason
    if (!is.null(issues)) out$issues <- issues
    out
}

.profile_e20_unavailable <- function(ids, level, reason, issues = NULL, cfi_robust = FALSE) {
    blocked <- if (is.null(issues)) reason else
        "Joint profile e20 computation blocked by stored configural verification; see issues."
    target <- .profile_e20_blocked(ids, level, blocked, issues)
    target <- .profile_e20_absolute(target, cfi_robust = cfi_robust)
    reference <- if (level == "metric") "configural" else "metric"
    ref <- .profile_e20_blocked(ids, reference, "The same-cohort reference was not evaluated.")
    .profile_e20_output(target, ref, NA_real_)
}

.profile_e20_endpoint <- function(endpoint, summaries, inputs, level) {
    if (identical(endpoint$status, "unavailable")) {
        return(.profile_e20_blocked(names(summaries), level, endpoint$reason))
    }
    .profile_e20_summary(names(summaries), level, function(id) {
        block <- endpoint$blocks[[id]]
        mardia <- inputs$mardia[[id]]
        info <- if (identical(mardia$status, "unavailable")) mardia else
            .profile_index_guard(.profile_mlm_conditional_e20(
                endpoint$fits[[id]], inputs$cases[[id]], block, level, mardia$value))
        if (identical(info$status, "unavailable")) {
            n <- summaries[[id]]$moments$n
            p <- length(summaries[[id]]$indicators)
            info <- c(info, list(n = n, df = block$df, extrapolation = .yuan2017_extrapolation(n, p)))
        }
        info
    }, joint_df = endpoint$stats$df %||% NA_real_)
}

.profile_e20_inputs <- function(cfg, fits, summaries) {
    ids <- names(summaries)
    rows <- match(ids, .pool_cluster_ids(cfg))
    stored_tests <- attr(cfg, "robust_test", exact = TRUE)
    same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-8))
    issues <- Map(function(id, row, fit) {
        test <- lavaan::lavInspect(fit, "test")
        standard <- test$standard
        sb <- test$satorra.bentler
        actual <- list(n_j = lavaan::lavInspect(fit, "nobs"),
                       chisq = standard$stat, df = standard$df,
                       chisq.scaled = sb$stat, df.scaled = sb$df,
                       chisq.scaling.factor = sb$scaling.factor)
        fields <- intersect(names(actual), names(cfg))
        mismatch <- fields[!vapply(fields, function(name) {
            same(cfg[[name]][row], actual[[name]])
        }, logical(1))]
        record <- stored_tests[[id]]
        if (!is.null(record)) {
            recorded <- list(statistic = sb$stat, df = sb$df, scaling_factor = sb$scaling.factor)
            fields <- intersect(names(recorded), names(record))
            mismatch <- c(mismatch, sprintf("robust_test.%s", fields[!vapply(fields, function(name) {
                same(record[[name]], recorded[[name]])
            }, logical(1))]))
        }
        if (length(mismatch)) {
            data.frame(cluster = id, endpoint = "configural", reason = paste0(
                "Retained fit disagrees with stored configural results: ",
                paste(mismatch, collapse = ", "), "."))
        }
    }, ids, rows, fits)
    issues <- do.call(rbind, issues)
    if (!is.null(issues)) return(list(issues = issues))

    # Both endpoints share the verified cases and their case-only predictors.
    cases <- lapply(fits, lavaan::lavInspect, what = "data")
    mardia <- Map(function(x, s) .profile_index_guard({
        vars <- s$indicators
        sd <- sqrt(diag(s$moments$covariance[vars, vars]))
        x <- x[, vars, drop = FALSE]
        x <- sweep(sweep(x, 2L, colMeans(x), "-"), 2L, sd, "/")
        n <- nrow(x)
        list(value = .yuan2017_wishart_mardia(x, crossprod(x) / (n - 1), n))
    }), cases, summaries)
    list(cases = cases, mardia = mardia)
}

.profile_attach_e20 <- function(profile, output) {
    profile$fit_indices$e20 <- output$e20
    profile$e20_comparisons <- output$e20_comparisons
    profile
}

.profile_validate_cfi <- function(cfi_robust, cfi_robust_swain, method, level) {
    .validate_logical_flag(cfi_robust, "cfi_robust")
    .validate_logical_flag(cfi_robust_swain, "cfi_robust_swain")
    if ((cfi_robust || cfi_robust_swain) && (method != "profile" || level == "configural")) {
        stop("Robust CFI requests require a metric or scalar model with `method = \"profile\"`.",
             call. = FALSE)
    }
}

.profile_cfi_unavailable <- function(reason, robust, swain) {
    diagnostic <- .profile_index_unavailable(reason)
    result <- list()
    if (robust || swain) result$cfi <- diagnostic
    if (swain) result$cfi_swain <- diagnostic
    result
}

# Print only requested CFI entries; unavailable entries carry their own reason.
.profile_print_cfi <- function(indices) {
    labels <- c(cfi = "Robust CFI", cfi_swain = "Swain-adjusted robust CFI")
    for (slot in names(labels)) {
        entry <- indices[[slot]]
        if (is.null(entry)) next
        if (identical(entry$status, "ok")) {
            cat(labels[[slot]], "=", format(entry$cfi_robust), "\n")
            if (isTRUE(entry$weak_baseline)) {
                cat("  Weak baseline: the clipped denominator cannot distinguish relative fit.\n")
            }
        } else {
            cat(labels[[slot]], "unavailable:", entry$reason, "\n")
        }
    }
    invisible(NULL)
}

# Metric and scalar callers have different eligibility rules; the Swain
# formula is extrapolated to mean restrictions for scalar.
.profile_mlm_swain_factor <- function(endpoint, n, p, level) {
    j <- length(n)
    df_local <- endpoint$df / j
    effective_n <- 1 / mean(1 / (n - 1))
    # The harmonic size is already on the Wishart n_j - 1 scale.
    factor <- .swain_correction_factor(df_local, effective_n, p, n_minus = FALSE)
    if (!isTRUE(is.finite(factor) && factor > 0 && endpoint$chisq >= 0)) {
        return(.profile_index_unavailable(
            paste0("Invalid experimental Swain factor or joint ", level, " discrepancy.")))
    }
    list(status = "ok", correction_factor = factor, df_local = df_local, effective_n = effective_n)
}

.profile_mlm_absolute_rmsea <- function(endpoint, n, level, correction = NULL) {
    if (identical(correction$status, "unavailable")) return(correction)
    factor <- if (is.null(correction)) 1 else correction$correction_factor
    rmsea <- sqrt(length(n) * max(factor * endpoint$chisq - endpoint$trace, 0) /
        (sum(n - 1) * endpoint$df))
    if (!isTRUE(is.finite(rmsea))) {
        family <- if (is.null(correction)) "joint robust" else "experimental Swain"
        return(.profile_index_unavailable(paste("Non-finite", family, level, "RMSEA.")))
    }
    c(list(status = "ok", rmsea_robust = rmsea), correction[names(correction) != "status"])
}

# Free variances and (if present) means are projected out. Expected
# Wishart information on the remaining covariance moments is diagonal,
# with entries 1 / (S_ii * S_kk). Gamma is on the same verified case scale
# used in the target trace; the baseline has no cross-cluster equalities.
.profile_mlm_independence <- function(summaries, cov_gammas) {
    blocks <- Map(function(s, gamma, id) {
        fail <- function(reason) stop(reason, " in cluster '", id, "'.", call. = FALSE)
        S <- s$moments$covariance
        p <- length(s$indicators)
        n <- s$moments$n
        v <- diag(S)
        if (!isTRUE(all(dim(S) == c(p, p)) && all(is.finite(S)) &&
                    all(v > 0) && is.finite(n) && n > 1)) {
            fail("Invalid Wishart moments for the independence baseline")
        }
        R <- stats::cov2cor(S)
        U <- tryCatch(chol(R), error = function(e) NULL)
        if (is.null(U)) fail("Non-positive-definite independence baseline sample correlation")
        chisq <- -2 * (n - 1) * sum(log(diag(U)))
        tol <- .profile_discrepancy_tolerance(chisq, 0, n - 1)
        if (!isTRUE(is.finite(chisq) && chisq >= -tol)) {
            fail("Invalid independence baseline Wishart discrepancy")
        }
        pairs <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)
        off <- pairs[, 1L] != pairs[, 2L]
        if (!is.matrix(gamma) || !identical(dim(gamma), rep(nrow(pairs), 2L))) {
            fail("Invalid covariance Gamma dimensions for the independence baseline")
        }
        sd <- sqrt(v)
        # Divide standard deviations sequentially to avoid forming a
        # variance product that can overflow on otherwise valid scales.
        contribution <- diag(gamma)[off] / sd[pairs[off, 1L]] / sd[pairs[off, 2L]]
        contribution <- contribution / sd[pairs[off, 1L]] / sd[pairs[off, 2L]]
        if (!isTRUE(all(is.finite(contribution) & contribution >= 0))) {
            fail("Invalid independence baseline trace contributions")
        }
        list(chisq = max(chisq, 0), trace = sum(contribution), df = sum(off))
    }, summaries, cov_gammas, names(summaries))
    total <- function(key) sum(vapply(blocks, `[[`, numeric(1), key))
    result <- list(chisq = total("chisq"), trace = total("trace"), df = total("df"),
                   method = "analytic.independence",
                   discrepancy_weights = "n-1", gamma_source = "retained.empirical")
    if (!isTRUE(is.finite(result$chisq) && is.finite(result$trace) &&
                result$trace > 0 && result$df > 0)) {
        stop("Invalid joint independence baseline discrepancy, trace, or degrees of freedom.",
             call. = FALSE)
    }
    result
}

.profile_mlm_cfi <- function(endpoint, baseline, correction = NULL) {
    if (identical(correction$status, "unavailable")) return(correction)
    factor <- if (is.null(correction)) 1 else correction$correction_factor
    excess <- factor * endpoint$chisq - endpoint$trace
    baseline_excess <- baseline$chisq - baseline$trace
    if (!isTRUE(is.finite(excess) && is.finite(baseline_excess))) {
        return(.profile_index_unavailable("Non-finite target or baseline excess for robust CFI."))
    }
    numerator <- max(excess, 0)
    denominator <- max(excess, baseline_excess, 0)
    result <- list(status = "ok",
                   cfi_robust = if (denominator == 0) 1 else 1 - numerator / denominator,
                   weak_baseline = baseline_excess <= 0,
                   target_excess = excess, baseline_excess = baseline_excess,
                   denominator = denominator, target = endpoint, baseline = baseline)
    c(result, correction[names(correction) != "status"])
}

.profile_mlm_cfi_baseline <- function(summaries, cov_gammas, requested) {
    if (requested) .profile_index_guard(.profile_mlm_independence(summaries, cov_gammas))
}

.profile_mlm_cfi_indices <- function(endpoint, baseline, robust, swain, correction) {
    if (is.null(baseline)) return(list())
    if (identical(baseline$status, "unavailable")) {
        return(.profile_cfi_unavailable(baseline$reason, robust, swain))
    }
    result <- list(cfi = .profile_mlm_cfi(endpoint, baseline))
    if (swain) result$cfi_swain <- .profile_mlm_cfi(endpoint, baseline, correction)
    result
}

.profile_e20_raw_target <- function(summary, endpoint, n) {
    if (!identical(summary$status, "ok")) {
        return(.profile_index_unavailable(summary$reason %||%
            "A target e20 correction is unavailable; see the endpoint issues."))
    }
    rows <- summary$per_cluster
    if (!isTRUE(identical(rows$cluster, names(n)) && all(rows$n == n) &&
                all(is.finite(n) & n > 1) && summary$joint_df == endpoint$df &&
                is.finite(endpoint$df) && endpoint$df > 0 &&
                is.finite(endpoint$trace) && endpoint$trace > 0 &&
                all(is.finite(rows$scaling_factor) & rows$scaling_factor > 0) &&
                all(is.finite(rows$statistic) & rows$statistic >= 0))) {
        return(.profile_index_unavailable("Invalid same-cohort e20 target or joint MLM endpoint."))
    }
    # Conditional statistics are SB-scaled. Undo that scale once per
    # cluster to recover corrected Wishart discrepancies, then use the
    # joint trace and df that account for the fitted shared coordinates.
    chisq <- sum(rows$scaling_factor * rows$statistic)
    effective_n <- sum(n - 1)
    if (!isTRUE(is.finite(chisq) && is.finite(effective_n) && effective_n > 0)) {
        return(.profile_index_unavailable("Non-finite e20 raw Wishart target or effective sample size."))
    }
    list(chisq = chisq, trace = endpoint$trace, df = endpoint$df,
         effective_n = effective_n, clusters = rows$cluster,
         discrepancy_weights = "n-1", correction = "conditional.e20",
         trace_source = "distributed.expected.sb")
}

.profile_e20_absolute <- function(summary, endpoint = NULL, n = NULL,
                                  cfi_robust = FALSE, baseline = NULL) {
    target <- .profile_e20_raw_target(summary, endpoint, n)
    target_ok <- !identical(target$status, "unavailable")
    summary$rmsea <- if (target_ok) {
        c(.profile_mlm_absolute_rmsea(target, n, summary$endpoint), list(target = target))
    } else target
    summary$rmsea_robust <- summary$rmsea$rmsea_robust
    if (cfi_robust) {
        if (is.null(baseline)) {
            baseline <- .profile_index_unavailable("The same-case independence baseline was not evaluated.")
        } else if (is.null(baseline$status)) {
            baseline$status <- "ok"
        }
        summary$cfi <- if (!target_ok) target else if (baseline$status != "ok") {
            .profile_index_unavailable(baseline$reason)
        } else .profile_mlm_cfi(target, baseline)
        summary$cfi$baseline <- baseline
        if (target_ok) summary$cfi$target <- target
        summary$cfi_robust <- summary$cfi$cfi_robust
    }
    summary
}

.profile_mlm_polish_control <- function() {
    .metric_control(list(score_tolerance = 1e-8, objective_tolerance = .Machine$double.eps))
}

# Scalar coordinates add intercept contrasts to the loading ratios, twice the
# metric count, so its n-weighted polish allows more scoring updates.
.profile_mlm_polish_steps <- function(level) {
    if (identical(level, "scalar")) 30L else 25L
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

.scalar_mlm_endpoint <- function(cfg, summaries, profiling, gammas, profile_e20 = FALSE) {
    polished <- .scalar_run_profile(profiling$coordinates, summaries, cfg,
        max_steps = .profile_mlm_polish_steps("scalar"),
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
    out <- list(stats = .profile_mlm_endpoint_stats(blocks, summaries, polished, length(profiling$coordinates)),
                endpoint = c(.profile_mlm_provenance(polished), list(coordinates = polished$coordinates)))
    if (profile_e20) {
        out$fits <- polished$fits
        out$blocks <- blocks
    }
    out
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

.scalar_mlm_inference <- function(cfg, summaries, profiling, scalar_rmsea_swain = FALSE,
                                  cfi_robust = FALSE, cfi_robust_swain = FALSE,
                                  profile_e20 = FALSE) {
    empty <- function(reason, issues = NULL) {
        diagnostic <- .profile_index_unavailable(reason)
        indices <- c(diagnostic, list(vs_configural = diagnostic, vs_metric = diagnostic))
        if (scalar_rmsea_swain) indices$swain <- diagnostic
        indices <- c(indices, .profile_cfi_unavailable(reason, cfi_robust, cfi_robust_swain))
        out <- list(likelihood_ratio_scaled = c(diagnostic, list(reference = "configural", target = "scalar")),
                    likelihood_ratio_scaled_vs_metric = c(diagnostic, list(reference = "metric", target = "scalar")),
                    fit_indices = indices)
        if (profile_e20) out <- .profile_attach_e20(out,
            .profile_e20_unavailable(names(summaries), "scalar", reason, issues, cfi_robust))
        out
    }
    issue <- .profile_mlm_issue(profiling)
    if (!is.null(issue)) return(empty(issue))
    fits <- .stored_cluster_lavaan_fits(cfg)[names(summaries)]
    gammas <- .profile_mlm_gammas(fits, summaries, profile_e20)
    if (identical(gammas$status, "unavailable")) return(empty(gammas$reason, gammas$issues))
    n <- vapply(summaries, function(s) s$moments$n, numeric(1))
    vars <- summaries[[1L]]$indicators
    q <- length(vars) - 1L
    step_df <- q * (length(n) - 1L)
    if (!isTRUE(profiling$lr$df == 2L * step_df)) {
        return(empty("Scalar profile degrees of freedom do not match the two joint equality steps."))
    }
    scalar <- .profile_index_guard(.scalar_mlm_endpoint(cfg, summaries, profiling, gammas, profile_e20))
    if (identical(scalar$status, "unavailable")) return(empty(scalar$reason))
    cov_gammas <- Map(.profile_mlm_cov_gamma, gammas, summaries)
    configural <- .profile_index_guard(list(stats = .profile_mlm_configural_endpoint(fits, summaries, gammas)))
    metric <- .profile_index_guard(.metric_mlm_endpoint(cfg, summaries,
        stats::setNames(scalar$endpoint$coordinates[seq_len(q)], vars[-1L]), cov_gammas,
        profile_e20 = profile_e20))

    compare <- function(reference, level) {
        result <- if (identical(reference$status, "unavailable")) reference else .profile_index_guard({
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
        if (identical(comparison$status, "unavailable")) return(.profile_index_unavailable(comparison$reason))
        x <- .metric_mlm_fit_indices(reference$stats, scalar$stats, n)
        x$rmsea_robust <- NULL
        x
    }
    s <- scalar$stats
    indices <- .profile_mlm_absolute_rmsea(s, n, "scalar")
    indices$vs_configural <- difference(vs_cfg, configural)
    indices$vs_metric <- difference(vs_metric, metric)
    if (scalar_rmsea_swain || cfi_robust_swain) {
        correction <- .profile_index_guard(.profile_mlm_swain_factor(s, n, length(vars), "scalar"))
        if (scalar_rmsea_swain) {
            indices$swain <- .profile_mlm_absolute_rmsea(s, n, "scalar", correction)
        }
    } else {
        correction <- NULL
    }
    baseline <- .profile_mlm_cfi_baseline(summaries, cov_gammas, cfi_robust || cfi_robust_swain)
    indices <- c(indices, .profile_mlm_cfi_indices(s, baseline,
                                                 cfi_robust, cfi_robust_swain, correction))
    out <- list(likelihood_ratio_scaled = vs_cfg, likelihood_ratio_scaled_vs_metric = vs_metric,
                fit_indices = indices, robust_endpoints = list(scalar = scalar$endpoint, metric = metric$endpoint))
    if (profile_e20) {
        inputs <- .profile_e20_inputs(cfg, fits, summaries)
        if (!is.null(inputs$issues)) return(.profile_attach_e20(out,
            .profile_e20_unavailable(names(summaries), "scalar", NULL, inputs$issues, cfi_robust)))
        target <- .profile_e20_endpoint(scalar, summaries, inputs, "scalar")
        target <- .profile_e20_absolute(target, s, n, cfi_robust, baseline)
        reference <- .profile_e20_endpoint(metric, summaries, inputs, "metric")
        out <- .profile_attach_e20(out, .profile_e20_output(target, reference, step_df))
    }
    out
}

# MLM inference has its own n-weighted endpoint. The reported nominal LR,
# common estimates, retained fits, and profile covariance remain n-1 weighted.
.metric_mlm_inference <- function(cfg, summaries, profiling, admissibility, metric_rmsea_swain = FALSE,
                                  cfi_robust = FALSE, cfi_robust_swain = FALSE,
                                  profile_e20 = FALSE) {
    unavailable <- function(reason, issues = NULL) {
        diagnostic <- .profile_index_unavailable(reason)
        indices <- c(diagnostic, list(vs_configural = diagnostic))
        if (metric_rmsea_swain) indices$swain <- diagnostic
        indices <- c(indices, .profile_cfi_unavailable(reason, cfi_robust, cfi_robust_swain))
        out <- list(likelihood_ratio_scaled = diagnostic, fit_indices = indices)
        if (profile_e20) out <- .profile_attach_e20(out,
            .profile_e20_unavailable(names(summaries), "metric", reason, issues, cfi_robust))
        out
    }
    if (admissibility != "require") {
        return(unavailable("Unrestricted sensitivity profiles do not support the scaled test."))
    }
    n_local <- length(summaries[[1L]]$partial_items)
    if (!n_local) {
        issue <- .profile_mlm_issue(profiling)
        if (!is.null(issue)) return(unavailable(issue))
    }
    fits <- .stored_cluster_lavaan_fits(cfg)[names(summaries)]
    vars <- summaries[[1L]]$indicators
    n <- vapply(summaries, function(z) z$moments$n, numeric(1))
    gammas <- .profile_mlm_gammas(fits, summaries, profile_e20)
    if (identical(gammas$status, "unavailable")) return(unavailable(gammas$reason, gammas$issues))
    cov_gammas <- Map(.profile_mlm_cov_gamma, gammas, summaries)
    fit <- if (n_local) {
        .metric_mlm_partial_endpoint(cfg, summaries, profiling, cov_gammas)
    } else {
        .profile_index_guard(.metric_mlm_endpoint(cfg, summaries, profiling$ratios, cov_gammas,
            initial_state = profiling$state, profile_e20 = profile_e20))
    }
    if (identical(fit$status, "unavailable")) return(unavailable(fit$reason))
    metric <- fit$stats

    configural <- .profile_index_guard(.profile_mlm_configural_endpoint(fits, summaries, gammas))
    expected_df <- if (n_local) {
        (length(vars) - 1L - n_local) * (length(n) - 1L)
    } else profiling$lr$df
    scaled <- if (identical(configural$status, "unavailable")) configural else
        .profile_index_guard(.metric_mlm_sb(configural, metric, expected_df, n))
    if (identical(scaled$status, "ok")) scaled$endpoint <- fit$endpoint
    indices <- .profile_mlm_absolute_rmsea(metric, n, "metric")
    difference <- if (identical(scaled$status, "unavailable")) scaled else
        .profile_index_guard(.metric_mlm_fit_indices(configural, metric, n))
    if (identical(difference$status, "ok")) {
        indices$rmsea_diff_robust <- difference$rmsea_diff_robust
        difference$rmsea_robust <- NULL
    }
    indices$vs_configural <- difference
    if (metric_rmsea_swain || cfi_robust_swain) {
        correction <- .profile_index_guard(.metric_mlm_swain_factor(fit$fits, metric, n, vars))
        if (metric_rmsea_swain) {
            indices$swain <- .profile_mlm_absolute_rmsea(metric, n, "metric", correction)
        }
    } else {
        correction <- NULL
    }
    baseline <- .profile_mlm_cfi_baseline(summaries, cov_gammas, cfi_robust || cfi_robust_swain)
    indices <- c(indices, .profile_mlm_cfi_indices(metric, baseline,
                                                 cfi_robust, cfi_robust_swain, correction))
    out <- list(likelihood_ratio_scaled = scaled, fit_indices = indices)
    if (profile_e20) {
        inputs <- .profile_e20_inputs(cfg, fits, summaries)
        if (!is.null(inputs$issues)) return(.profile_attach_e20(out,
            .profile_e20_unavailable(names(summaries), "metric", NULL, inputs$issues, cfi_robust)))
        target <- .profile_e20_endpoint(fit, summaries, inputs, "metric")
        target <- .profile_e20_absolute(target, metric, n, cfi_robust, baseline)
        reference <- .profile_e20_summary(names(summaries), "configural", function(id) {
            # Verify each local reference, independently of the configured
            # configural correction (or results stored on cfg).
            block <- .metric_mlm_configural_block(fits[[id]], summaries[[id]], id, gammas[[id]])
            mardia <- inputs$mardia[[id]]
            info <- if (identical(mardia$status, "unavailable")) list(issue = mardia$reason) else
                .yuan2017_fit_info(fits[[id]], admissible = TRUE, mardia = mardia$value)
            if (nzchar(info$issue)) {
                n <- summaries[[id]]$moments$n
                p <- length(summaries[[id]]$indicators)
                info <- c(info, list(n = n, df = block$df, extrapolation = .yuan2017_extrapolation(n, p)))
            }
            info
        }, joint_df = configural$df %||% NA_real_)
        out <- .profile_attach_e20(out, .profile_e20_output(target, reference, profiling$lr$df))
    }
    out
}

.metric_mlm_partial_endpoint <- function(cfg, summaries, profiling, gammas) {
    fit <- .profile_index_guard({
        if (is.null(profiling$ratios)) stop("No usable partial metric starting ratios.", call. = FALSE)
        .metric_mlm_endpoint(cfg, summaries, profiling$ratios, gammas,
                             initial_state = profiling$state)
    })
    if (!identical(fit$status, "unavailable")) {
        fit$endpoint$start_source <- "nominal partial profile"
        return(fit)
    }

    # Retry from a certified distributed full-metric fit at the same marker.
    # Its shared ratios are only starting values; all released loadings are
    # re-estimated under the partial model, using exactly the same clusters.
    retry <- .profile_index_guard({
        full <- Map(function(s, id) {
            ratios <- .metric_ratio_summary(s$loadings, s[["loading_covariance"]] %||%
                simpleError("Configural loading covariance unavailable."),
                s$marker, id, optional = TRUE)
            s$md_note <- NULL
            s[names(ratios)] <- ratios
            s$partial_items <- NULL
            s
        }, summaries, names(summaries))
        start <- .metric_md(full, covariance_source = NULL, optional = TRUE)$ratios
        if (is.null(start)) {
            start <- .metric_median_ratios(full)
        }
        if (is.null(start)) stop("No usable full-metric starting ratios.", call. = FALSE)
        full_fit <- .metric_mlm_polish(cfg, full, start)
        s <- summaries[[1L]]
        shared <- setdiff(s$indicators, c(s$marker, s$partial_items))
        .metric_mlm_endpoint(cfg, summaries, full_fit$ratios[shared], gammas)
    })
    if (identical(retry$status, "unavailable")) {
        return(.profile_index_unavailable(paste0(fit$reason,
            " Full-metric start retry unavailable: ", retry$reason)))
    }
    retry$endpoint$start_source <- "certified full metric profile"
    retry
}

.metric_mlm_polish <- function(cfg, summaries, start, initial_state = NULL) {
    polished <- .metric_run_profile(start, summaries, cfg,
        max_steps = .profile_mlm_polish_steps("metric"),
        control = .profile_mlm_polish_control(), baseline = FALSE, initial_state = initial_state,
        n_weighted = TRUE)
    .profile_mlm_certify_polish(polished, "metric")
    polished
}

.metric_mlm_endpoint <- function(cfg, summaries, start, gammas, initial_state = NULL,
                                 profile_e20 = FALSE) {
    polished <- .metric_mlm_polish(cfg, summaries, start, initial_state)
    blocks <- Map(function(fit, s, gamma) {
        if (!.metric_mlm_at_sample_means(fit, s)) {
            stop("The metric endpoint does not reproduce the unrestricted observed means.", call. = FALSE)
        }
        block <- .metric_mlm_trace_block(fit, s, polished$ratios, gamma,
                                         partial_items = s$partial_items %||% character())
        if (!isTRUE(lavaan::lavInspect(fit, "test")$standard$df == block$df)) {
            stop("Conditional metric degrees of freedom do not match the covariance tangent.", call. = FALSE)
        }
        block
    }, polished$fits, summaries, gammas)
    out <- list(stats = .profile_mlm_endpoint_stats(blocks, summaries, polished, length(start)),
                endpoint = c(.profile_mlm_provenance(polished), list(ratios = polished$ratios)),
                fits = polished$fits)
    if (profile_e20) out$blocks <- blocks
    out
}

.metric_mlm_sb <- function(configural, metric, expected_df, n) {
    c(.profile_mlm_sb(configural, metric, expected_df, n, "configural"),
      list(joint_configural_chisq = configural$chisq, joint_metric_chisq = metric$chisq,
           configural_trace = configural$trace, metric_trace = metric$trace))
}

.metric_mlm_solve <- function(info, rhs) {
    # Check rank in parameter-standardized coordinates, not in the units
    # of variances, residual covariances, or the chosen loading marker.
    if (any(!is.finite(info)) || any(diag(info) <= 0)) {
        stop("Expected information is not positive definite.", call. = FALSE)
    }
    sd <- sqrt(diag(info))
    scaled <- info / outer(sd, sd)
    if (rcond(scaled) <= sqrt(.Machine$double.eps)) {
        stop("Expected information is rank-deficient.", call. = FALSE)
    }
    R <- chol(scaled)
    backsolve(R, forwardsolve(t(R), rhs / sd)) / sd
}

# All means are free at fixed covariance, so their residualized rows in U
# vanish, including contributions from Gamma's mean/covariance cross block.
# In covariance-vech coordinates, W = D' (K x K) D / 2 (D duplicates the
# symmetric entries). P removes each cluster's own nuisance directions.
.metric_mlm_trace_block <- function(fit, summary, ratios, gamma, marker_scale = 1,
                                    partial_items = character()) {
    vars <- summary$indicators
    tangent <- .metric_conditional_tangent(ratios, fit, summary$factor, vars,
        summary$residual_pair_names, partial_items, marker_scale)
    lower <- lower.tri(tangent$sigma, diag = TRUE)
    W <- .profile_mlm_cov_weight(tangent$precision, lower)
    D <- vapply(tangent$derivatives, function(d) d[lower], numeric(sum(lower)))
    q <- length(ratios)
    .profile_mlm_trace_block(W, D, q, gamma)
}

.profile_mlm_cov_weight <- function(K, lower) {
    pairs <- which(lower, arr.ind = TRUE)
    i <- pairs[, 1L]
    j <- pairs[, 2L]
    half_diag <- ifelse(i == j, 0.5, 1)
    outer(half_diag, half_diag) * (K[i, i] * K[j, j] + K[i, j] * K[j, i])
}

.profile_mlm_trace_block <- function(W, D, q, gamma) {
    A <- D[, seq_len(q), drop = FALSE]
    Z <- D[, -seq_len(q), drop = FALSE]
    WZ <- W %*% Z
    B <- crossprod(Z, WZ)
    projected <- A - Z %*% .metric_mlm_solve(B, crossprod(WZ, A))
    WP <- W %*% projected
    list(trace = sum(W * gamma) -
             sum(diag(.metric_mlm_solve(B, crossprod(WZ, gamma %*% WZ)))),
         information = crossprod(projected, WP), meat = crossprod(WP, gamma %*% WP),
         df = nrow(D) - ncol(Z))
}

.metric_mlm_at_sample_means <- function(fit, s) {
    if (!s$mean_structure) return(TRUE)
    implied <- lavaan::lavInspect(fit, "implied")$mean
    means <- implied[s$indicators]
    length(means) == length(s$indicators) &&
        isTRUE(all(abs(means - s$moments$mean) <= 1e-5 * sqrt(diag(s$moments$covariance))))
}

.profile_mlm_gammas <- function(fits, summaries, profile_e20) {
    ids <- names(summaries)
    if (!profile_e20) return(.profile_index_guard(Map(.profile_mlm_case_gamma, fits, summaries, ids)))
    gammas <- Map(function(fit, s, id) {
        .profile_index_guard(.profile_mlm_case_gamma(fit, s, id))
    }, fits, summaries, ids)
    failed <- vapply(gammas, function(x) is.list(x) && identical(x$status, "unavailable"),
                     logical(1))
    if (!any(failed)) return(gammas)
    reasons <- vapply(gammas[failed], `[[`, character(1), "reason")
    # Keep the first failure as the standard inference diagnostic; e20
    # additionally reports every affected stored fit at its source endpoint.
    out <- .profile_index_unavailable(reasons[[1L]])
    out$issues <- data.frame(cluster = ids[failed], endpoint = "configural",
                             reason = unname(reasons), stringsAsFactors = FALSE)
    out
}

.profile_mlm_case_gamma <- function(fit, s, id) {
    fail <- function(reason) stop(reason, " in cluster '", id, "'.", call. = FALSE)
    opts <- lavaan::lavInspect(fit, "options")
    required <- list(estimator = "ML", estimator.orig = "MLM", likelihood = "wishart",
        missing = "listwise", meanstructure = s$mean_structure, conditional.x = FALSE,
        categorical = FALSE, std.ov = FALSE, mimic = "lavaan", ridge = FALSE,
        gamma.n.minus.one = FALSE, gamma.unbiased = FALSE, gamma.vcov.mplus = FALSE,
        gamma.wls.mplus = FALSE, information = rep("expected", 2L),
        h1.information = rep("structured", 2L), information.expected.mplus = FALSE,
        observed.information = c("hessian", "h1"), standard.test = "standard",
        scaled.test = "standard", group.w.free = FALSE, correlation = FALSE)
    mismatch <- names(required)[!vapply(names(required), function(key) {
        identical(opts[[key]], required[[key]])
    }, logical(1))]
    if (!"satorra.bentler" %in% opts$test) mismatch <- c(mismatch, "test")
    if (isTRUE(opts$ridge.x)) mismatch <- c(mismatch, "ridge.x")
    if (length(fit@Data@cluster) || .lavaan_has_sampling_weights(fit)) {
        fail("Cannot verify independent unweighted MLM cases")
    }
    if (length(mismatch)) {
        fail(paste0("Cannot verify default structured expected MLM test options (",
                    paste(mismatch, collapse = ", "), ")"))
    }
    if (!.profile_fit_interior(fit)) fail("Configural endpoint is not interior")
    if (!.metric_mlm_at_sample_means(fit, s)) {
        fail("The configural endpoint does not reproduce the unrestricted observed means")
    }
    vars <- s$indicators
    p <- length(vars)
    n <- s$moments$n
    cases <- if (identical(fit@Data@data.type, "full")) lavaan::lavInspect(fit, "data")
    if (!is.matrix(cases) || !all(vars %in% colnames(cases)) || nrow(cases) != n ||
        any(!is.finite(cases[, vars, drop = FALSE]))) {
        fail("Retained complete-case observations unavailable")
    }
    cases <- cases[, vars, drop = FALSE]
    center <- colMeans(cases)
    centered <- sweep(cases, 2L, center, "-")
    sd <- sqrt(diag(s$moments$covariance))
    if (any(abs(crossprod(centered) / (n - 1) - s$moments$covariance) >
            1e-8 * outer(sd, sd)) ||
        (s$mean_structure && any(abs(center - s$moments$mean) > 1e-8 * sd))) {
        fail("Retained complete-case observations do not reproduce the Wishart sample moments")
    }
    lower <- which(lower.tri(matrix(0, p, p), diag = TRUE), arr.ind = TRUE)
    products <- centered[, lower[, 1L], drop = FALSE] * centered[, lower[, 2L], drop = FALSE]
    cov_labels <- paste(vars[lower[, 2L]], vars[lower[, 1L]], sep = "~~")
    moments <- if (s$mean_structure) cbind(centered, products) else products
    colnames(moments) <- c(if (s$mean_structure) paste0(vars, "~1"), cov_labels)
    gamma <- crossprod(sweep(moments, 2L, colMeans(moments), "-")) / n
    if (!identical(fit@SampleStats@NACOV.user, FALSE) ||
        !.metric_mlm_same_gamma(lavaan::lavInspect(fit, "gamma"), gamma)) {
        fail("The retained Gamma differs from empirical Gamma or cannot be verified; custom `nacov` is unsupported")
    }
    gamma
}

.metric_mlm_configural_block <- function(fit, s, id, gamma = .profile_mlm_case_gamma(fit, s, id)) {
    fail <- function(reason) stop(reason, " in cluster '", id, "'.", call. = FALSE)
    # Configural observed means are unrestricted, so only the covariance
    # block contributes to the verified local configural trace.
    gamma <- .profile_mlm_cov_gamma(gamma, s)
    ratios <- .metric_ratios(s$loadings, s$marker)
    if (is.null(ratios)) fail("Configural loading ratios are not verified at the requested marker")
    # All nonmarker loading directions are free at this reference, regardless
    # of which ones are shared at the target.
    local <- .metric_mlm_trace_block(fit, s, ratios, gamma, s$loadings[[s$marker]])
    df <- local$df - length(ratios)
    reconstructed <- local$trace - sum(diag(.metric_mlm_solve(local$information, local$meat)))
    test <- lavaan::lavInspect(fit, "test")
    sb <- test$satorra.bentler
    chisq <- test$standard$stat
    if (!isTRUE(test$standard$df == df && sb$df == df && df >= 0 &&
                is.finite(chisq) && abs(chisq - s$configural_chisq) <= 1e-8)) {
        fail("Invalid configural endpoint degrees of freedom or Wishart discrepancy")
    }
    trace <- if (df == 0) 0 else sb$trace.UGamma
    valid <- if (df == 0) {
        abs(chisq) <= 1e-8
    } else {
        isTRUE(is.finite(sb$stat) && is.finite(trace) && trace > 0 &&
               is.finite(sb$scaling.factor) && sb$scaling.factor > 0) &&
            isTRUE(all.equal(trace, df * sb$scaling.factor, tolerance = 1e-8))
    }
    if (!valid || !isTRUE(abs(reconstructed - trace) <= 1e-7 * max(1, trace))) {
        fail("The retained configural Satorra-Bentler trace cannot be verified")
    }
    list(chisq = if (df == 0) 0 else chisq, df = df, trace = trace, gamma = gamma)
}

.profile_mlm_cov_gamma <- function(gamma, s) {
    if (!s$mean_structure) return(gamma)
    mean <- seq_along(s$indicators)
    gamma[-mean, -mean, drop = FALSE]
}

.metric_mlm_swain_factor <- function(fits, metric, n, vars) {
    if (!all(vapply(fits, .metric_mlm_swain_free_means, logical(1), vars = vars, j = 1L))) {
        return(.profile_index_unavailable(
            "Cannot verify unrestricted observed means at fixed covariance in every group."))
    }
    .profile_mlm_swain_factor(metric, n, length(vars), "metric")
}

# The loading equalities leave all conditional intercept directions intact.
# Verify they span the group's means while leaving all covariances unchanged.
.metric_mlm_swain_free_means <- function(fit, vars, j) {
    has_means <- lavaan::lavInspect(fit, "meanstructure")
    if (identical(has_means, FALSE)) return(TRUE)
    if (!identical(has_means, TRUE)) return(FALSE)
    pt <- lavaan::parTable(fit)
    if (length(fit@Model@ceq.nonlinear.idx) || any(pt$op %in% c("<", ">"))) return(FALSE)
    rows <- pt$op == "~1" & pt$lhs %in% vars
    p <- length(vars)
    by_group <- lapply(seq_len(j), function(g) {
        i <- which(rows & pt$group == g)
        if (length(i) != p || !setequal(pt$lhs[i], vars)) return(integer())
        pt$free[i]
    })
    free <- unlist(by_group, use.names = FALSE)
    if (length(free) != p * j || anyNA(free) || any(free <= 0) || anyDuplicated(free) ||
        anyDuplicated(pt$free[pt$free %in% free]) ||
        any(is.finite(pt$lower[pt$free %in% free])) ||
        any(is.finite(pt$upper[pt$free %in% free]))) return(FALSE)
    eq <- lavaan::lavInspect(fit, "constraints")$ceq.jac
    if (!is.matrix(eq) || (!nrow(eq) && any(pt$op == "==")) || (nrow(eq) &&
        (ncol(eq) < max(free) || !isTRUE(all(eq[, free, drop = FALSE] == 0))))) return(FALSE)
    delta <- lavaan::lavInspect(fit, "delta")
    if (j == 1L && is.matrix(delta)) delta <- list(delta)
    if (length(delta) != j) return(FALSE)
    all(vapply(seq_len(j), function(g) {
        d <- delta[[g]]
        if (!is.matrix(d) || nrow(d) != p + p * (p + 1L) / 2L ||
            ncol(d) < max(free) || (nrow(eq) && ncol(d) != ncol(eq))) return(FALSE)
        own <- d[seq_len(p), by_group[[g]], drop = FALSE]
        other <- d[seq_len(p), setdiff(free, by_group[[g]]), drop = FALSE]
        cov <- d[-seq_len(p), free, drop = FALSE]
        isTRUE(all(own %in% 0:1) && all(rowSums(own) == 1) && all(colSums(own) == 1) &&
            all(other == 0) && all(cov == 0))
    }, logical(1)))
}

.metric_mlm_fit_indices <- function(configural, metric, n) {
    # Work on the unscaled discrepancy scale. Subtract the joint trace
    # before truncation, not endpoint RMSEAs, scaled statistics or p-values.
    j <- length(n)
    n_eff <- sum(n - 1)
    df <- c(metric$df, metric$df - configural$df)
    excess <- c(metric$chisq - metric$trace,
                (metric$chisq - configural$chisq) - (metric$trace - configural$trace))
    if (!isTRUE(n_eff > 0 && is.finite(n_eff)) ||
        any(!is.finite(df) | df <= 0) || any(!is.finite(excess))) {
        return(list(status = "unavailable",
                    reason = "Invalid joint degrees of freedom, discrepancies, traces, or sample size."))
    }
    rmsea <- sqrt(j * pmax(excess, 0) / (n_eff * df))
    if (any(!is.finite(rmsea))) {
        return(list(status = "unavailable", reason = "Non-finite joint robust RMSEA."))
    }
    list(status = "ok", rmsea_robust = rmsea[1L], rmsea_diff_robust = rmsea[2L])
}

.metric_mlm_same_gamma <- function(retained, joint) {
    # Marker changes can reorder moments and reverse covariance labels.
    # Compare effective Gamma, since a supplied nacov is not a lavaan option.
    retained_names <- rownames(retained)
    joint_names <- rownames(joint)
    if (is.null(retained_names) || is.null(joint_names) ||
        length(retained_names) != length(joint_names) ||
        !identical(retained_names, colnames(retained)) ||
        !identical(joint_names, colnames(joint)) ||
        !all(is.finite(retained)) || !all(is.finite(joint))) return(FALSE)
    index <- match(retained_names, joint_names)
    missing <- is.na(index)
    reversed <- sub("^(.+)~~(.+)$", "\\2~~\\1", retained_names[missing])
    index[missing] <- match(reversed, joint_names)
    if (anyNA(index) || anyDuplicated(index)) return(FALSE)
    joint <- joint[index, index]
    # Gamma entries have the product of the two moments' units. Use their
    # standard deviations so small moments are checked on the same footing.
    joint_var <- diag(joint)
    if (any(joint_var < 0) || any(diag(retained) < 0)) return(FALSE)
    sd <- sqrt(joint_var)
    all(abs(retained - joint) <= 1e-8 * outer(sd, sd))
}
