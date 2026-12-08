# Common certification for the joint MLM fits used by the distributed profiles.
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

.profile_mlm_cohort <- function(cfg, summaries) {
    ids <- names(summaries)
    fits <- .stored_cluster_lavaan_fits(cfg)[ids]
    spec <- summaries[[1L]]
    vars <- spec$indicators
    n <- vapply(summaries, function(z) z$moments$n, numeric(1))
    group_col <- utils::tail(make.unique(c(vars, spec$factor, ".clustinvar_group")), 1L)
    groups <- as.character(seq_along(ids))
    raw <- lapply(seq_along(ids), function(j) {
        fit <- fits[[j]]
        if (!.profile_fit_interior(fit)) {
            stop("Configural endpoint is not interior in cluster '", ids[j], "'.", call. = FALSE)
        }
        cases <- if (identical(fit@Data@data.type, "full")) {
            tryCatch(lavaan::lavInspect(fit, "data"), error = function(e) NULL,
                     warning = function(w) NULL)
        }
        if (!is.matrix(cases) || !all(vars %in% colnames(cases)) || nrow(cases) != n[j] ||
            !all(is.finite(cases[, vars, drop = FALSE]))) {
            stop("Retained complete-case observations unavailable in cluster '", ids[j], "'.",
                 call. = FALSE)
        }
        cases[, vars, drop = FALSE]
    })
    data <- do.call(rbind, lapply(seq_along(raw), function(j) {
        block <- as.data.frame(raw[[j]], optional = TRUE)
        block[[group_col]] <- groups[j]
        block
    }))
    pairs <- vapply(spec$residual_pair_names, paste, character(1), collapse = " ~~ ")
    terms <- c(paste0("1*", spec$marker), setdiff(vars, spec$marker))
    model <- paste(c(paste(spec$factor, "=~", paste(terms, collapse = " + ")), pairs),
                   collapse = "\n")
    args <- list(model = model, data = data, group = group_col, group.label = groups,
                 estimator = "MLM", likelihood = "wishart", missing = "listwise",
                 meanstructure = spec$mean_structure, auto.fix.first = FALSE)
    list(args = args, fits = fits, raw = raw, groups = groups, vars = vars, n = n)
}

.profile_mlm_verify_gamma <- function(joint, cohort) {
    ref <- lavaan::lavInspect(joint, "options")
    if (!identical(ref$categorical, FALSE) || .lavaan_has_sampling_weights(joint) ||
        !"satorra.bentler" %in% ref$test) {
        stop("The joint refit does not have a continuous unweighted Satorra-Bentler test.",
             call. = FALSE)
    }
    keys <- c("estimator", "estimator.orig", "likelihood", "missing", "meanstructure",
              "conditional.x", "std.ov", "mimic", "ridge", "ridge.x", "gamma.n.minus.one",
              "gamma.unbiased", "gamma.vcov.mplus", "gamma.wls.mplus", "information",
              "h1.information", "information.expected.mplus", "observed.information",
              "standard.test", "scaled.test")
    joint_gamma <- lavaan::lavInspect(joint, "gamma")
    for (j in seq_along(cohort$fits)) {
        id <- names(cohort$fits)[j]
        fit <- cohort$fits[[j]]
        opts <- lavaan::lavInspect(fit, "options")
        if (!"satorra.bentler" %in% opts$test || !identical(opts[keys], ref[keys])) {
            stop("Cannot reproduce MLM test options in cluster '", id, "'.", call. = FALSE)
        }
        gamma <- lavaan::lavInspect(fit, "gamma")
        if (!.metric_mlm_same_gamma(gamma, joint_gamma[[cohort$groups[j]]])) {
            stop("The retained Gamma differs from the joint refit's empirical Gamma ",
                 "or cannot be verified in cluster '", id,
                 "'. A custom `nacov` is not used in the joint refits.", call. = FALSE)
        }
    }
}

.profile_mlm_configural_df <- function(fits) {
    sum(vapply(fits, function(fit) {
        as.numeric(lavaan::lavInspect(fit, "test")$standard$df)
    }, numeric(1)))
}

.profile_mlm_sb <- function(reference_fit, target_fit, reference, target) {
    method <- "satorra.bentler.2001"
    df <- target$df - reference$df
    # Nesting is imposed by construction; avoid numerical nesting refits.
    comparison <- lavaan::lavTestLRT(reference_fit, target_fit, method = method,
                                    test = "satorra.bentler", check_nested = FALSE)
    scale <- attr(comparison, "scale", exact = TRUE)[2L]
    trace_scale <- (target$trace - reference$trace) / df
    statistic <- comparison[2L, "Chisq diff"]
    p_value <- comparison[2L, "Pr(>Chisq)"]
    if (!isTRUE(attr(comparison, "scaled", exact = TRUE)) ||
        !identical(attr(comparison, "method", exact = TRUE), method) ||
        !identical(attr(comparison, "test", exact = TRUE), "satorra.bentler") ||
        !isTRUE(df > 0 && comparison[2L, "Df diff"] == df) ||
        !isTRUE(is.finite(scale) && scale > 0 && trace_scale > 0) ||
        !isTRUE(all.equal(scale, trace_scale, tolerance = 1e-8)) ||
        !isTRUE(is.finite(statistic) && statistic >= 0 && is.finite(p_value)) ||
        !isTRUE(all.equal(p_value, stats::pchisq(statistic, df, lower.tail = FALSE))) ||
        !isTRUE(abs(statistic - (target$chisq - reference$chisq) / scale) <= 1e-8)) {
        stop("Invalid joint Satorra-Bentler test or scaling factor.", call. = FALSE)
    }
    list(status = "ok", method = method, statistic = statistic, df = df,
         p_value = p_value, log_p_value = stats::pchisq(statistic, df, lower.tail = FALSE, log.p = TRUE),
         scaling_factor = scale)
}

# In scalar identification the ambient information can be singular: without
# the cross-group equalities the shared intercepts and latent means are not
# separately identified. Verify the actual tangent against the intended
# equalities before using its information or optimizer gradient.
.profile_mlm_project_information <- function(fit, info, gradient, spec, j, level, df) {
    fail <- function() stop("Cannot verify joint ", level,
        " identification or the equality-constrained tangent.", call. = FALSE)
    pt <- lavaan::parTable(fit)
    eq <- lavaan::lavInspect(fit, "constraints")$ceq.jac
    free <- pt$free[pt$free > 0L]
    k <- length(free)
    if (!is.matrix(info) || !identical(dim(info), c(k, k)) ||
        any(!is.finite(info)) || !isSymmetric(unname(info), tol = 1e-8) ||
        !is.matrix(eq) || ncol(eq) != k ||
        !identical(colnames(info), colnames(eq)) || any(!is.finite(eq)) ||
        !identical(sort(as.integer(free)), seq_len(k)) ||
        any(!is.finite(pt$est[pt$free > 0L])) ||
        any(is.finite(pt$lower[pt$free > 0L])) || any(is.finite(pt$upper[pt$free > 0L])) ||
        length(fit@Model@ceq.nonlinear.idx) ||
        any(!pt$op %in% c("=~", "~~", "~1", "=="))) fail()

    get_rows <- function(lhs, op, rhs = NULL, group) {
        found <- pt$group == group & pt$lhs == lhs & pt$op == op
        if (!is.null(rhs)) found <- found & pt$rhs == rhs
        i <- which(found)
        if (length(i) != 1L) fail()
        i
    }
    vars <- spec$indicators
    factor <- spec$factor
    cov_rows <- which(pt$op == "~~")
    expected_cov <- c(vapply(c(vars, factor), function(v) paste(v, v, sep = "~~"), character(1)),
                      spec$residual_pairs)
    for (g in seq_len(j)) {
        i <- cov_rows[pt$group[cov_rows] == g]
        pairs <- ifelse(pt$lhs[i] <= pt$rhs[i], paste(pt$lhs[i], pt$rhs[i], sep = "~~"),
                        paste(pt$rhs[i], pt$lhs[i], sep = "~~"))
        if (length(pairs) != length(expected_cov) || !setequal(pairs, expected_cov) ||
            any(pt$free[i] <= 0L)) fail()
    }
    eq_rows <- list()
    equal_across_groups <- function(i) {
        if (any(pt$free[i] <= 0L)) fail()
        if (max(abs(pt$est[i] - pt$est[i[1L]])) > 1e-6 * max(1, abs(pt$est[i]))) fail()
        for (g in seq.int(2L, j)) {
            row <- numeric(k)
            row[pt$free[i[c(1L, g)]]] <- c(1, -1)
            eq_rows[[length(eq_rows) + 1L]] <<- row
        }
    }
    for (v in vars) {
        load <- vapply(seq_len(j), function(g) get_rows(factor, "=~", v, g), integer(1))
        int <- vapply(seq_len(j), function(g) get_rows(v, "~1", group = g), integer(1))
        if (any(pt$free[int] <= 0L)) fail()
        if (identical(v, spec$marker)) {
            if (!isTRUE(all(pt$free[load] == 0L & pt$est[load] == 1))) fail()
        } else {
            if (any(pt$free[load] <= 0L)) fail()
            if (level != "configural") equal_across_groups(load)
        }
        if (level == "scalar") equal_across_groups(int)
    }
    alpha <- vapply(seq_len(j), function(g) get_rows(factor, "~1", group = g), integer(1))
    expected_free <- if (level == "scalar") c(FALSE, rep(TRUE, j - 1L)) else rep(FALSE, j)
    if (!identical(pt$free[alpha] > 0L, expected_free) ||
        !isTRUE(all(pt$est[alpha[!expected_free]] == 0))) fail()
    r <- length(eq_rows)
    p <- length(vars)
    if (nrow(eq) != r || j * (p + p * (p + 1L) / 2L) - (k - r) != df ||
        length(gradient) != k - r) fail()
    if (r) {
        expected <- do.call(rbind, eq_rows)
        q <- qr(t(expected))
        if (q$rank != r || qr(t(eq))$rank != r) fail()
        tangent <- qr.Q(q, complete = TRUE)[, seq.int(r + 1L, k), drop = FALSE]
        if (max(abs(eq %*% tangent)) > 1e-8 * max(1, abs(eq))) fail()
        info <- crossprod(tangent, info %*% tangent)
    }
    if (any(diag(info) <= 0) || rcond(stats::cov2cor(info)) <= sqrt(.Machine$double.eps)) {
        stop("Joint ", level, " expected information is rank-deficient on the equality tangent.",
             call. = FALSE)
    }
    info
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
    cohort <- guarded(.profile_mlm_cohort(cfg, summaries))
    if (identical(cohort$status, "unavailable")) return(empty(cohort$reason))

    args <- c(cohort$args, list(ceq.simple = FALSE))
    step_df <- (length(cohort$vars) - 1L) * (length(cohort$n) - 1L)
    if (!isTRUE(profiling$lr$df == 2L * step_df)) {
        return(empty("Scalar profile degrees of freedom do not match the two joint equality steps."))
    }
    cfg_df <- guarded(.profile_mlm_configural_df(cohort$fits))
    if (is.list(cfg_df)) return(empty(cfg_df$reason))
    p <- profiling$summary
    endpoint <- function(level, equal, df, fits = NULL, chisq = NULL) {
        guarded({
            fit <- do.call(lavaan::cfa, c(args, list(group.equal = equal)))
            .profile_mlm_verify_gamma(fit, cohort)
            stats <- .profile_mlm_verify_joint(fit, fits, summaries, cohort$raw,
                cohort$groups, df, chisq, level = level)
            list(status = "ok", fit = fit, stats = stats)
        })
    }
    scalar <- endpoint("scalar", c("loadings", "intercepts"), cfg_df + 2L * step_df,
                       profiling$fits, p$final_chisq)
    if (identical(scalar$status, "unavailable")) return(empty(scalar$reason))
    configural <- endpoint("configural", character(), cfg_df, cohort$fits, p$configural_chisq)
    metric <- endpoint("metric", "loadings", cfg_df + step_df)

    compare <- function(reference, level) {
        result <- if (identical(reference$status, "unavailable")) reference else guarded({
            s <- scalar$stats
            r <- reference$stats
            nested <- .profile_lr_test(s$chisq, r$chisq, s$df - r$df, sum(cohort$n - 1))
            if (is.null(nested$test)) stop(nested$note, call. = FALSE)
            ans <- .profile_mlm_sb(reference$fit, scalar$fit, r, s)
            ans$joint_reference_chisq <- r$chisq
            ans$joint_scalar_chisq <- s$chisq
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
        x <- .metric_mlm_fit_indices(reference$stats, scalar$stats, cohort$n)
        x$rmsea_robust <- NULL
        x
    }
    s <- scalar$stats
    rmsea <- sqrt(length(cohort$n) * max(s$chisq - s$trace, 0) / (sum(cohort$n - 1) * s$df))
    indices <- if (is.finite(rmsea)) list(status = "ok", rmsea_robust = rmsea) else
        unavailable("Non-finite joint robust scalar RMSEA.")
    indices$vs_configural <- difference(vs_cfg, configural)
    indices$vs_metric <- difference(vs_metric, metric)
    if (scalar_rmsea_swain) {
        indices$swain <- guarded(.profile_mlm_swain_index(s, cohort$n, length(cohort$vars), "scalar"))
    }
    list(likelihood_ratio_scaled = vs_cfg, likelihood_ratio_scaled_vs_metric = vs_metric,
         fit_indices = indices)
}
