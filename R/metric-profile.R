.metric_logdet <- function(x) {
    root <- chol(x)
    2 * sum(log(diag(root)))
}

.metric_profile_options <- function(opts, id, allow_mlm = FALSE) {
    estimator <- opts$estimator.orig %||% opts$estimator
    mlm <- allow_mlm && identical(estimator, "MLM") &&
        identical(opts$likelihood, "wishart")
    if (estimator %in% .robust_estimators && !mlm) {
        stop("Robust estimators are supported only with `method = \"md\"`; the ",
             "only robust profiles supported use MLM with Wishart likelihood.",
             call. = FALSE)
    }
    if (!identical(opts$std.ov, FALSE)) {
        stop("Cluster '", id, "': measurement invariance requires `std.ov = FALSE` (common observed units and origins).", call. = FALSE)
    }
    if (!(identical(estimator, "ML") || mlm) || !identical(opts$likelihood, "wishart") ||
        !identical(opts$missing, "listwise") || !identical(opts$categorical, FALSE) ||
        (!mlm && .is_scaled_estimator(opts)) || !"standard" %in% opts$test ||
        (mlm && (!identical(opts$estimator, "ML") || !identical(opts$conditional.x, FALSE)))) {
        stop("Cluster '", id, "': profiles require continuous unconditional ordinary ML ",
             "or MLM, Wishart likelihood, listwise observations, and the standard test.", call. = FALSE)
    }
    if (mlm) "robust" else "model.based"
}

.metric_variance_issues <- function(pt, id, endpoint) {
    rows <- which(pt$op == "~~" & pt$lhs == pt$rhs & pt$est <= 0)
    data.frame(cluster = rep(id, length(rows)), endpoint = rep(endpoint, length(rows)),
               parameter = if (length(rows)) paste(pt$lhs[rows], "~~", pt$rhs[rows]) else character(),
               estimate = pt$est[rows])
}

# The post-check alone can accept zero variances or singular residual
# covariance. Record strict interiority separately from existing profile LR
# eligibility, including when the conditional fits will not be retained.
.profile_fit_interior <- function(fit) {
    .profile_est_interior(lavaan::lavInspect(fit, "est"))
}

.profile_est_interior <- function(estimates) {
    all(vapply(estimates[c("theta", "psi")], function(mat) {
        is.matrix(mat) && length(mat) > 0L && all(is.finite(mat)) &&
            !inherits(try(chol(mat), silent = TRUE), "try-error")
    }, logical(1)))
}

# lavaan skips theta's PSD check when an observed variance is negative.
# Check for independent defects at the zero-variance boundary: change only
# negative diagonals, never covariances. In the supported single-factor model
# without regressions, cov.lv and psi are the same scalar variance.
.metric_variance_only <- function(fit, issues, post_check) {
    if (!identical(post_check, FALSE) || !any(issues$estimate < 0)) return(FALSE)
    boundary_psd <- function(mat) {
        if (!is.matrix(mat) || !length(mat) || any(!is.finite(mat))) return(FALSE)
        diag(mat) <- pmax(diag(mat), 0)
        values <- eigen(mat, symmetric = TRUE, only.values = TRUE)$values
        # Same roundoff allowance as lavaan's PSD post-check.
        min(values) >= -.Machine$double.eps^(3/4) * max(1, abs(values[1L]))
    }
    tryCatch({
        estimates <- lavaan::lavInspect(fit, "est")
        boundary_psd(estimates$theta) && boundary_psd(estimates$psi)
    }, error = function(e) FALSE)
}

.metric_wishart_chisq <- function(implied, moments, indicators) {
    sigma <- implied$cov[indicators, indicators, drop = FALSE]
    if (any(!is.finite(sigma))) stop("Implied observed covariance is not finite.", call. = FALSE)
    root <- tryCatch(chol(sigma), error = function(e) NULL)
    if (is.null(root)) stop("Implied observed covariance is not positive definite.", call. = FALSE)
    precision <- chol2inv(root)
    discrepancy <- 2 * sum(log(diag(root))) + sum(precision * moments$covariance) -
        moments$log_determinant - length(indicators)
    if (!is.null(moments$mean)) {
        residual <- moments$mean - implied$mean[indicators]
        if (length(residual) != length(indicators) || any(!is.finite(residual))) {
            stop("Implied observed means are unavailable or non-finite.", call. = FALSE)
        }
        discrepancy <- discrepancy + drop(crossprod(residual, precision %*% residual))
    }
    (moments$n - 1) * discrepancy
}

.metric_discrepancy <- function(fit, moments, indicators) {
    direct <- .metric_wishart_chisq(lavaan::lavInspect(fit, "implied"), moments, indicators)
    chisq <- unname(lavaan::fitMeasures(fit, "chisq"))
    discrepancy_error <- abs(direct - chisq)
    if (length(chisq) != 1L || !is.finite(direct) ||
        !is.finite(discrepancy_error) || discrepancy_error > 1e-5) {
        stop("Direct Wishart discrepancy does not match lavaan (absolute error ",
             signif(discrepancy_error, 4), ").", call. = FALSE)
    }
    list(direct = direct, chisq = chisq, error = discrepancy_error)
}

.metric_configural_endpoint <- function(fit, opts, pt, moments, indicators, id,
                                        post_check, row_admissible, row_note, policy) {
    if (isTRUE(opts$optim.force.converged)) {
        stop("Configural cluster '", id, "': convergence was forced ",
             "(`optim.force.converged = TRUE`). Refit before profiling.", call. = FALSE)
    }
    discrepancy <- tryCatch(.metric_discrepancy(fit, moments, indicators),
        error = function(e) stop("Configural cluster '", id, "': ", conditionMessage(e), call. = FALSE))
    # Recompute the derivative of lavaan's optimized criterion in its optimizer
    # coordinates (including parameter scaling), even when gradient checking or
    # standard errors were disabled. Honor stricter tolerances without letting
    # the caller relax the check past lavaan's default.
    gradient <- tryCatch(lavaan::lavInspect(fit, "optim.gradient"),
                         error = function(e) NULL)
    tolerance <- min(opts$optim.dx.tol %||% 1e-3, 1e-3)
    if (!is.numeric(gradient) || length(gradient) != sum(pt$free > 0L) ||
        any(!is.finite(gradient)) || !is.finite(tolerance) || tolerance <= 0 ||
        any(abs(gradient) > tolerance)) {
        stop("Configural cluster '", id, "': no verified near-zero optimizer gradient. ",
             "Refit before profiling.", call. = FALSE)
    }
    issues <- .metric_variance_issues(pt, id, "configural")
    admissible <- isTRUE(row_admissible) && isTRUE(post_check) && nrow(issues) == 0L
    if (policy == "require" && !admissible) {
        stop("Cluster '", id, "' is not an admissible interior configural fit.", call. = FALSE)
    }
    if (policy == "allow" && !admissible) {
        variance_only <- .metric_variance_only(fit, issues, post_check)
        if (!isTRUE(post_check) && !variance_only) {
            stop("Configural cluster '", id, "': lavaan post-check failure is not ",
                 "explained solely by negative variances.", call. = FALSE)
        }
        # Raw cluster_fit() and the separate moment/raw fitting pipelines
        # use these two messages for diagnosed post-check failures.
        row_post_check <- identical(row_admissible, FALSE) && length(row_note) == 1L &&
            row_note %in% c("Post-check failed (negative variance or Heywood case)",
                            "lavaan post-check failed.")
        if (!isTRUE(row_admissible) && !(row_post_check && variance_only)) {
            stop("Configural cluster '", id, "': row inadmissibility is not explained ",
                 "solely by negative variances.", call. = FALSE)
        }
    }
    list(configural_chisq = discrepancy$chisq, admissible = admissible,
         variance_issues = issues)
}

.profile_discrepancy_tolerance <- function(constrained, configural, error_scale) {
    # Allow for cancellation at the scale of the discrepancies and for
    # roundoff from forming them. The sample-size term is already an
    # absolute allowance; multiplying it by the discrepancy scale again
    # would make it grow quadratically when the discrepancies grow with N.
    tolerance <- sqrt(.Machine$double.eps) *
        max(1, abs(constrained), abs(configural))
    if (!is.null(error_scale) && is.finite(error_scale) && error_scale > 0) {
        tolerance <- max(tolerance, 100 * .Machine$double.eps * error_scale)
    }
    tolerance
}

# Allow cancellation in the difference of separately evaluated discrepancies,
# without converting a materially negative LR to a test.
.profile_lr_test <- function(constrained, configural, df, error_scale = NULL) {
    difference <- constrained - configural
    tolerance <- .profile_discrepancy_tolerance(constrained, configural, error_scale)
    if (!is.finite(difference) || difference < -tolerance) {
        return(list(test = NULL, note = paste0(
            "Profile likelihood-ratio test unavailable: invalid discrepancy difference (",
            format(difference, digits = 7), ")."
        )))
    }
    statistic <- max(0, difference)
    list(test = list(statistic = statistic, df = df,
                    p_value = stats::pchisq(statistic, df, lower.tail = FALSE),
                    log_p_value = stats::pchisq(statistic, df, lower.tail = FALSE,
                                               log.p = TRUE)),
         note = NULL)
}

.profile_cov_information <- function(precision, derivatives, d_sigma) {
    # vec(K D K) = (K %x% K) vec(D) for symmetric precision K.
    weighted <- vapply(derivatives, function(d) {
        as.vector(precision %*% d %*% precision)
    }, numeric(length(precision)))
    crossprod(d_sigma, weighted)
}

.metric_cov_tangent <- function(ratios, fit, factor, indicators, residual_pairs,
                                marker_scale = 1) {
    marker <- setdiff(indicators, names(ratios))
    a <- c(stats::setNames(1, marker), ratios)[indicators]
    p <- length(a)
    estimates <- lavaan::lavInspect(fit, "est")
    psi <- unname(estimates$psi[factor, factor]) * marker_scale^2
    theta <- estimates$theta[indicators, indicators, drop = FALSE]
    sigma <- psi * tcrossprod(a) + theta
    root <- chol(sigma)
    precision <- chol2inv(root)
    basis <- diag(p)
    derivatives <- c(
        lapply(match(names(ratios), indicators), function(k) psi * (
            tcrossprod(basis[, k], a) + tcrossprod(a, basis[, k])
        )),
        list(tcrossprod(a)),
        lapply(seq_len(p), function(k) tcrossprod(basis[, k])),
        lapply(residual_pairs, function(pair) {
            i <- match(pair[1], indicators); j <- match(pair[2], indicators)
            tcrossprod(basis[, i], basis[, j]) + tcrossprod(basis[, j], basis[, i])
        })
    )
    list(sigma = sigma, psi = psi, theta = theta, precision = precision,
         derivatives = derivatives)
}

.metric_score_components <- function(ratios, fit, moments, factor, indicators,
                                     residual_pairs) {
    # Free observed means leave the covariance profile score unchanged.
    tangent <- .metric_cov_tangent(ratios, fit, factor, indicators, residual_pairs)
    precision <- tangent$precision
    derivatives <- tangent$derivatives
    d_sigma <- vapply(derivatives, as.vector, numeric(length(precision)))
    q <- length(ratios)
    m <- moments$n - 1
    kernel <- precision %*% moments$covariance %*% precision - precision
    score <- drop(m / 2 * crossprod(d_sigma, as.vector(kernel)))
    information <- m / 2 * .profile_cov_information(precision, derivatives, d_sigma)
    nuisance <- seq.int(q + 1L, length(score))
    i_eta <- information[nuisance, nuisance, drop = FALSE]
    i_eta_r <- information[nuisance, seq_len(q), drop = FALSE]
    if (any(!is.finite(i_eta)) || inherits(try(chol(i_eta), silent = TRUE), "try-error")) {
        stop("Conditional nuisance expected information is not positive definite.", call. = FALSE)
    }
    i_eta_inv_s <- tryCatch(solve(i_eta, score[nuisance]), error = function(e) NULL)
    i_eta_inv_r <- tryCatch(solve(i_eta, i_eta_r), error = function(e) NULL)
    if (is.null(i_eta_inv_s) || is.null(i_eta_inv_r)) stop("Conditional nuisance expected information is singular.", call. = FALSE)
    i_profile <- information[seq_len(q), seq_len(q), drop = FALSE] -
        t(i_eta_r) %*% i_eta_inv_r
    nuisance_decrement <- drop(crossprod(score[nuisance], i_eta_inv_s))
    if (!is.finite(nuisance_decrement) || nuisance_decrement < 0) {
        stop("Conditional nuisance decrement is invalid.", call. = FALSE)
    }
    if (any(!is.finite(i_profile)) || inherits(try(chol(i_profile), silent = TRUE), "try-error")) stop("Efficient profile information is not positive definite.", call. = FALSE)
    list(score = score, information = information,
         profile_score = score[seq_len(q)], profile_information = i_profile,
         nuisance_decrement = nuisance_decrement, sigma = tangent$sigma,
         psi = tangent$psi, theta = tangent$theta)
}

.profile_partable_template <- function(fit) {
    pt <- lavaan::parTable(fit)
    # Only carry forward the model specification. Warm starts are supplied
    # separately, from the most recent accepted fit.
    pt$start <- pt$est <- pt$se <- NULL
    pt
}

.profile_conditional_fit <- function(args, template, factor, loadings, intercepts = NULL) {
    if (is.null(template)) return(do.call(lavaan::cfa, args))

    loading_rows <- which(template$op == "=~" & template$lhs == factor &
                          template$free == 0L)
    loading_values <- loadings[template$rhs[loading_rows]]
    intercept_rows <- integer()
    intercept_values <- character()
    if (!is.null(intercepts)) {
        intercept_rows <- which(template$op == "~1" & template$free == 0L &
                                template$lhs %in% names(intercepts))
        intercept_values <- intercepts[template$lhs[intercept_rows]]
    }
    # Use the same decimal values as the syntax would parse. The scalar
    # factor mean is free and is not an observed-intercept coordinate.
    values <- suppressWarnings(as.numeric(c(loading_values, intercept_values)))
    if (length(loading_rows) != length(loadings) || anyDuplicated(names(loading_values)) ||
        length(intercept_rows) != length(intercepts) || anyDuplicated(names(intercept_values)) ||
        any(!is.finite(values))) {
        return(do.call(lavaan::cfa, args))
    }

    template$ustart[c(loading_rows, intercept_rows)] <- values
    template_args <- args
    template_args$model <- template
    fit <- tryCatch(do.call(lavaan::cfa, template_args), error = function(e) NULL)
    # Reuse is an optimization; let the original syntax call (and its error,
    # if any) determine the outcome when fitting the template fails.
    if (is.null(fit)) return(do.call(lavaan::cfa, args))
    # Keep the same replayable syntax call as for the cold fit.
    fit@call$model <- args$model
    fit
}

.metric_profile_once <- function(ratios, summaries, previous_fits = NULL, baseline = TRUE,
                                 templates = NULL, n_weighted = FALSE) {
    ids <- names(summaries)
    factors <- summaries[[1]]$factor
    indicators <- summaries[[1]]$indicators
    marker <- summaries[[1]]$marker
    ratio_items <- setdiff(indicators, marker)
    loadings <- c(1, unname(ratios[ratio_items]))
    names(loadings) <- c(marker, ratio_items)
    fixed_loadings <- stats::setNames(formatC(loadings, digits = 17, format = "fg", flag = "#"),
                                     names(loadings))
    terms <- paste0(fixed_loadings, "*", names(loadings))
    load_line <- paste0(factors, " =~ ", paste(terms, collapse = " + "))
    result_fits <- stats::setNames(vector("list", length(ids)), ids)
    components <- stats::setNames(vector("list", length(ids)), ids)
    failures <- list()
    for (id in ids) {
        summary <- summaries[[id]]
        pair_lines <- vapply(summary$residual_pair_names, function(pair) {
            paste(pair[1], "~~", pair[2])
        }, character(1))
        model <- paste(c(load_line, paste(factors, "~~ NA*", factors), pair_lines), collapse = "\n")
        # These are lavaan's effective sample statistics, after any input
        # `sample.cov.rescale` operation. Do not rescale them a second time.
        args <- list(model = model, sample.cov = summary$moments$covariance,
                     sample.nobs = summary$moments$n,
                     sample.cov.rescale = FALSE, estimator = "ML",
                     likelihood = "wishart", meanstructure = summary$mean_structure,
                      auto.fix.first = FALSE, se = "none", warn = FALSE,
                      baseline = baseline)
        if (summary$mean_structure) args$sample.mean <- summary$moments$mean
        if (!is.null(previous_fits)) args$start <- lavaan::coef(previous_fits[[id]])
        fit <- tryCatch(.profile_conditional_fit(args, templates[[id]], factors, fixed_loadings),
                        error = identity)
        if (inherits(fit, "error")) {
            failures[[id]] <- conditionMessage(fit)
            next
        }
        if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
            failures[[id]] <- "Conditional lavaan fit did not converge."
            next
        }
        discrepancy <- tryCatch(.metric_discrepancy(fit, summary$moments, indicators),
                                error = identity)
        if (inherits(discrepancy, "error")) {
            failures[[id]] <- conditionMessage(discrepancy)
            next
        }
        comp <- tryCatch(.metric_score_components(
            ratios, fit, summary$moments, factors, indicators,
            summary$residual_pair_names
        ), error = function(e) e)
        if (inherits(comp, "error")) {
            failures[[id]] <- conditionMessage(comp)
            next
        }
        issues <- .metric_variance_issues(lavaan::parTable(fit), id, "conditional")
        post_check <- tryCatch(suppressWarnings(lavaan::lavInspect(fit, "post.check")),
                               error = function(e) NA)
        if (!isTRUE(post_check) && !.metric_variance_only(fit, issues, post_check)) {
            failures[[id]] <- paste("Conditional lavaan post-check failure is not",
                                    "explained solely by negative variances.")
            next
        }
        admissible <- isTRUE(post_check) && nrow(issues) == 0L
        result_fits[[id]] <- fit
        components[[id]] <- c(comp, list(chisq = discrepancy$direct,
            admissible = admissible, discrepancy_error = discrepancy$error,
            variance_issues = issues))
    }
    if (length(failures)) return(list(ok = FALSE, failures = failures,
                                      fits = result_fits, components = components))
    .metric_profile_state(ratios, result_fits, components, summaries, n_weighted)
}

.metric_profile_state <- function(ratios, fits, components, summaries, n_weighted) {
    weights <- if (n_weighted) vapply(summaries, function(s) {
        s$moments$n / (s$moments$n - 1)
    }, numeric(1)) else rep(1, length(summaries))
    score <- Reduce(`+`, Map(function(x, w) w * x$profile_score, components, weights))
    information <- Reduce(`+`, Map(function(x, w) w * x$profile_information, components, weights))
    decrement <- tryCatch(drop(crossprod(score, solve(information, score))), error = function(e) Inf)
    chisq <- vapply(components, `[[`, numeric(1), "chisq")
    objective <- sum(weights * chisq)
    if (!is.finite(decrement) || decrement < 0 || !is.finite(objective)) {
        return(list(ok = FALSE, failures = list("Global profile discrepancy, score or information is invalid.")))
    }
    list(ok = TRUE, ratios = ratios, fits = fits, components = components,
         chisq = sum(chisq), objective = objective,
         score = score, information = information, decrement = decrement,
         max_nuisance_decrement = max(weights * vapply(components, `[[`, numeric(1), "nuisance_decrement")),
         admissible = all(vapply(components, `[[`, logical(1), "admissible")),
         discrepancy_error = max(vapply(components, `[[`, numeric(1), "discrepancy_error")))
}

.metric_control <- function(control, metric_profile = FALSE) {
    defaults <- list(max_backtracks = 10L, score_tolerance = 1e-6,
                     objective_tolerance = 1e-7, nuisance_tolerance = 1e-6,
                     armijo = 1e-4)
    if (metric_profile) defaults$retry_markers <- character()
    if (!is.list(control) || (length(control) &&
        (is.null(names(control)) || anyNA(names(control)) || any(!nzchar(names(control)))))) {
        stop("`control` must be a named list of supported profile controls.", call. = FALSE)
    }
    unknown <- setdiff(names(control), names(defaults))
    if (length(unknown)) stop("Unknown profile control(s): ", paste(unknown, collapse = ", "), call. = FALSE)
    out <- utils::modifyList(defaults, control)
    if (metric_profile && (!is.character(out$retry_markers) || !is.null(dim(out$retry_markers)) ||
        anyNA(out$retry_markers) ||
        any(!nzchar(out$retry_markers)) || anyDuplicated(out$retry_markers))) {
        stop("`control$retry_markers` must be a character vector of unique indicator names.", call. = FALSE)
    }
    if (!is.numeric(out$max_backtracks) || length(out$max_backtracks) != 1L ||
        !is.finite(out$max_backtracks) || out$max_backtracks < 0 ||
        out$max_backtracks != floor(out$max_backtracks) || out$max_backtracks > .Machine$integer.max) {
        stop("`control$max_backtracks` must be a finite nonnegative integer.", call. = FALSE)
    }
    for (nm in c("score_tolerance", "objective_tolerance", "nuisance_tolerance")) {
        if (!is.numeric(out[[nm]]) || length(out[[nm]]) != 1L || !is.finite(out[[nm]]) || out[[nm]] <= 0) {
            stop("`control$", nm, "` must be a finite positive number.", call. = FALSE)
        }
    }
    if (!is.numeric(out$armijo) || length(out$armijo) != 1L || !is.finite(out$armijo) || out$armijo <= 0 || out$armijo >= 0.5) {
        stop("`control$armijo` must be a finite number strictly between 0 and 0.5.", call. = FALSE)
    }
    out$max_backtracks <- as.integer(out$max_backtracks)
    out
}

.metric_profile_attempts <- function(md_ratios, summaries, cfg, max_steps, control,
                                     admissibility, baseline) {
    marker <- summaries[[1]]$marker
    ratio_items <- setdiff(summaries[[1]]$indicators, marker)
    attempts <- list()
    selected <- NULL
    selected_attempt <- NA_integer_
    started <- proc.time()[["elapsed"]]
    for (start_marker in c(marker, setdiff(control$retry_markers, marker))) {
        source <- if (identical(start_marker, marker)) "md" else "skipped"
        note <- NULL
        if (start_marker == marker) {
            ratios <- md_ratios
            if (is.null(ratios)) {
                source <- "median"
                usable <- Filter(Negate(is.null), lapply(summaries, `[[`, "ratios"))
                if (length(usable)) {
                    ratios <- apply(do.call(rbind, usable), 2L, stats::median)
                } else {
                    note <- "No usable requested-marker configural loading ratios."
                }
            }
        } else {
            alternate <- Map(function(z, id) {
                covload <- z[["loading_covariance"]]
                if (is.null(covload)) {
                    covload <- simpleError(z[["loading_covariance_note"]] %||%
                        paste0("Loading covariance is unavailable for cluster '", id, "'."))
                }
                .metric_ratio_summary(z$loadings[z$indicators], covload, start_marker, id, optional = TRUE)
            }, summaries, names(summaries))
            md <- .metric_md(alternate, covariance_source = NULL, optional = TRUE)
            ratios <- md$ratios
            if (is.null(ratios)) {
                # A variance-only configural failure withholds the MD
                # covariance. Under "allow", use a covariance-free median
                # start for the sensitivity profile. MD inference stays
                # unavailable because md_ratios is unchanged.
                source <- "median"
                usable <- Filter(Negate(is.null), lapply(alternate, `[[`, "ratios"))
                sensitivity_start <- admissibility == "allow" &&
                    any(!vapply(summaries, function(z) isTRUE(z$admissible), logical(1)))
                if (sensitivity_start && length(usable)) {
                    pattern <- c(stats::setNames(1, start_marker),
                                 apply(do.call(rbind, usable), 2L, stats::median))
                    ratios <- .metric_ratios(pattern, marker)
                    if (is.null(ratios)) {
                        note <- "Requested marker is zero or numerically weak in the alternate median pattern."
                    }
                } else {
                    note <- md$note
                }
            } else {
                pattern <- c(stats::setNames(1, start_marker), ratios)
                ratios <- .metric_ratios(pattern, marker)
                source <- "md"
                if (is.null(ratios)) note <- "Requested marker is zero or numerically weak in the alternate MD pattern."
            }
        }
        if (is.null(ratios)) {
            attempts[[length(attempts) + 1L]] <- list(marker = start_marker,
                source = source, starting_ratios = NULL, status = "skipped_start",
                accepted_updates = 0L, evaluations = 0L, final_chisq = NA_real_, note = note)
            next
        }
        ratios <- ratios[ratio_items]
        fit <- .metric_run_profile(ratios, summaries, cfg, max_steps, control,
                                  baseline = baseline, admissibility = admissibility)
        attempts[[length(attempts) + 1L]] <- c(list(marker = start_marker,
            source = source, starting_ratios = ratios),
            fit$summary[c("status", "accepted_updates", "evaluations", "final_chisq")],
            list(note = fit$lr_note, failures = fit$failures))
        # Take the first valid LR in the requested order, regardless of its
        # magnitude. If all starts fail, keep the first run for diagnostics.
        if (is.null(selected) || !is.null(fit$lr)) {
            selected <- fit
            selected_attempt <- length(attempts)
        }
        if (!is.null(fit$lr)) break
    }
    if (is.null(selected)) {
        selected <- list(summary = list(status = "no_usable_start", accepted_updates = 0L,
            evaluations = 0L), trace = data.frame())
    }
    selected$summary$admissibility <- admissibility
    selected$summary$attempts <- attempts
    selected$summary$selected_attempt <- selected_attempt
    selected$summary$total_evaluations <- sum(vapply(attempts, `[[`, numeric(1), "evaluations"))
    selected$summary$total_elapsed_seconds <- proc.time()[["elapsed"]] - started
    selected
}

.metric_run_profile <- function(initial_ratios, summaries, cfg, max_steps, control,
                                baseline = TRUE, admissibility = "require",
                                initial_state = NULL, n_weighted = FALSE) {
    started <- proc.time()[["elapsed"]]
    configural_chisq <- sum(vapply(summaries, `[[`, numeric(1), "configural_chisq"))
    # .metric_profile_once() returns ok = TRUE only if any post-check
    # failures are independently diagnosed as variance-only.
    eligible <- function(state) admissibility == "allow" || isTRUE(state$admissible)
    evaluations <- if (is.null(initial_state)) 1L else 0L
    current <- if (is.null(initial_state)) {
        .metric_profile_once(initial_ratios, summaries, baseline = baseline, n_weighted = n_weighted)
    } else {
        .metric_profile_state(initial_state$ratios, initial_state$fits,
                              initial_state$components, summaries, n_weighted)
    }
    trial_failures <- list()
    empty_trace <- data.frame()
    if (!isTRUE(current$ok)) {
        return(list(ratios = initial_ratios, se = NULL, covariance = NULL,
            summary = list(status = "initial_profile_failed", configural_chisq = configural_chisq,
                initial_chisq = NA_real_, final_chisq = NA_real_,
                increase_over_configural = NA_real_, score_decrement = NA_real_,
                accepted_updates = 0L, evaluations = evaluations,
                elapsed_seconds = proc.time()[["elapsed"]] - started),
            trace = empty_trace, failures = current$failures,
            initial_failure = current, fits = NULL))
    }
    ratio_fields <- paste0("ratio_", names(initial_ratios))
    trace_row <- function(state, iteration, alpha, backtracks) {
        data.frame(iteration = iteration, chisq = state$chisq,
            increase_over_configural = state$chisq - configural_chisq,
            score_decrement = state$decrement,
            max_absolute_score = max(abs(state$score)),
            max_nuisance_decrement = state$max_nuisance_decrement,
            step_length = alpha, backtracks = backtracks,
            profile_evaluations = evaluations, admissible = state$admissible,
            discrepancy_error = state$discrepancy_error,
            elapsed_seconds = proc.time()[["elapsed"]] - started,
            as.list(stats::setNames(as.numeric(state$ratios), ratio_fields)),
            check.names = FALSE)
    }
    # Ratios are named for trace output and the solver's common coordinates.
    current$ratios <- initial_ratios
    trace <- trace_row(current, 0L, 0, 0L)
    accepted_updates <- 0L
    status <- "maximum_steps"
    if (!eligible(current)) {
        status <- "initial_inadmissible"
    } else if (current$max_nuisance_decrement > control$nuisance_tolerance) {
        status <- "nuisance_not_converged"
    } else if (current$decrement < control$score_tolerance) {
        status <- "score_converged"
    } else if (max_steps == 0L) {
        status <- "finite_step"
    } else {
        for (iteration in seq_len(max_steps)) {
            direction <- tryCatch(drop(solve(current$information, current$score)),
                                  error = function(e) NULL)
            if (is.null(direction) || any(!is.finite(direction))) {
                status <- "line_search_failed"
                trial_failures[[length(trial_failures) + 1L]] <- list(
                    iteration = iteration, reason = "Global expected information is singular or non-finite.")
                break
            }
            predicted_ascent <- sum(current$score * direction)
            if (!is.finite(predicted_ascent) || predicted_ascent <= 0) {
                status <- "line_search_failed"
                trial_failures[[length(trial_failures) + 1L]] <- list(
                    iteration = iteration, reason = "Scoring direction is not an ascent direction.")
                break
            }
            accepted <- FALSE
            if (iteration == 1L) {
                templates <- lapply(current$fits, .profile_partable_template)
            }
            for (backtrack in 0:control$max_backtracks) {
                alpha <- 2^(-backtrack)
                candidate_ratios <- current$ratios + alpha * direction
                candidate <- .metric_profile_once(candidate_ratios, summaries,
                    previous_fits = current$fits, baseline = baseline, templates = templates,
                    n_weighted = n_weighted)
                evaluations <- evaluations + 1L
                armijo_bound <- current$objective - 2 * control$armijo * alpha * predicted_ascent
                good <- isTRUE(candidate$ok) && eligible(candidate) &&
                    candidate$max_nuisance_decrement <= control$nuisance_tolerance &&
                    candidate$objective <= armijo_bound
                if (good) {
                    candidate$ratios <- candidate_ratios
                    accepted <- TRUE
                    break
                }
                trial_failures[[length(trial_failures) + 1L]] <- list(
                    iteration = iteration, alpha = alpha,
                    reason = if (!isTRUE(candidate$ok)) candidate$failures else
                         if (!eligible(candidate)) "Conditional state is inadmissible." else
                        if (candidate$max_nuisance_decrement > control$nuisance_tolerance) "Conditional nuisance scores exceed tolerance." else
                        paste0("Armijo objective condition failed (trial = ", signif(candidate$objective, 7),
                               ", bound = ", signif(armijo_bound, 7), ")."))
            }
            if (!accepted) {
                status <- "line_search_failed"
                break
            }
            improvement <- current$objective - candidate$objective
            current <- candidate
            accepted_updates <- accepted_updates + 1L
            trace <- rbind(trace, trace_row(current, iteration, alpha, backtrack))
            if (current$decrement < control$score_tolerance) {
                status <- "score_converged"
                break
            }
            if (improvement < control$objective_tolerance) {
                status <- "objective_stalled"
                break
            }
        }
    }
    profile_covariance <- tryCatch(solve(current$information), error = function(e) NULL)
    if (!is.null(profile_covariance) &&
        (any(!is.finite(profile_covariance)) || any(diag(profile_covariance) <= 0))) {
        profile_covariance <- NULL
    }
    profile_se <- if (is.null(profile_covariance)) NULL else sqrt(diag(profile_covariance))
    if (!is.null(profile_se)) names(profile_se) <- names(current$ratios)
    lr <- lr_note <- NULL
    if (identical(status, "score_converged") && is.null(profile_covariance)) {
        lr_note <- "Profile likelihood-ratio test unavailable: invalid global expected information."
    } else if (identical(status, "score_converged") && eligible(current) &&
               current$max_nuisance_decrement <= control$nuisance_tolerance) {
        expected_df <- length(initial_ratios) * (length(summaries) - 1L)
        configural_fits <- .stored_cluster_lavaan_fits(cfg)
        configural_parameters <- sum(vapply(names(summaries), function(id) {
            length(lavaan::coef(configural_fits[[id]]))
        }, integer(1)))
        conditional_parameters <- sum(vapply(current$fits, function(fit) length(lavaan::coef(fit)), integer(1)))
        df <- configural_parameters - conditional_parameters - length(initial_ratios)
        if (df != expected_df) stop("Profile LR parameter counts do not match the supported equality-test degrees of freedom.", call. = FALSE)
        error_scale <- sum(vapply(summaries, function(z) z$moments$n - 1,
                                  numeric(1)))
        checked <- .profile_lr_test(current$chisq, configural_chisq, df,
                                   error_scale = error_scale)
        lr <- checked$test
        lr_note <- checked$note
        if (admissibility == "allow" && !is.null(lr)) {
            cfg_ok <- vapply(summaries, `[[`, logical(1), "admissible")
            metric_ok <- vapply(current$components, `[[`, logical(1), "admissible")
            lr <- list(statistic = lr$statistic, df = lr$df,
                       nominal_p_value = lr$p_value, nominal_log_p_value = lr$log_p_value,
                       inference = "nominal chi-square sensitivity reference only",
                       affected_clusters = list(configural = names(cfg_ok)[!cfg_ok],
                                                conditional = names(metric_ok)[!metric_ok]),
                       variance_issues = do.call(rbind, c(lapply(summaries, `[[`, "variance_issues"),
                           lapply(current$components, `[[`, "variance_issues"))))
        }
    }
    cluster_diagnostics <- do.call(rbind, lapply(names(current$components), function(id) {
        component <- current$components[[id]]
        data.frame(cluster = id, chisq = component$chisq,
                   nuisance_decrement = component$nuisance_decrement,
                   admissible = component$admissible,
                   discrepancy_error = component$discrepancy_error,
                   row.names = NULL)
    }))
    list(ratios = current$ratios, se = profile_se, covariance = profile_covariance,
        score = current$score, information = current$information,
        summary = list(status = status, configural_chisq = configural_chisq,
            initial_chisq = trace$chisq[1], final_chisq = current$chisq,
            increase_over_configural = current$chisq - configural_chisq,
            score_decrement = current$decrement,
            accepted_updates = accepted_updates, evaluations = evaluations,
            elapsed_seconds = proc.time()[["elapsed"]] - started,
            max_nuisance_decrement = current$max_nuisance_decrement,
            admissible = current$admissible,
            interior = current$admissible &&
                all(vapply(current$fits, .profile_fit_interior, logical(1)))),
        trace = trace, failures = trial_failures, initial_failure = NULL,
        cluster_diagnostics = cluster_diagnostics,
        fits = current$fits, lr = lr, lr_note = lr_note, state = current)
}

# MLM inference has its own n-weighted endpoint. The reported nominal LR,
# common estimates, retained fits, and profile covariance remain n-1 weighted.
.metric_mlm_inference <- function(cfg, summaries, profiling, admissibility, metric_rmsea_swain = FALSE,
                                  cfi_robust = FALSE, cfi_robust_swain = FALSE) {
    unavailable <- function(reason) {
        diagnostic <- .profile_index_unavailable(reason)
        indices <- c(diagnostic, list(vs_configural = diagnostic))
        if (metric_rmsea_swain) indices$swain <- diagnostic
        indices <- c(indices, .profile_cfi_unavailable(reason, cfi_robust, cfi_robust_swain))
        list(likelihood_ratio_scaled = diagnostic, fit_indices = indices)
    }
    if (admissibility != "require") {
        return(unavailable("Unrestricted sensitivity profiles do not support the scaled test."))
    }
    issue <- .profile_mlm_issue(profiling)
    if (!is.null(issue)) return(unavailable(issue))
    fits <- .stored_cluster_lavaan_fits(cfg)[names(summaries)]
    vars <- summaries[[1L]]$indicators
    n <- vapply(summaries, function(z) z$moments$n, numeric(1))
    gammas <- .profile_index_guard(Map(.profile_mlm_case_gamma, fits, summaries, names(summaries)))
    if (identical(gammas$status, "unavailable")) return(unavailable(gammas$reason))
    cov_gammas <- Map(.profile_mlm_cov_gamma, gammas, summaries)
    fit <- .profile_index_guard(.metric_mlm_endpoint(cfg, summaries, profiling$ratios, cov_gammas,
                                                    initial_state = profiling$state))
    if (identical(fit$status, "unavailable")) return(unavailable(fit$reason))
    metric <- fit$stats

    configural <- .profile_index_guard(.profile_mlm_configural_endpoint(fits, summaries, gammas))
    scaled <- if (identical(configural$status, "unavailable")) configural else
        .profile_index_guard(.metric_mlm_sb(configural, metric, profiling$lr$df, n))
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
    indices <- c(indices, .profile_mlm_cfi_indices(metric, summaries, cov_gammas,
                                                 cfi_robust, cfi_robust_swain, correction))
    list(likelihood_ratio_scaled = scaled, fit_indices = indices)
}

.metric_mlm_endpoint <- function(cfg, summaries, start, gammas, initial_state = NULL) {
    polished <- .metric_run_profile(start, summaries, cfg, max_steps = 25L,
        control = .profile_mlm_polish_control(), baseline = FALSE, initial_state = initial_state,
        n_weighted = TRUE)
    .profile_mlm_certify_polish(polished, "metric")
    blocks <- Map(function(fit, s, gamma) {
        if (!.metric_mlm_at_sample_means(fit, s)) {
            stop("The metric endpoint does not reproduce the unrestricted observed means.", call. = FALSE)
        }
        block <- .metric_mlm_trace_block(fit, s, polished$ratios, gamma)
        if (!isTRUE(lavaan::lavInspect(fit, "test")$standard$df == block$df)) {
            stop("Conditional metric degrees of freedom do not match the covariance tangent.", call. = FALSE)
        }
        block
    }, polished$fits, summaries, gammas)
    list(stats = .profile_mlm_endpoint_stats(blocks, summaries, polished, length(start)),
         endpoint = c(.profile_mlm_provenance(polished), list(ratios = polished$ratios)),
         fits = polished$fits)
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
.metric_mlm_trace_block <- function(fit, summary, ratios, gamma, marker_scale = 1) {
    vars <- summary$indicators
    tangent <- .metric_cov_tangent(ratios, fit, summary$factor, vars,
                                   summary$residual_pair_names, marker_scale)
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
