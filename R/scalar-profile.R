.scalar_tangent <- function(coordinates, fit, factor, indicators, residual_pairs,
                            marker_origin = 0) {
    p <- length(indicators)
    q <- p - 1L
    ratios <- coordinates[seq_len(q)]
    contrasts <- coordinates[q + seq_len(q)]
    marker <- indicators[1L]
    a <- c(stats::setNames(1, marker), ratios)
    b <- c(stats::setNames(0, marker), contrasts)
    estimates <- lavaan::lavInspect(fit, "est")
    psi <- unname(estimates$psi[factor, factor])
    # In lavaan's reference-group gauge, let nu be the shared intercepts and
    # tau_g the latent means (tau_ref = 0). Here b = nu - a * nu_marker,
    # alpha_g = tau_g + nu_marker. Conversely nu = b + a * alpha_ref.
    # Thus each alpha_g is a free nuisance direction, including in the
    # reference group; no ambient equality-constrained inverse is needed.
    alpha <- unname(estimates$alpha[factor, 1L])
    theta <- estimates$theta[indicators, indicators, drop = FALSE]
    sigma <- psi * tcrossprod(a) + theta
    mu <- b + alpha * a
    root <- chol(sigma)
    precision <- chol2inv(root)
    basis <- diag(p)
    derivatives <- c(
        lapply(seq_len(q), function(k) psi * (
            tcrossprod(basis[, k + 1L], a) + tcrossprod(a, basis[, k + 1L])
        )),
        rep(list(matrix(0, p, p)), q),
        list(matrix(0, p, p)),
        list(tcrossprod(a)),
        lapply(seq_len(p), function(k) tcrossprod(basis[, k])),
        lapply(residual_pairs, function(pair) {
            i <- match(pair[1], indicators); j <- match(pair[2], indicators)
            tcrossprod(basis[, i], basis[, j]) + tcrossprod(basis[, j], basis[, i])
        })
    )
    d_mu <- cbind((alpha - marker_origin) * basis[, -1L, drop = FALSE],
                  basis[, -1L, drop = FALSE], a,
                  matrix(0, p, 1L + p + length(residual_pairs)))
    list(sigma = sigma, mu = mu, precision = precision, derivatives = derivatives,
         d_mu = d_mu, psi = psi, alpha = alpha, theta = theta)
}

.scalar_score_components <- function(coordinates, fit, moments, factor,
                                     indicators, residual_pairs, marker_origin = 0) {
    t <- .scalar_tangent(coordinates, fit, factor, indicators, residual_pairs, marker_origin)
    precision <- t$precision
    d_sigma <- vapply(t$derivatives, as.vector, numeric(length(precision)))
    d_mu <- t$d_mu
    residual <- moments$mean - t$mu
    m <- moments$n - 1
    kernel <- precision %*% (moments$covariance + tcrossprod(residual)) %*% precision - precision
    score_cov <- drop(m / 2 * crossprod(d_sigma, as.vector(kernel)))
    score_mean <- drop(m * crossprod(d_mu, precision %*% residual))
    score <- score_cov + score_mean
    information <- m / 2 * .profile_cov_information(precision, t$derivatives, d_sigma) +
        m * crossprod(d_mu, precision %*% d_mu)
    n_common <- length(coordinates)
    nuisance <- seq.int(n_common + 1L, length(score))
    i_eta <- information[nuisance, nuisance, drop = FALSE]
    i_eta_r <- information[nuisance, seq_len(n_common), drop = FALSE]
    i_eta_inv_s <- tryCatch(solve(i_eta, score[nuisance]), error = function(e) NULL)
    i_eta_inv_r <- tryCatch(solve(i_eta, i_eta_r), error = function(e) NULL)
    if (is.null(i_eta_inv_s) || is.null(i_eta_inv_r)) stop("Conditional nuisance expected information is singular.", call. = FALSE)
    profile_information <- information[seq_len(n_common), seq_len(n_common), drop = FALSE] -
        t(i_eta_r) %*% i_eta_inv_r
    nuisance_decrement <- drop(crossprod(score[nuisance], i_eta_inv_s))
    if (!is.finite(nuisance_decrement) || nuisance_decrement < 0 ||
        any(!is.finite(profile_information)) || inherits(try(chol(profile_information), silent = TRUE), "try-error")) {
        stop("Efficient scalar profile information is not positive definite (minimum eigenvalue ",
             signif(min(eigen(profile_information, symmetric = TRUE, only.values = TRUE)$values), 5), ").", call. = FALSE)
    }
    list(score = score, profile_score = score[seq_len(n_common)],
         profile_information = profile_information,
         nuisance_decrement = nuisance_decrement, sigma = t$sigma, mu = t$mu,
         psi = t$psi, alpha = t$alpha, theta = t$theta)
}

.scalar_profile_once <- function(coordinates, summaries, previous_fits = NULL, baseline = TRUE,
                                 templates = NULL, n_weighted = FALSE, marker_origin = 0) {
    ids <- names(summaries)
    first <- summaries[[1L]]
    indicators <- first$indicators
    q <- length(indicators) - 1L
    ratios <- coordinates[seq_len(q)]
    contrasts <- coordinates[q + seq_len(q)]
    loadings <- c(1, unname(ratios))
    intercepts <- c(0, unname(contrasts))
    names(loadings) <- names(intercepts) <- indicators
    fixed_loadings <- stats::setNames(formatC(loadings, digits = 17, format = "fg", flag = "#"),
                                     indicators)
    fixed_intercepts <- stats::setNames(formatC(intercepts, digits = 17, format = "fg", flag = "#"),
                                       indicators)
    terms <- paste0(fixed_loadings, "*", indicators)
    load_line <- paste0(first$factor, " =~ ", paste(terms, collapse = " + "))
    intercept_lines <- paste0(indicators, " ~ ", fixed_intercepts, "*1")
    result_fits <- stats::setNames(vector("list", length(ids)), ids)
    components <- stats::setNames(vector("list", length(ids)), ids)
    failures <- list()
    for (id in ids) {
        summary <- summaries[[id]]
        pair_lines <- vapply(summary$residual_pair_names, function(pair) {
            paste(pair[1], "~~", pair[2])
        }, character(1))
        model <- paste(c(load_line, intercept_lines,
            paste(first$factor, "~ NA*1"), paste(first$factor, "~~ NA*", first$factor),
            pair_lines), collapse = "\n")
        # These are lavaan's effective sample statistics, after any input
        # `sample.cov.rescale` operation. Do not rescale them a second time.
        args <- list(model = model, sample.cov = summary$moments$covariance,
                     sample.mean = summary$moments$mean,
                     sample.nobs = summary$moments$n,
                     sample.cov.rescale = FALSE, estimator = "ML",
                     likelihood = "wishart", meanstructure = TRUE,
                      auto.fix.first = FALSE, se = "none", warn = FALSE,
                      baseline = baseline)
        if (!is.null(previous_fits)) args$start <- lavaan::coef(previous_fits[[id]])
        fit <- tryCatch(.profile_conditional_fit(args, templates[[id]], first$factor,
            fixed_loadings, fixed_intercepts), error = identity)
        if (inherits(fit, "error")) {
            failures[[id]] <- conditionMessage(fit)
            next
        }
        if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
            failures[[id]] <- "Conditional lavaan fit did not converge."
            next
        }
        admissible <- isTRUE(suppressWarnings(lavaan::lavInspect(fit, "post.check")))
        discrepancy <- tryCatch(.metric_discrepancy(fit, summary$moments, indicators),
                                error = identity)
        if (inherits(discrepancy, "error")) {
            failures[[id]] <- conditionMessage(discrepancy)
            next
        }
        comp <- tryCatch(.scalar_score_components(
            coordinates, fit, summary$moments, first$factor, indicators,
            summary$residual_pair_names, marker_origin
        ), error = function(e) e)
        if (inherits(comp, "error")) {
            failures[[id]] <- conditionMessage(comp)
            next
        }
        result_fits[[id]] <- fit
        components[[id]] <- c(comp, list(chisq = discrepancy$direct,
            admissible = admissible, discrepancy_error = discrepancy$error))
    }
    if (length(failures)) return(list(ok = FALSE, failures = failures,
                                      fits = result_fits, components = components))
    .scalar_profile_state(coordinates, result_fits, components, summaries, n_weighted)
}

.scalar_profile_state <- function(coordinates, fits, components, summaries, n_weighted) {
    state <- .metric_profile_state(coordinates, fits, components, summaries, n_weighted)
    state$ratios <- NULL
    state$coordinates <- coordinates
    state
}

.scalar_marker_origin <- function(summaries) {
    offsets <- vapply(summaries, function(s) s$moments$mean[[s$marker]], numeric(1))
    scales <- vapply(summaries, function(s) {
        sqrt(s$moments$covariance[s$marker, s$marker])
    }, numeric(1))
    origin <- mean(offsets)
    # Keep the usual coordinates unless the common marker location dwarfs
    # its scatter. Large offsets make the two mean derivative blocks nearly
    # collinear in the raw coordinates, well before parameters overflow.
    if (abs(origin) > 100 * stats::median(scales)) origin else 0
}

.scalar_origin_transform <- function(q, shift) {
    transform <- diag(2L * q)
    transform[q + seq_len(q), seq_len(q)] <- diag(shift, q)
    transform
}

.scalar_run_profile <- function(initial_coordinates, summaries, cfg, max_steps, control,
                                baseline = TRUE, initial_state = NULL, n_weighted = FALSE) {
    started <- proc.time()[["elapsed"]]
    configural_chisq <- sum(vapply(summaries, `[[`, numeric(1), "configural_chisq"))
    marker_origin <- .scalar_marker_origin(summaries)
    q <- length(initial_coordinates) %/% 2L
    # b_centered = b_raw + origin * a. Only the derivative basis changes;
    # conditional lavaan always fits the original means and raw contrasts.
    to_center <- .scalar_origin_transform(q, marker_origin)
    to_raw <- .scalar_origin_transform(q, -marker_origin)
    evaluations <- if (is.null(initial_state)) 1L else 0L
    current <- if (is.null(initial_state)) {
        .scalar_profile_once(initial_coordinates, summaries, baseline = baseline,
                             n_weighted = n_weighted, marker_origin = marker_origin)
    } else {
        .scalar_profile_state(initial_coordinates, initial_state$fits, initial_state$components,
                              summaries, n_weighted)
    }
    failures <- list()
    if (!isTRUE(current$ok)) return(list(coordinates = initial_coordinates,
        summary = list(status = "initial_profile_failed", configural_chisq = configural_chisq,
            initial_chisq = NA_real_, final_chisq = NA_real_,
            increase_over_configural = NA_real_, score_decrement = NA_real_,
            accepted_updates = 0L, evaluations = evaluations,
            elapsed_seconds = proc.time()[["elapsed"]] - started),
        trace = data.frame(), failures = current$failures,
        cluster_diagnostics = NULL, fits = NULL))
    coordinate_names <- names(initial_coordinates)
    trace_row <- function(state, iteration, alpha, backtracks) {
        data.frame(iteration = iteration, chisq = state$chisq,
            increase_over_configural = state$chisq - configural_chisq,
            score_decrement = state$decrement,
            max_absolute_score = max(abs(crossprod(to_center, state$score))),
            max_nuisance_decrement = state$max_nuisance_decrement,
            step_length = alpha, backtracks = backtracks,
            profile_evaluations = evaluations, admissible = state$admissible,
            discrepancy_error = state$discrepancy_error,
            elapsed_seconds = proc.time()[["elapsed"]] - started,
            as.list(stats::setNames(as.numeric(state$coordinates), coordinate_names)),
            check.names = FALSE)
    }
    trace <- trace_row(current, 0L, 0, 0L)
    updates <- 0L
    status <- "maximum_steps"
    if (!current$admissible) status <- "initial_inadmissible"
    else if (current$max_nuisance_decrement > control$nuisance_tolerance) status <- "nuisance_not_converged"
    else if (current$decrement < control$score_tolerance) status <- "score_converged"
    else if (max_steps == 0L) status <- "finite_step"
    else for (iteration in seq_len(max_steps)) {
        direction <- tryCatch(drop(solve(current$information, current$score)), error = function(e) NULL)
        if (is.null(direction) || any(!is.finite(direction))) {
            status <- "line_search_failed"
            failures[[length(failures) + 1L]] <- list(iteration = iteration,
                reason = "Global expected information is singular or non-finite.")
            break
        }
        predicted_ascent <- sum(current$score * direction)
        accepted <- FALSE
        if (!is.finite(predicted_ascent) || predicted_ascent <= 0) {
            status <- "line_search_failed"
            failures[[length(failures) + 1L]] <- list(iteration = iteration,
                reason = "Scoring direction is not an ascent direction.")
            break
        }
        if (iteration == 1L) {
            templates <- lapply(current$fits, .profile_partable_template)
        }
        raw_direction <- drop(to_raw %*% direction)
        for (backtrack in 0:control$max_backtracks) {
            alpha <- 2^(-backtrack)
            candidate_coordinates <- current$coordinates + alpha * raw_direction
            candidate <- .scalar_profile_once(candidate_coordinates, summaries,
                previous_fits = current$fits, baseline = baseline, templates = templates,
                n_weighted = n_weighted, marker_origin = marker_origin)
            evaluations <- evaluations + 1L
            bound <- current$objective - 2 * control$armijo * alpha * predicted_ascent
            good <- isTRUE(candidate$ok) && isTRUE(candidate$admissible) &&
                candidate$max_nuisance_decrement <= control$nuisance_tolerance &&
                candidate$objective <= bound
            if (good) {
                candidate$coordinates <- stats::setNames(candidate_coordinates, coordinate_names)
                accepted <- TRUE
                break
            }
            failures[[length(failures) + 1L]] <- list(iteration = iteration,
                alpha = alpha, reason = if (!isTRUE(candidate$ok)) candidate$failures else
                    if (!candidate$admissible) "Conditional state is inadmissible." else
                    if (candidate$max_nuisance_decrement > control$nuisance_tolerance) "Conditional nuisance scores exceed tolerance." else
                    paste0("Armijo objective condition failed (trial = ", signif(candidate$objective, 7),
                           ", bound = ", signif(bound, 7), ")."))
        }
        if (!accepted) {
            status <- "line_search_failed"
            break
        }
        improvement <- current$objective - candidate$objective
        current <- candidate
        updates <- updates + 1L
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
    covariance <- tryCatch(solve(current$information), error = function(e) NULL)
    if (!is.null(covariance)) covariance <- to_raw %*% covariance %*% t(to_raw)
    se <- if (is.null(covariance)) NULL else stats::setNames(sqrt(diag(covariance)), coordinate_names)
    lr <- lr_note <- NULL
    if (identical(status, "score_converged") && current$admissible &&
        current$max_nuisance_decrement <= control$nuisance_tolerance) {
        expected_df <- length(initial_coordinates) * (length(summaries) - 1L)
        configural_fits <- .stored_cluster_lavaan_fits(cfg)
        configural_parameters <- sum(vapply(names(summaries), function(id) {
            length(lavaan::coef(configural_fits[[id]]))
        }, integer(1)))
        conditional_parameters <- sum(vapply(current$fits, function(fit) length(lavaan::coef(fit)), integer(1)))
        df <- configural_parameters - conditional_parameters - length(initial_coordinates)
        if (df != expected_df) stop("Scalar profile LR parameter counts do not match the supported equality-test degrees of freedom.", call. = FALSE)
        error_scale <- sum(vapply(summaries, function(z) z$moments$n - 1,
                                  numeric(1)))
        checked <- .profile_lr_test(current$chisq, configural_chisq, df,
                                   error_scale = error_scale)
        lr <- checked$test
        lr_note <- checked$note
    }
    diagnostics <- do.call(rbind, lapply(names(current$components), function(id) {
        component <- current$components[[id]]
        data.frame(cluster = id, chisq = component$chisq,
            nuisance_decrement = component$nuisance_decrement,
            admissible = component$admissible,
            discrepancy_error = component$discrepancy_error, row.names = NULL)
    }))
    list(coordinates = current$coordinates, se = se, covariance = covariance,
        score = drop(crossprod(to_center, current$score)),
        information = crossprod(to_center, current$information %*% to_center),
        summary = list(status = status, configural_chisq = configural_chisq,
            initial_chisq = trace$chisq[1], final_chisq = current$chisq,
            increase_over_configural = current$chisq - configural_chisq,
            score_decrement = current$decrement, accepted_updates = updates,
            evaluations = evaluations,
            elapsed_seconds = proc.time()[["elapsed"]] - started,
            max_nuisance_decrement = current$max_nuisance_decrement,
            admissible = current$admissible,
            interior = current$admissible &&
                all(vapply(current$fits, .profile_fit_interior, logical(1)))),
        trace = trace, failures = failures, cluster_diagnostics = diagnostics,
         fits = current$fits, lr = lr, lr_note = lr_note, state = current)
}
