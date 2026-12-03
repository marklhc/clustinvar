test_that("cluster_metric computes full-covariance loading-ratio MD", {
    skip_if_not_installed("lavaan")
    set.seed(91)
    d <- do.call(rbind, lapply(1:4, function(j) {
        f <- rnorm(180)
        data.frame(cluster = j, y1 = f + rnorm(180, sd = .5),
            y2 = .8 * f + rnorm(180, sd = .6),
            y3 = 1.1 * f + rnorm(180, sd = .5),
            y4 = .7 * f + rnorm(180, sd = .7))
    }))
    model <- 'f =~ y1 + y2 + y3 + y4\n y2 ~~ y3\n y3 ~~ y4'
    cfg <- cluster_fit(d, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "ML", likelihood = "wishart", std.lv = FALSE,
        se = "standard", information = "expected", store.vcov = TRUE,
        return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL)
    ans <- cluster_metric(cfg, marker = "y1", method = "md")
    expect_s3_class(ans, "cluster_metric")
    expect_equal(ans$md$df, 9)
    expect_true(all(is.finite(ans$common$md)))
    expect_equal(sum(ans$md$contributions), ans$md$Q)
    expect_gt(abs(ans$diagnostics$loading_summaries[[1]]$covariance[1, 2]), 0)

    # Independently reconstruct each loading-ratio summary from lavaan's
    # parameter table and covariance, retaining zero covariance for fixed marker.
    fits <- cluster_lavaan_fits(cfg)
    independent <- lapply(names(fits), function(id) {
        fit <- fits[[id]]
        pt <- lavaan::parTable(fit)
        lr <- which(pt$op == "=~")
        order <- match(c("y1", "y2", "y3", "y4"), pt$rhs[lr])
        lr <- lr[order]
        lambda <- pt$est[lr]
        cov_lambda <- matrix(0, 4, 4)
        free <- pt$free[lr]
        active <- which(free > 0)
        cov_lambda[active, active] <- lavaan::lavInspect(fit, "vcov")[free[active], free[active], drop = FALSE]
        jac <- cbind(-lambda[-1] / lambda[1]^2, diag(1 / lambda[1], 3))
        list(r = lambda[-1] / lambda[1], V = jac %*% cov_lambda %*% t(jac))
    })
    precision <- lapply(independent, function(z) solve(z$V))
    C <- solve(Reduce(`+`, precision))
    rhat <- drop(C %*% Reduce(`+`, Map(function(w, z) w %*% z$r, precision, independent)))
    q <- sum(vapply(seq_along(independent), function(j) {
        delta <- independent[[j]]$r - rhat
        drop(crossprod(delta, precision[[j]] %*% delta))
    }, numeric(1)))
    expect_equal(unname(ans$common$md), rhat, tolerance = 1e-10)
    expect_equal(unname(ans$common$md_se), sqrt(diag(C)), tolerance = 1e-10)
    expect_equal(ans$md$Q, q, tolerance = 1e-10)
    expect_equal(ans$md$p_value, pchisq(q, df = 9, lower.tail = FALSE), tolerance = 1e-12)
    expect_true(any(vapply(fits, function(fit) any(lavaan::parTable(fit)$op == "=~" & lavaan::parTable(fit)$free == 0), logical(1))))

    # A model with permuted loading syntax must align to the first fit's keys.
    reordered <- cfg
    reordered_fits <- fits
    id <- names(fits)[2]
    reordered_fits[[id]] <- lavaan::cfa(
        'f =~ y1 + y3 + y2 + y4\n y3 ~~ y2\n y4 ~~ y3', data = d[d$cluster == as.numeric(id), ],
        estimator = "ML", likelihood = "wishart", std.lv = FALSE,
        se = "standard", information = "expected", store.vcov = TRUE
    )
    attr(reordered, "lavaan_fits") <- reordered_fits
    expect_s3_class(cluster_metric(reordered, marker = "y1", method = "md"), "cluster_metric")
    subset_md <- cluster_metric(cfg, marker = "y1", method = "md", clusters = c(1, 3))
    expect_equal(subset_md$md$df, 3)
    expect_identical(subset_md$cluster, c("1", "3"))

    expect_error(cluster_metric(cfg[c(1, 1), ], marker = "y1", method = "md"), "unique")
    expect_error(cluster_metric(cfg, marker = "y1", method = "md", max_steps = Inf), "finite nonnegative integer")
    cfg_robust <- cluster_fit(d, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "MLR", likelihood = "wishart",
        se = "robust.huber.white", information = "observed", store.vcov = TRUE,
        return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL)
    robust_md <- cluster_metric(cfg_robust, marker = "y1", method = "md")
    expect_s3_class(robust_md, "cluster_metric")
    expect_true(is.finite(robust_md$md$Q))
    expect_identical(robust_md$diagnostics$covariance_mode, "robust")
    expect_error(
        cluster_metric(cfg_robust, marker = "y1", method = "profile"),
        "method = \"md\""
    )
    d$z <- rnorm(nrow(d))
    cfg_sem <- cluster_fit(d, cluster = "cluster", model = paste(model, "f ~ z", sep = "\n"),
        constraint = "none", warn = FALSE, estimator = "ML", likelihood = "wishart",
        se = "standard", information = "expected", store.vcov = TRUE,
        return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL)
    expect_error(cluster_metric(cfg_sem, marker = "y1", method = "md"), "Structural regressions")
    cfg_mean <- cluster_fit(d, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "ML", likelihood = "wishart",
        meanstructure = TRUE, se = "standard", information = "expected",
        store.vcov = TRUE, return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL)
    mean_profile <- cluster_metric(cfg_mean, marker = "y1", method = "profile",
                                   max_steps = 10, return_lavaan = TRUE)
    expect_identical(mean_profile$profile$status, "score_converged")
    expect_true(all(mean_profile$diagnostics$cluster_profile$discrepancy_error < 1e-5))
    mean_summaries <- mean_profile$diagnostics$loading_summaries
    for (id in names(mean_profile$lavaan_fits)) {
        fit <- mean_profile$lavaan_fits[[id]]
        implied_mean <- lavaan::lavInspect(fit, "implied")$mean[mean_summaries[[id]]$indicators]
        expect_equal(unname(implied_mean),
                     unname(mean_summaries[[id]]$moments$mean), tolerance = 1e-7)
    }
    mean_ratios <- mean_profile$common$final
    mean_test_ratios <- mean_ratios
    mean_test_ratios[1] <- mean_test_ratios[1] + .05
    mean_state <- clustinvar:::.metric_profile_once(
        mean_test_ratios, mean_summaries, mean_profile$lavaan_fits)
    expect_true(mean_state$ok)
    numeric_mean_score <- vapply(seq_along(mean_test_ratios), function(k) {
        step <- 1e-4
        plus <- minus <- mean_test_ratios
        plus[k] <- plus[k] + step
        minus[k] <- minus[k] - step
        plus_state <- clustinvar:::.metric_profile_once(plus, mean_summaries,
                                                         mean_profile$lavaan_fits)
        minus_state <- clustinvar:::.metric_profile_once(minus, mean_summaries,
                                                          mean_profile$lavaan_fits)
        expect_true(plus_state$ok && minus_state$ok)
        -(plus_state$chisq - minus_state$chisq) / (4 * step)
    }, numeric(1))
    expect_equal(unname(numeric_mean_score), unname(mean_state$score), tolerance = 1e-2)
    joint_metric_mean <- lavaan::cfa(model, data = d, group = "cluster",
        group.equal = "loadings", meanstructure = TRUE, estimator = "ML",
        likelihood = "wishart")
    expect_equal(mean_profile$profile$final_chisq,
        unname(lavaan::fitMeasures(joint_metric_mean, "chisq")), tolerance = 1e-3)
    md_only <- cluster_metric(cfg, marker = "y1", method = "profile", max_steps = 0,
                              return_lavaan = TRUE)
    expect_identical(md_only$profile$status, "finite_step")
    expect_equal(md_only$profile$accepted_updates, 0L)
    expect_length(md_only$lavaan_fits, 4L)
    expect_equal(nrow(md_only$diagnostics$cluster_profile), 4L)
    initial_convergence <- cluster_metric(cfg, marker = "y1", method = "profile",
        control = list(score_tolerance = 1e6))
    expect_identical(initial_convergence$profile$status, "score_converged")
    expect_equal(initial_convergence$profile$accepted_updates, 0L)
    nuisance_failure <- cluster_metric(cfg, marker = "y1", method = "profile",
        control = list(nuisance_tolerance = 1e-30))
    expect_identical(nuisance_failure$profile$status, "nuisance_not_converged")
    expect_null(nuisance_failure$profile$likelihood_ratio)
    # Check every covariance coordinate against independent finite differences.
    sm <- md_only$diagnostics$loading_summaries[[1]]
    fit <- md_only$lavaan_fits[[1]]
    r <- md_only$common$final
    comp <- clustinvar:::.metric_score_components(r, fit, sm$moments, sm$factor,
                                                    sm$indicators, sm$residual_pair_names)
    theta <- comp$theta
    pairs <- sm$residual_pair_names
    par <- c(r, comp$psi, diag(theta), vapply(pairs, function(pair) theta[pair[1], pair[2]], numeric(1)))
    covariance_model <- function(z) {
        p <- length(sm$indicators); q <- p - 1L
        a <- c(1, z[seq_len(q)])
        th <- diag(z[q + 1L + seq_len(p)])
        for (i in seq_along(pairs)) {
            ij <- match(pairs[[i]], sm$indicators)
            th[ij[1], ij[2]] <- th[ij[2], ij[1]] <- z[q + 1L + p + i]
        }
        z[q + 1L] * tcrossprod(a) + th
    }
    ll <- function(z, S) {
        sig <- covariance_model(z)
        -(sm$moments$n - 1) / 2 * (as.numeric(determinant(sig, logarithm = TRUE)$modulus) + sum(solve(sig) * S))
    }
    numeric_score <- vapply(seq_along(par), function(k) {
        h <- 1e-5; plus <- minus <- par
        plus[k] <- plus[k] + h; minus[k] <- minus[k] - h
        (ll(plus, sm$moments$covariance) - ll(minus, sm$moments$covariance)) / (2 * h)
    }, numeric(1))
    expect_lt(max(abs(numeric_score - comp$score)), 1e-4)
    numerical_info <- -stats::optimHess(par, function(z) ll(z, comp$sigma))
    expect_lt(max(abs(numerical_info - comp$information)) / max(abs(comp$information)), 1e-4)
    one_step <- cluster_metric(cfg, marker = "y1", method = "profile", max_steps = 1)
    expect_lte(one_step$profile$accepted_updates, 1L)
    expect_true(all(diff(one_step$trace$chisq) <= 1e-10))
    cfa <- lavaan::cfa
    cold_models <- warm_models <- character()
    profiled <- with_mocked_bindings(
        cluster_metric(cfg, marker = "y1", method = "profile", max_steps = 10,
                       return_lavaan = TRUE),
        cfa = function(...) {
            args <- list(...)
            if (is.null(args$start)) cold_models <<- c(cold_models, typeof(args$model))
            else warm_models <<- c(warm_models, typeof(args$model))
            do.call(cfa, args)
        },
        .package = "lavaan"
    )
    expect_identical(cold_models, rep("character", nrow(cfg)))
    expect_gt(length(warm_models), 0L)
    expect_true(all(warm_models == "list"))
    expect_identical(profiled$profile$status, "score_converged")
    expect_lt(profiled$profile$score_decrement, 1e-6)
    expect_true(all(diff(profiled$trace$chisq) <= 1e-10))
    expect_gt(profiled$profile$accepted_updates, 0L)
    syntax_only <- with_mocked_bindings(
        cluster_metric(cfg, marker = "y1", method = "profile", max_steps = 10,
                       return_lavaan = TRUE),
        .profile_partable_template = function(fit) NULL, .package = "clustinvar"
    )
    without_elapsed <- function(x) {
        x$trace$elapsed_seconds <- NULL
        x$profile$elapsed_seconds <- x$profile$total_elapsed_seconds <- NULL
        x$lavaan_fits <- NULL
        x
    }
    expect_equal(without_elapsed(profiled), without_elapsed(syntax_only), tolerance = 1e-10)
    template_args <- retry_args <- list()
    pending_retry <- FALSE
    retried <- with_mocked_bindings(
        cluster_metric(cfg, marker = "y1", method = "profile", max_steps = 10,
                       return_lavaan = TRUE),
        cfa = function(...) {
            args <- list(...)
            if (is.list(args$model)) {
                template_args[[length(template_args) + 1L]] <<- args
                pending_retry <<- TRUE
                stop("Injected reusable partable error")
            }
            if (pending_retry) {
                retry_args[[length(retry_args) + 1L]] <<- args
                pending_retry <<- FALSE
            }
            do.call(cfa, args)
        },
        .package = "lavaan"
    )
    expect_gt(length(retry_args), 0L)
    expect_identical(lapply(retry_args, function(x) x[names(x) != "model"]),
                     lapply(template_args, function(x) x[names(x) != "model"]))
    expect_true(all(vapply(retry_args, function(x) is.numeric(x$start), logical(1))))
    expect_equal(without_elapsed(retried), without_elapsed(syntax_only), tolerance = 1e-10)
    expect_identical(lapply(retried$lavaan_fits, function(x) x@call),
                     lapply(syntax_only$lavaan_fits, function(x) x@call))

    previous <- profiled$lavaan_fits[1L]
    failed <- with_mocked_bindings(
        .metric_profile_once(
            profiled$common$final, profiled$diagnostics$loading_summaries[names(previous)],
            previous_fits = previous, templates = lapply(previous, .profile_partable_template)
        ),
        cfa = function(model, ...) {
            if (is.list(model)) stop("Injected reusable partable error")
            stop("Injected syntax error")
        },
        .package = "lavaan"
    )
    expect_false(failed$ok)
    expect_identical(unname(failed$failures), list("Injected syntax error"))
    for (id in names(profiled$lavaan_fits)) {
        fit <- profiled$lavaan_fits[[id]]
        expect_identical(fit@call, syntax_only$lavaan_fits[[id]]@call)
        expect_equal(lavaan::parameterEstimates(fit),
                     lavaan::parameterEstimates(syntax_only$lavaan_fits[[id]]), tolerance = 1e-10)
        expect_equal(lavaan::fitMeasures(fit),
                     lavaan::fitMeasures(syntax_only$lavaan_fits[[id]]), tolerance = 1e-10)
    }
    fit <- profiled$lavaan_fits[[1L]]
    expect_type(fit@call$model, "character")
    expect_true(is.numeric(fit@call$start))
    expect_equal(lavaan::fitMeasures(eval(fit@call)), lavaan::fitMeasures(fit), tolerance = 1e-10)

    profile_objective <- function(ratios) {
        state <- clustinvar:::.metric_profile_once(
            ratios, profiled$diagnostics$loading_summaries,
            previous_fits = profiled$lavaan_fits)
        expect_true(state$ok)
        state$chisq
    }
    numeric_profile_score <- vapply(seq_along(profiled$common$final), function(k) {
        step <- 1e-4
        plus <- minus <- profiled$common$final
        plus[k] <- plus[k] + step
        minus[k] <- minus[k] - step
        (profile_objective(plus) - profile_objective(minus)) / (2 * step)
    }, numeric(1))
    expect_equal(numeric_profile_score, -2 * profiled$profile$score, tolerance = 1e-2)
    joint_metric <- lavaan::cfa(model, data = d, group = "cluster",
        group.equal = "loadings", estimator = "ML", likelihood = "wishart",
        std.lv = FALSE)
    expect_equal(profiled$profile$final_chisq,
        unname(lavaan::fitMeasures(joint_metric, "chisq")), tolerance = 1e-3)
    joint_pe <- lavaan::parameterEstimates(joint_metric)
    joint_load <- joint_pe[joint_pe$group == 1 & joint_pe$op == "=~", ]
    joint_ratios <- stats::setNames(joint_load$est / joint_load$est[joint_load$rhs == "y1"], joint_load$rhs)
    expect_lt(max(abs(profiled$common$final - joint_ratios[names(profiled$common$final)])), 1e-3)
    expect_error(cluster_metric(cfg, marker = "absent", method = "md"), "indicator")
})

test_that("profile scoring respects marker coordinates and validates model space", {
    set.seed(91)
    d <- do.call(rbind, lapply(1:3, function(j) {
        f <- rnorm(250)
        data.frame(cluster = j, y1 = f + rnorm(250, sd = .5),
                   y2 = .8 * f + rnorm(250, sd = .6),
                   y3 = 1.1 * f + rnorm(250, sd = .5),
                   y4 = .7 * f + rnorm(250, sd = .7))
    }))
    args <- list(x = d, cluster = "cluster", model = "f =~ y1+y2+y3+y4",
                 constraint = "none", estimator = "ML", likelihood = "wishart",
                 se = "standard", information = "expected", store.vcov = TRUE,
                 return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL, warn = FALSE)
    cfg <- do.call(cluster_fit, args)
    alternate <- cluster_metric(cfg, "y2", max_steps = 0, return_lavaan = TRUE)
    expect_identical(alternate$profile$status, "finite_step")
    expect_lt(alternate$profile$max_nuisance_decrement, 1e-6)
    r <- alternate$common$final
    f <- function(z) clustinvar:::.metric_profile_once(z, alternate$diagnostics$loading_summaries,
                                                         alternate$lavaan_fits)$chisq
    numerical <- vapply(seq_along(r), function(k) {
        p <- m <- r; p[k] <- p[k] + 1e-4; m[k] <- m[k] - 1e-4
        (f(p) - f(m)) / 2e-4
    }, numeric(1))
    expect_lt(max(abs(numerical + 2 * alternate$profile$score)), 0.01)
    p1 <- cluster_metric(cfg, "y1")
    p2 <- cluster_metric(cfg, "y2")
    expect_identical(p2$profile$status, "score_converged")
    expect_equal(p1$profile$final_chisq, p2$profile$final_chisq, tolerance = 1e-4)

    args$model <- "f =~ y1+y2+y3+y4\nf ~~ 0.1*y2"
    factor_indicator_cov <- do.call(cluster_fit, args)
    for (method in c("md", "profile")) {
        expect_error(cluster_metric(factor_indicator_cov, "y1", method = method),
                     "Unsupported covariance.*f ~~ y2")
    }
    args$x$z <- rnorm(nrow(args$x))
    args$model <- "f =~ y1+y2+y3+y4\nz ~~ z"
    extra_observed <- do.call(cluster_fit, args)
    for (method in c("md", "profile")) {
        expect_error(cluster_metric(extra_observed, "y1", method = method),
                     "observed variables must be exactly.*extra: z")
    }

    args$model <- "f =~ a*y1+b*y2+c*y3+d*y4"
    labelled <- do.call(cluster_fit, args)
    expect_s3_class(cluster_metric(labelled, "y2", method = "md"), "cluster_metric")

    args$meanstructure <- TRUE
    args$model <- "f =~ y1+y2+y3+y4\ny1 ~ a*1\ny2 ~ b*1"
    unique_intercept_labels <- do.call(cluster_fit, args)
    expect_s3_class(cluster_metric(unique_intercept_labels, "y1", method = "md"), "cluster_metric")
    args$model <- "f =~ y1+y2+y3+y4\ny1 ~ a*1\ny2 ~ a*1"
    for (simple in c(FALSE, TRUE)) {
        args$ceq.simple <- simple
        repeated_intercept_labels <- do.call(cluster_fit, args)
        for (method in c("md", "profile")) {
            expect_error(cluster_metric(repeated_intercept_labels, "y1", method = method),
                         "constraints")
        }
    }
    args$ceq.simple <- TRUE
    args$fit_function <- function(model, data, ...) {
        pt <- lavaan::lavaanify(model, meanstructure = TRUE, auto = TRUE,
                                model.type = "cfa", ceq.simple = TRUE)
        pt$label <- ""
        do.call(lavaan::cfa, c(list(model = pt, data = data), list(...)))
    }
    unlabelled_shared_free <- do.call(cluster_fit, args)
    encoded_pt <- lavaan::parTable(cluster_lavaan_fits(unlabelled_shared_free)[[1]])
    expect_false(any(encoded_pt$op == "=="))
    expect_false(any(nzchar(encoded_pt$label)))
    intercept_free <- encoded_pt$free[encoded_pt$op == "~1" & encoded_pt$lhs %in% c("y1", "y2")]
    expect_equal(intercept_free[1], intercept_free[2])
    expect_error(cluster_metric(unlabelled_shared_free, "y1", method = "md"), "constraints")
    expect_error(cluster_metric(unlabelled_shared_free, "y1", method = "profile"), "constraints")
    args$fit_function <- NULL
    args$ceq.simple <- NULL
    args$meanstructure <- NULL
    args$model <- "f =~ a*y1+a*y2+y3+y4"
    constrained <- do.call(cluster_fit, args)
    expect_error(cluster_metric(constrained, "y1", method = "md"), "constraints")
    args$model <- "f =~ 1*y1+y2+y3+y4"
    args$std.lv <- TRUE
    overidentified <- do.call(cluster_fit, args)
    expect_error(cluster_metric(overidentified, "y1", method = "md"), "identification")
    args$std.lv <- FALSE
    args$model <- "f =~ y1+y2+y3+y4\ny1 ~~ lower(0.1)*y1"
    bounded <- do.call(cluster_fit, args)
    expect_error(cluster_metric(bounded, "y1", method = "md"), "bounds")
    args$model <- "f =~ y1+y2+y3+y4"
    args$bounds <- "pos.var"
    bounded_options <- do.call(cluster_fit, args)
    expect_error(cluster_metric(bounded_options, "y1", method = "md"), "bounds")
    args$bounds <- NULL
    # A retained weighted lavaan input from outside cluster_fit() must
    # still be rejected by the metric estimator itself.
    weighted <- cfg
    fits <- cluster_lavaan_fits(weighted)
    d <- args$x[args$x$cluster == weighted$cluster[1L], ]
    d$w <- seq_len(nrow(d)) + nrow(d)
    fits[[as.character(weighted$cluster[1L])]] <- lavaan::cfa(
        args$model, d, sampling.weights = "w", test = "standard", se = "standard",
        information = "expected", likelihood = "wishart"
    )
    attr(weighted, "lavaan_fits") <- fits
    for (method in c("md", "profile")) {
        expect_error(cluster_metric(weighted, "y1", method = method), "weights")
    }
    args$fit_function <- lavaan::efa
    args$fit_function_args <- list(nfactors = 1L, rotation = "none")
    args$model <- NULL
    efa <- do.call(cluster_fit, args)
    expect_error(cluster_metric(efa, "y1", method = "md"), "EFA")
})
