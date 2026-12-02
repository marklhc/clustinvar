test_that("alternate MD start rescues the original y1 profile without changing MD", {
    cfg <- metric_sim2_cfg(metric_sim2_data(823100009))
    original <- cluster_metric(cfg, "y1", max_steps = 20)
    expect_identical(original$profile$status, "initial_inadmissible")
    expect_length(original$profile$attempts, 1)
    expect_null(original$profile$likelihood_ratio)
    z <- cluster_metric(cfg, "y1", max_steps = 20, control = metric_sim2_retries,
                        return_lavaan = TRUE)
    expect_identical(z$cluster, as.character(1:50))
    expect_identical(z$common$md, original$common$md)
    expect_identical(z$md, original$md)
    expect_lt(abs(z$md$Q - 241.2303), 0.001)
    expect_identical(vapply(z$profile$attempts, `[[`, "", "marker"), c("y1", "y2"))
    alt <- cluster_metric(cfg, "y2", method = "md")$common$md
    alt <- c(y2 = 1, alt)
    expect_equal(z$profile$attempts[[2]]$starting_ratios, alt[paste0("y", 2:6)] / alt[["y1"]])
    expect_identical(z$profile$selected_attempt, 2L)
    expect_gt(z$profile$attempts[[2]]$accepted_updates, 0)
    expect_identical(z$profile$attempts[[2]]$final_chisq, z$profile$final_chisq)
    expect_equal(z$profile$likelihood_ratio$df, 245)
    expect_lt(abs(z$profile$likelihood_ratio$statistic - 246.7047), 0.001)
    expect_null(z$profile$likelihood_ratio_unrestricted)
    expect_output(print(z), "Profile LR")
    for (fit in z$lavaan_fits) {
        pt <- lavaan::parTable(fit)
        row <- which(pt$op == "=~" & pt$rhs == "y1")
        expect_equal(c(pt$est[row], pt$free[row]), c(1, 0))
    }
})

test_that("unrestricted profiles can start and finish with nonpositive variances", {
    cfg <- metric_sim2_cfg(metric_sim2_data(823100232))
    strict <- cluster_metric(cfg, "y1", max_steps = 20, control = metric_sim2_retries)
    expect_null(strict$profile$likelihood_ratio)
    expect_length(strict$profile$attempts, 6)
    z <- cluster_metric(cfg, "y1", max_steps = 20, control = metric_sim2_retries,
                        admissibility = "allow")
    expect_false(z$trace$admissible[1])
    expect_identical(z$profile$status, "score_converged")
    expect_null(z$profile$likelihood_ratio)
    lr <- z$profile$likelihood_ratio_unrestricted
    expect_lt(abs(lr$statistic - 258.3494), 0.001)
    expect_equal(lr$df, 245)
    expect_identical(lr$affected_clusters$conditional, "18")
    expect_identical(lr$variance_issues$parameter, "y1 ~~ y1")
    expect_identical(lr$variance_issues$endpoint, "conditional")
    expect_lt(abs(lr$variance_issues$estimate + .02257), 1e-5)
    expect_null(lr$p_value)
    expect_output(print(z), "nominal sensitivity p")
})

test_that("a matched subset and an unscreened analysis keep their own denominator", {
    cfg <- metric_sim2_cfg(metric_sim2_data(823100002))
    ids <- cfg$cluster[cfg$admissible]
    expect_length(ids, 49)
    strict <- cluster_metric(cfg, "y1", clusters = ids, max_steps = 20,
                             control = metric_sim2_retries)
    subset <- cluster_metric(cfg, "y1", clusters = ids, admissibility = "allow",
                             max_steps = 20, control = metric_sim2_retries)
    expect_identical(strict$cluster, as.character(ids))
    expect_identical(subset$cluster, strict$cluster)
    expect_identical(subset$profile$configural_chisq, strict$profile$configural_chisq)
    lr <- subset$profile$likelihood_ratio_unrestricted
    expect_lt(abs(lr$statistic - 227.6572), 0.001)
    expect_equal(lr$df, 240)
    full <- cluster_metric(cfg, "y1", clusters = 1:50, admissibility = "allow",
                           max_steps = 20, control = metric_sim2_retries)
    expect_identical(full$cluster, as.character(1:50))
    lr <- full$profile$likelihood_ratio_unrestricted
    expect_equal(lr$df, 245)
    expect_equal(full$profile$configural_chisq, sum(cfg$chisq))
    expect_identical(lr$affected_clusters$configural, as.character(setdiff(1:50, ids)))
    expect_true("configural" %in% lr$variance_issues$endpoint)
    expect_identical(full$md$status, "unavailable")
    expect_null(full$md$Q)
    expect_null(full$common$md)
    expect_identical(full$profile$attempts[[1]]$source, "median")
})

test_that("missing MD covariance does not prevent a valid profile in either policy", {
    cfg <- metric_sim2_cfg(metric_sim2_data(823100009, J = 8L, T = 60L), se = "none")
    expect_error(cluster_metric(cfg, "y1", method = "md"), 'se = "standard"')
    expect_error(cluster_scalar(cfg, "y1"), 'se = "standard"')
    for (policy in c("require", "allow")) {
        z <- cluster_metric(cfg, "y1", admissibility = policy)
        expect_identical(z$md$status, "unavailable")
        expect_identical(z$profile$status, "score_converged")
        expect_equal(z$profile$configural_chisq, sum(cfg$chisq))
    }
})

test_that("neither policy accepts nonconverged or indefinite likelihood endpoints", {
    cfg <- metric_sim2_cfg(metric_sim2_data(823100009, J = 4L, T = 60L))
    bad_fit <- function(fit, issue) {
        if (issue == "convergence") fit@optim$converged <- FALSE
        else fit@implied$cov[[1]][1, 1] <- -1
        fit
    }
    for (issue in c("convergence", "covariance")) {
        reason <- if (issue == "convergence") "converged" else "positive definite"
        bad <- cfg
        fits <- cluster_lavaan_fits(bad)
        fits[[1]] <- bad_fit(fits[[1]], issue)
        attr(bad, "lavaan_fits") <- fits
        for (policy in c("require", "allow")) {
            expect_error(cluster_metric(bad, "y1", admissibility = policy), paste0(reason, "|admissible"))
        }
        local({
            cfa <- lavaan::cfa
            local_mocked_bindings(cfa = function(...) bad_fit(cfa(...), issue),
                                  .package = "lavaan")
            for (policy in c("require", "allow")) {
                z <- cluster_metric(cfg, "y1", admissibility = policy)
                expect_identical(z$profile$status, "initial_profile_failed")
                expect_match(z$profile$attempts[[1]]$failures[[1]], paste0("converg|", reason))
                expect_null(z$profile$likelihood_ratio)
                expect_null(z$profile$likelihood_ratio_unrestricted)
            }
        })
    }
})

test_that("both metric policies require an independently stationary configural fit", {
    dat <- metric_sim2_data(823100009, J = 4L, T = 60L)
    cfg <- metric_sim2_cfg(dat, se = "none")
    original <- cluster_metric(cfg, "y1")
    expect_lt(abs(original$profile$likelihood_ratio$statistic - 7.4878), 0.001)
    expect_identical(original$md$status, "unavailable")

    forced <- lavaan::cfa(metric_sim2_model, dat[dat$id == 1, ],
        likelihood = "wishart", se = "none", warn = FALSE,
        control = list(iter.max = 5L), optim.force.converged = TRUE)
    # This also reports convergence, but without forcing it. NLMINB0 does not
    # store a gradient; its loose objective tolerance stops well off optimum.
    loose <- lavaan::cfa(metric_sim2_model, dat[dat$id == 1, ],
        likelihood = "wishart", se = "none", warn = FALSE, optim.method = "nlminb0",
        control = list(rel.tol = 1e-3), optim.dx.tol = 0.01)
    loose_opts <- lavaan::lavInspect(loose, "options")
    expect_false(loose_opts$optim.force.converged)
    expect_length(lavaan::lavInspect(loose, "optim")$dx, 0L)
    expect_lt(max(abs(lavaan::lavInspect(loose, "optim.gradient"))), loose_opts$optim.dx.tol)
    for (kind in c("forced", "loose")) {
        fit <- if (kind == "forced") forced else loose
        expect_true(lavaan::lavInspect(fit, "converged"))
        expect_true(lavaan::lavInspect(fit, "post.check"))
        expect_gt(max(abs(lavaan::lavInspect(fit, "optim.gradient"))), 1e-3)
        bad <- cfg
        fits <- cluster_lavaan_fits(bad)
        fits[["1"]] <- fit
        attr(bad, "lavaan_fits") <- fits
        reason <- if (kind == "forced") "convergence was forced" else "no verified near-zero optimizer gradient"
        for (policy in c("require", "allow")) {
            expect_error(cluster_metric(bad, "y1", admissibility = policy),
                         paste0("Configural cluster '1': ", reason))
        }
    }
})

test_that("successful defaults are unchanged and agree with small joint benchmarks", {
    for (seed in c(823100009, 823100232)) {
        dat <- metric_sim2_data(seed, J = 8L, T = 60L)
        cfg <- metric_sim2_cfg(dat)
        before <- cluster_metric(cfg, "y1")
        after <- cluster_metric(cfg, "y1", control = metric_sim2_retries)
        expect_identical(before$profile$likelihood_ratio, after$profile$likelihood_ratio)
        expect_identical(before$common, after$common)
        expect_length(after$profile$attempts, 1)
        joint_cfg <- lavaan::cfa(metric_sim2_model, dat, group = "id",
                                likelihood = "wishart", se = "none")
        joint_metric <- lavaan::cfa(metric_sim2_model, dat, group = "id",
            group.equal = "loadings", likelihood = "wishart", se = "none")
        expect_true(lavaan::lavInspect(joint_cfg, "converged"))
        expect_true(lavaan::lavInspect(joint_metric, "converged"))
        delta <- lavaan::fitMeasures(joint_metric, c("chisq", "df")) -
            lavaan::fitMeasures(joint_cfg, c("chisq", "df"))
        lr <- after$profile$likelihood_ratio
        expect_equal(lr$df, unname(delta["df"]))
        expect_lt(abs(lr$statistic - delta["chisq"]), .001)
    }
    expect_error(cluster_metric(cfg, "y1", method = "md", control = metric_sim2_retries), "Unknown profile control")
    expect_error(cluster_metric(cfg, "y1", method = "md", admissibility = "allow"), "only with")
    expect_error(cluster_scalar(cfg, "y1", control = metric_sim2_retries), "Unknown profile control")
})

test_that("failed line searches trigger retries and a weak renormalization is logged", {
    cfg <- metric_sim2_cfg(metric_sim2_data(823100009, J = 8L, T = 60L))
    profile_once <- .metric_profile_once
    md <- .metric_md
    starts <- 0L
    local_mocked_bindings(
        .metric_profile_once = function(ratios, summaries, previous_fits = NULL, ...) {
            if (is.null(previous_fits)) starts <<- starts + 1L
            else if (starts == 1L) return(list(ok = FALSE, failures = list("Forced trial failure")))
            profile_once(ratios, summaries, previous_fits, ...)
        },
        .metric_md = function(summaries, ...) {
            out <- md(summaries, ...)
            if (!"y2" %in% names(out$ratios)) out$ratios["y1"] <- 0
            out
        }
    )
    z <- cluster_metric(cfg, "y1", control = list(retry_markers = c("y2", "y3")))
    expect_identical(vapply(z$profile$attempts, `[[`, "", "status"),
                     c("line_search_failed", "skipped_start", "score_converged"))
    expect_match(z$profile$attempts[[2]]$note, "numerically weak")
    expect_identical(z$profile$selected_attempt, 3L)
    expect_false(is.null(z$profile$likelihood_ratio))
})
