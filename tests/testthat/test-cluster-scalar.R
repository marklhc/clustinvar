test_that("cluster_scalar profiles common loadings and intercept contrasts", {
    set.seed(20261116)
    loading <- c(1, .8, 1.2, .7)
    intercept <- c(0, .4, -.3, .2)
    dat <- do.call(rbind, lapply(1:3, function(j) {
        n <- c(120, 180, 240)[j]
        eta <- rnorm(n, c(-.8, .3, 1.2)[j], c(.9, 1.1, .8)[j])
        y <- outer(eta, loading) + matrix(rnorm(n * 4, sd = .7), n, 4)
        y <- sweep(y, 2, intercept, "+")
        if (j == 3) y[, 2] <- y[, 2] + .25
        colnames(y) <- paste0("y", 1:4)
        data.frame(cluster = j, y)
    }))
    cfg <- cluster_fit(dat, cluster = "cluster", model = "f =~ y1+y2+y3+y4",
        constraint = "none", estimator = "ML", likelihood = "wishart",
        meanstructure = TRUE, se = "standard", information = "expected",
        store.vcov = TRUE, return_lavaan = TRUE,
        swain_correction = FALSE, adjust = NULL, warn = FALSE)

    md <- cluster_scalar(cfg, marker = "y1", method = "md")
    expect_s3_class(md, "cluster_scalar")
    expect_equal(md$md$df, 12)
    expect_equal(length(md$common$md), 6)
    expect_true(all(is.finite(md$common$md)))
    expect_equal(sum(md$md$contributions), md$md$Q)
    selected_md <- cluster_scalar(cfg, marker = "y1", method = "md",
                                  clusters = c(1, 3))
    expect_identical(names(selected_md$provenance), selected_md$cluster)
    expect_length(selected_md$provenance, length(selected_md$cluster))

    profiled <- cluster_scalar(cfg, marker = "y1", method = "profile",
                               max_steps = 10, return_lavaan = TRUE)
    expect_identical(profiled$profile$status, "score_converged")
    expect_true(all(diff(profiled$trace$chisq) <= 1e-10))
    expect_lt(profiled$profile$score_decrement, 1e-6)
    expect_equal(profiled$profile$likelihood_ratio$df, 12)
    expect_length(profiled$lavaan_fits, 3)
    test_coordinates <- profiled$common$md
    test_coordinates[1] <- test_coordinates[1] + .05
    scalar_state <- clustinvar:::.scalar_profile_once(
        test_coordinates, profiled$diagnostics$loading_summaries,
        previous_fits = profiled$lavaan_fits)
    expect_true(scalar_state$ok)
    expect_gt(max(abs(scalar_state$score)), 1)
    numeric_score <- vapply(seq_along(test_coordinates), function(k) {
        step <- 1e-4
        plus <- minus <- test_coordinates
        plus[k] <- plus[k] + step
        minus[k] <- minus[k] - step
        plus_state <- clustinvar:::.scalar_profile_once(
            plus, profiled$diagnostics$loading_summaries, profiled$lavaan_fits)
        minus_state <- clustinvar:::.scalar_profile_once(
            minus, profiled$diagnostics$loading_summaries, profiled$lavaan_fits)
        expect_true(plus_state$ok && minus_state$ok)
        -(plus_state$chisq - minus_state$chisq) / (4 * step)
    }, numeric(1))
    expect_equal(unname(numeric_score), unname(scalar_state$score), tolerance = 1e-2)

    joint <- lavaan::cfa("f =~ y1+y2+y3+y4", data = dat, group = "cluster",
        group.equal = c("loadings", "intercepts"), meanstructure = TRUE,
        likelihood = "wishart")
    expect_equal(profiled$profile$final_chisq,
        unname(lavaan::fitMeasures(joint, "chisq")), tolerance = 2e-4)
    pe <- lavaan::parameterEstimates(joint)
    joint_loadings <- subset(pe, group == 1 & op == "=~")
    joint_loading <- stats::setNames(joint_loadings$est, joint_loadings$rhs)
    joint_intercepts <- subset(pe, group == 1 & op == "~1" & lhs != "f")
    joint_intercept <- stats::setNames(joint_intercepts$est, joint_intercepts$lhs)
    vars <- c("y1", "y2", "y3", "y4")
    joint_coordinates <- c(joint_loading[vars[-1]] / joint_loading["y1"],
        joint_intercept[vars[-1]] - joint_loading[vars[-1]] /
            joint_loading["y1"] * joint_intercept["y1"])
    expect_equal(unname(profiled$common$final), unname(joint_coordinates), tolerance = 2e-4)
    alternate <- cluster_scalar(cfg, marker = "y2", method = "profile", max_steps = 10)
    expect_identical(alternate$profile$status, "score_converged")
    expect_equal(alternate$profile$final_chisq, profiled$profile$final_chisq, tolerance = 2e-4)
    expect_identical(rownames(alternate$diagnostics$loading_summaries[[1]]$moments$covariance),
                     alternate$indicators)
    expect_identical(names(alternate$diagnostics$loading_summaries[[1]]$moments$mean),
                     alternate$indicators)
    expect_error(cluster_scalar(cfg, "y1", clusters = 1, method = "md"),
                 "At least two selected clusters")

    cfg_cov <- cluster_fit(dat, cluster = "cluster",
        model = "f =~ y1+y2+y3+y4\ny2 ~~ y3", constraint = "none",
        estimator = "ML", likelihood = "wishart", meanstructure = TRUE,
        se = "standard", information = "expected", store.vcov = TRUE,
        return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL,
        warn = FALSE)
    covariance_profile <- cluster_scalar(cfg_cov, "y1", max_steps = 8)
    expect_identical(covariance_profile$profile$status, "score_converged")
})

test_that("cluster_scalar requires observed intercepts and a mean structure", {
    set.seed(8)
    dat <- do.call(rbind, lapply(1:3, function(j) {
        f <- rnorm(120)
        data.frame(cluster = j, y1 = f + rnorm(120),
                   y2 = .8 * f + rnorm(120), y3 = 1.2 * f + rnorm(120))
    }))
    cfg <- cluster_fit(dat, cluster = "cluster", model = "f =~ y1+y2+y3",
        constraint = "none", estimator = "ML", likelihood = "wishart",
        se = "standard", information = "expected", store.vcov = TRUE,
        return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL,
        warn = FALSE)
    expect_error(cluster_scalar(cfg, "y1", method = "md"), "mean structure")
})
