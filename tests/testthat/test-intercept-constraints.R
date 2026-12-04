test_reference_mean_model <- function(ref, factor, level = NULL,
                                      latent_mean = "NA") {
    pt <- lavaan::partable(ref)
    loads <- pt$op == "=~" & pt$lhs == factor
    means <- pt$op == "~1" & pt$lhs %in% pt$rhs[loads]
    if (!is.null(level)) {
        loads <- loads & pt$level == 1L
        means <- means & pt$level == level
    }
    paste(c(
        paste(factor, "=~",
              paste(sprintf("%.16g*%s", pt$est[loads], pt$rhs[loads]),
                    collapse = " + ")),
        sprintf("%s ~ %.16g*1", pt$lhs[means], pt$est[means]),
        paste0(factor, " ~ ", latent_mean, "*1")
    ), collapse = "\n")
}

test_that("single-level scalar constraints agree with direct lavaan fits", {
    dat <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    ref <- lavaan::cfa(model, data = dat, meanstructure = TRUE)
    opts <- list(x = dat, cluster = "school", swain_correction = FALSE,
                 return_lavaan = TRUE)
    scalar <- do.call(cluster_fit, c(opts, list(model = ref, constraint = "intercepts")))
    equal_means <- do.call(cluster_fit, c(opts, list(
        model = model, meanstructure = TRUE, constraint = "lv.means"
    )))

    for (i in seq_len(nrow(scalar))) {
        local <- dat[dat$school == scalar$cluster[i], ]
        for (equal in c(FALSE, TRUE)) {
            result <- if (equal) equal_means else scalar
            local_fit <- cluster_lavaan_fits(result)[[i]]
            direct <- lavaan::cfa(
                test_reference_mean_model(ref, "f", latent_mean = if (equal) "0" else "NA"),
                data = local, likelihood = "wishart"
            )
            pt <- lavaan::partable(local_fit)
            ipt <- pt[pt$op == "~1", ]
            expect_true(all(ipt$free[ipt$lhs != "f"] == 0L))
            expect_identical(ipt$free[ipt$lhs == "f"] > 0L, !equal)
            expect_equal(lavaan::fitMeasures(local_fit, c("chisq", "df")),
                         lavaan::fitMeasures(direct, c("chisq", "df")), tolerance = 1e-7)
            expect_equal(lavaan::lavInspect(local_fit, "est")$nu,
                         lavaan::lavInspect(direct, "est")$nu)
            expect_equal(lavaan::lavInspect(local_fit, "est")$alpha,
                         lavaan::lavInspect(direct, "est")$alpha, tolerance = 1e-6)
        }
    }
    expect_equal(equal_means$df, scalar$df + 1)
    for (result in list(scalar, equal_means)) {
        expect_identical(attr(result, "n_constrained"), 7L)
        pooled <- pool_cluster_chisq(result, use_swain = FALSE)
        expect_equal(pooled$df, sum(result$df) - 7L)
    }
})

test_that("multilevel scalar constraints take means from the between level", {
    dat <- lavaan::Demo.twolevel
    model <- "level: 1
      fw =~ y1 + y2 + y3
    level: 2
      fb =~ y1 + y2 + y3
      fb ~ 0.5*1"
    opts <- list(model = model, data = dat, cluster = "cluster")
    ref <- test_fixture("intercept-reference", opts, function() do.call(lavaan::cfa, opts))
    # Reuse the multilevel reference without fitting every demo cluster.
    rows <- dat$cluster %in% c(12, 13)
    scalar <- cluster_fit(dat[rows, ], "cluster", model = ref,
                          constraint = "intercepts", return_lavaan = TRUE,
                          swain_correction = FALSE)
    equal_means <- cluster_fit(dat[rows, ], "cluster", model = ref,
                               constraint = "lv.means", return_lavaan = TRUE,
                               swain_correction = FALSE)
    expect_identical(attr(scalar, "n_constrained"), 5L)
    expect_identical(attr(equal_means, "n_constrained"), 5L)
    expect_equal(equal_means$df, scalar$df + 1)

    pt <- lavaan::partable(ref)
    observed <- pt$op == "~1" & pt$lhs %in% c("y1", "y2", "y3")
    expect_true(all(pt$est[observed & pt$level == 1L] == 0))
    expect_true(all(abs(pt$est[observed & pt$level == 2L]) > 0.01))

    for (i in seq_len(nrow(scalar))) {
        direct <- lavaan::cfa(test_reference_mean_model(ref, "fw", level = 2L),
                              data = dat[dat$cluster == scalar$cluster[i], ],
                              likelihood = "wishart")
        local <- cluster_lavaan_fits(scalar)[[i]]
        local_pt <- lavaan::partable(local)
        expect_true(all(local_pt$free[local_pt$op == "~1" & local_pt$lhs != "fw"] == 0L))
        expect_true(local_pt$free[local_pt$op == "~1" & local_pt$lhs == "fw"] > 0L)
        expect_equal(lavaan::lavInspect(local, "est")$nu,
                     lavaan::lavInspect(direct, "est")$nu)
        expect_equal(lavaan::fitMeasures(local, c("chisq", "df")),
                     lavaan::fitMeasures(direct, c("chisq", "df")), tolerance = 1e-7)
        fixed <- lavaan::partable(cluster_lavaan_fits(equal_means)[[i]])
        expect_equal(fixed$ustart[fixed$op == "~1" & fixed$lhs == "fw"], 0.5)
    }
})

test_that("counts include free latent means and count simple ties once", {
    dat <- lavaan::HolzingerSwineford1939
    ref <- lavaan::cfa(
        "f =~ x1 + x2 + x3 + x4
        x1 ~ same*1
        x2 ~ same*1
        f ~ NA*1",
        data = dat, meanstructure = TRUE, ceq.simple = TRUE
    )
    for (level in c("intercepts", "lv.means")) {
        result <- cluster_fit(dat, "school", model = ref, constraint = level,
                              swain_correction = FALSE, return_lavaan = TRUE)
        count <- if (level == "intercepts") 6L else 7L
        expect_identical(attr(result, "n_constrained"), count)
        pooled <- pool_cluster_chisq(result, use_swain = FALSE)
        expect_equal(pooled$df, sum(result$df) - count)
        local <- lavaan::partable(cluster_lavaan_fits(result)[[1L]])
        latent <- local$op == "~1" & local$lhs == "f"
        expect_identical(local$free[latent] > 0L, level == "intercepts")
        if (level == "lv.means") {
            expect_equal(local$est[latent], unname(lavaan::coef(ref)["f~1"]))
        }
    }
})

test_that("scalar constraints require freely estimated observed reference intercepts", {
    dat <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3"
    absent <- lavaan::cfa(model, data = dat)
    fixed <- lavaan::cfa(paste(model, "x1 ~ 0*1", sep = "\n"), data = dat)
    for (ref in list(absent, fixed)) {
        for (level in c("intercepts", "lv.means")) {
            expect_error(cluster_fit(dat, "school", model = ref, constraint = level),
                         "mean structure and freely estimated observed intercepts")
        }
    }
    ml <- lavaan::cfa("level: 1
      fw =~ y1 + y2 + y3
    level: 2
      fb =~ y1 + y2 + y3
      y1 ~ 0*1", lavaan::Demo.twolevel, cluster = "cluster")
    expect_error(cluster_fit(ml, constraint = "intercepts"),
                 "freely estimated between-level observed intercepts")
})

test_that("a missing reference latent mean defaults to zero", {
    ref <- lavaan::cfa("f =~ x1 + x2 + x3", data = lavaan::HolzingerSwineford1939,
                       meanstructure = TRUE)
    # Simulate a reference parameter table without its automatic latent mean.
    old <- ref@ParTable
    drop <- old$lhs == "f" & old$op == "~1"
    ref@ParTable <- lapply(old, function(col) col[!drop])
    for (level in c("intercepts", "lv.means")) {
        out <- .prepare_cluster_partable(ref, level, c("x1", "x2", "x3"), "f")
        latent <- out$pta[out$pta$lhs == "f" & out$pta$op == "~1", ]
        local <- level == "intercepts"
        expect_identical(latent$free > 0L, local)
        expect_identical(latent$ustart, if (local) NA_real_ else 0)
        expect_identical(out$n_constrained, 5L)
    }
})

test_that("scalar constraints require reference-based CFA or SEM input", {
    dat <- lavaan::HolzingerSwineford1939
    for (level in c("intercepts", "lv.means")) {
        expect_error(cluster_fit(dat, "school", fit_function = lavaan::efa,
                                 constraint = level), "not supported for non-CFA/SEM")
        expect_error(cluster_fit(model = "f =~ x1 + x2 + x3",
                                 sample.cov = stats::cov(dat[c("x1", "x2", "x3")]),
                                 sample.nobs = nrow(dat), constraint = level),
                     "Covariance-moment input currently supports only")
    }
})
