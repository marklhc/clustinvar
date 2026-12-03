test_that("Swain adds corrected columns without changing the base statistics", {
    corrected <- test_demo_fit()
    plain <- test_demo_fit(swain_correction = FALSE)
    base <- c("chisq", "df", "pvalue", "rmsea")
    expect_true(all(base %in% names(plain)))
    expect_equal(corrected[base], plain[base], ignore_attr = TRUE,
                 tolerance = 1e-10)
    expect_true(all(c("chisq.swain", "pvalue.swain", "rmsea.swain",
                      "c.swain") %in% names(corrected)))
    expect_false("df.swain" %in% names(corrected))
    expect_false(any(grepl("\\.swain$", names(plain))))
})

test_that("Swain-corrected statistics use the base chi-square and df", {
    result <- test_demo_fit(swain_correction = TRUE, adjust = "BH")
    expect_true(any(is.finite(result$chisq.swain)))
    expect_equal(result$chisq.swain, result$chisq * result$c.swain,
                 tolerance = 1e-10)
    valid <- !is.na(result$c.swain) & result$df > 0
    expect_equal(result$pvalue.swain[valid],
                 pchisq(result$chisq.swain[valid], result$df[valid], lower.tail = FALSE),
                 tolerance = 1e-10)
    expect_true(all(c("pvalue.adj", "pvalue.swain.adj") %in% names(result)))
})

test_that("Pooling works with both base and .swain columns present", {
    result <- test_demo_fit()
    for (use_swain in c(TRUE, FALSE)) {
        col <- if (use_swain) "chisq.swain" else "chisq"
        pooled <- pool_cluster_chisq(result, use_swain = use_swain)
        expect_identical(attr(pooled, "chisq_col"), col)
        expect_equal(pooled$n_clusters, sum(!is.na(result[[col]])))
        expect_equal(pooled[[col]], sum(result[[col]], na.rm = TRUE), tolerance = 1e-10)
    }
})

test_that("a joint mean restriction withholds raw and scaled Swain corrections", {
    d <- lavaan::HolzingerSwineford1939
    d$school <- rep(1:3, length.out = nrow(d))
    model <- "f =~ x1 + x2 + x3 + x4 + x5"
    fixed_mean <- paste(model, "x1 ~ 0*1", sep = "\n")
    measures <- c("chisq", "df", "pvalue", "rmsea")
    for (opts in list(list(estimator = "ML"),
                      list(estimator = "MLR", likelihood = "normal"),
                      list(estimator = "MLMVS", likelihood = "normal"),
                      list(missing = "ml", likelihood = "normal"))) {
        scaled <- isTRUE(opts$estimator %in% c("MLR", "MLMVS"))
        base <- if (scaled) c(measures, "chisq.scaled", "df.scaled", "pvalue.scaled") else measures
        args <- c(list(x = d, cluster = "school", model = fixed_mean,
                       meanstructure = TRUE, warn = FALSE, fit_measures = base), opts)
        if (identical(opts$missing, "ml")) args$x$x2[1L] <- NA_real_
        joint <- do.call(cluster_fit, args)
        raw <- do.call(cluster_fit, c(args, list(swain_correction = FALSE)))
        expect_equal(joint$df, rep(6, 3))
        expect_true(all(joint$admissible))
        expect_true(all(is.finite(joint$chisq)))
        expect_true(all(grepl("restrictions on the observed means", joint$note)))
        corrected <- grep("\\.swain$", names(joint), value = TRUE)
        expect_true(all(c("c.swain", "chisq.swain", "pvalue.swain", "rmsea.swain") %in% corrected))
        expect_true(all(is.na(as.matrix(joint[corrected]))))
        if (scaled) {
            expect_true(all(c("chisq.scaled.swain", "pvalue.scaled.swain") %in% corrected))
            expect_true(all(is.finite(joint$chisq.scaled)))
        }
        expect_equal(as.matrix(joint[base]), as.matrix(raw[base]))
        expect_error(pool_cluster_chisq(joint, chisq_col = "chisq"), "use_swain = FALSE")

        args$model <- model
        saturated_means <- do.call(cluster_fit, args)
        expect_equal(saturated_means$df, rep(5, 3))
        expect_true(all(is.finite(saturated_means$chisq.swain)))
        if (scaled) {
            expect_true(all(is.finite(saturated_means$chisq.scaled.swain)))
        }
    }
})

test_that("Swain eligibility distinguishes mean restrictions from identification", {
    d <- lavaan::HolzingerSwineford1939
    d$id <- rep(1:3, length.out = nrow(d))
    model <- "f =~ x1 + x2 + x3 + x4 + x5"
    fixed_mean <- paste(model, "x1 ~ 0*1", sep = "\n")
    fit <- function(..., model_input = model) {
        cluster_fit(d, "id", model_input, meanstructure = TRUE, warn = FALSE, ...)
    }
    tied_cov <- fit(model_input = paste(model, "x1 ~~ v*x1\nx2 ~~ v*x2", sep = "\n"),
                    return_lavaan = TRUE)
    eq <- lavaan::lavInspect(cluster_lavaan_fits(tied_cov)[[1L]], "constraints")$ceq.jac
    expect_equal(nrow(eq), 1L)
    expect_gt(ncol(eq), nrow(eq))
    tied_mean <- fit(model_input = paste(model, "x1 ~ u*1\nx2 ~ u*1", sep = "\n"))
    free_latent_mean <- fit(model_input = paste(fixed_mean, "f ~ NA*1", sep = "\n"))
    expect_equal(tied_cov$df, tied_mean$df)
    expect_true(all(is.finite(tied_cov$c.swain)))
    expect_true(all(is.na(tied_mean$c.swain)))
    expect_true(all(grepl("restrictions on the observed means", tied_mean$note)))
    expect_equal(free_latent_mean$df, rep(5, 3))
    expect_true(all(is.finite(free_latent_mean$c.swain)))

    full <- fit(constraint = "all")
    full_fixed_mean <- fit(constraint = "all", model_input = fixed_mean)
    expect_equal(full$df, rep(15, 3))
    expect_equal(full_fixed_mean$df, rep(16, 3))
    expect_true(all(is.finite(full$c.swain)))
    expect_true(all(is.finite(full_fixed_mean$chisq) & is.na(full_fixed_mean$c.swain)))
    expect_true(all(grepl("restrictions on the observed means", full_fixed_mean$note)))

    vars <- d[paste0("x", 1:5)]
    moment_fit <- function(m) cluster_fit(model = m, sample.cov = stats::cov(vars),
        sample.mean = colMeans(vars), sample.nobs = nrow(vars))
    expect_true(is.finite(moment_fit(model)$c.swain))
    expect_true(is.na(moment_fit(fixed_mean)$c.swain))
    configural <- cluster_invariance(d, cluster = "id", model = fixed_mean,
                                     swain_correction = TRUE)$configural
    expect_true(all(is.finite(configural$chisq) & is.na(configural$c.swain)))
})
