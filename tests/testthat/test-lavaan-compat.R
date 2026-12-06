test_that("test-family comparison removes only auxiliary Browne tests", {
    browne <- "browne.residual.nt.model"
    expect_identical(.comparable_lavaan_tests(c("standard", browne)), "standard")
    expect_identical(.comparable_lavaan_tests(paste("standard,yuan.bentler", browne, sep = ",")),
                     c("standard", "yuan.bentler"))
    expect_identical(.comparable_lavaan_tests(browne), browne)
    expect_identical(.comparable_lavaan_tests(c("standard", browne), scaled.test = browne),
                     c("standard", browne))
    expect_identical(.comparable_lavaan_tests(NULL), character())
    expect_identical(.comparable_lavaan_tests(NA_character_), NA_character_)
})

test_that("Browne companions do not change provenance or LRT compatibility", {
    dat <- lavaan::HolzingerSwineford1939
    fit <- function(model, test) {
        cluster_fit(dat, "school", model, test = test, return_lavaan = TRUE,
                    warn = FALSE, swain_correction = FALSE)
    }
    model <- "f =~ x1 + x2 + x3 + x4"
    restricted <- fit(model, "browne.residual.nt")
    unrestricted <- fit(paste(model, "x1 ~~ x2", sep = "\n"), "standard")
    retained <- cluster_lavaan_fits(restricted)[[1L]]
    expect_true("browne.residual.nt" %in% names(lavaan::lavInspect(retained, "test")))
    expect_identical(attr(restricted, "provenance")[[1L]]$test, "standard")
    lrt <- cluster_lrt(restricted, unrestricted, swain_correction = FALSE)
    expect_true(all(is.finite(lrt$chisq.diff)))
    expect_equal(lrt$chisq.diff, restricted$chisq - unrestricted$chisq)
})

test_that("a selected Browne statistic remains visible in provenance", {
    dat <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    fit <- cluster_fit(dat, "school", model,
                       test = "browne.residual.nt", standard.test = "browne.residual.nt",
                       return_lavaan = TRUE, warn = FALSE, swain_correction = FALSE)
    retained <- cluster_lavaan_fits(fit)[[1L]]
    tests <- lavaan::lavInspect(retained, "test")
    expect_equal(fit$chisq[1L], tests[["browne.residual.nt"]]$stat)
    expect_match(attr(fit, "provenance")[[1L]]$test, "browne.residual.nt", fixed = TRUE)
    ordinary <- cluster_fit(dat, "school", paste(model, "x1 ~~ x2", sep = "\n"),
                            test = "standard", return_lavaan = TRUE,
                            warn = FALSE, swain_correction = FALSE)
    expect_error(cluster_lrt(fit, ordinary, swain_correction = FALSE),
                 "different estimators or robust tests")
})

test_that("undefined robust LRTs never contribute unscaled p-values", {
    dat <- lavaan::HolzingerSwineford1939
    fit <- function(model) {
        cluster_fit(dat, "school", model, estimator = "MLM", likelihood = "normal",
                    return_lavaan = TRUE, warn = FALSE, swain_correction = FALSE)
    }
    model <- "f =~ x1 + x2 + x3 + x4"
    restricted <- fit(model)
    unrestricted <- fit(paste(model, "x1 ~~ x2", sep = "\n"))
    set_scale <- function(x, scale) {
        fits <- cluster_lavaan_fits(x)
        fits[[1L]]@test[["satorra.bentler"]]$scaling.factor <- scale
        attr(x, "lavaan_fits") <- fits
        x
    }
    lrt <- suppressWarnings(cluster_lrt(set_scale(restricted, 1),
        set_scale(unrestricted, 3), swain_correction = FALSE))
    expect_equal(lrt$df.diff, c(1L, 1L))
    expect_true(is.na(lrt$chisq.diff[1L]))
    expect_true(is.na(lrt$pvalue[1L]))
    expect_true(is.na(lrt$pvalue.adj[1L]))
    expect_match(lrt$note[1L], "difference", ignore.case = TRUE)
    expect_true(is.finite(lrt$pvalue[2L]))
    expect_equal(lrt$pvalue.adj[2L], lrt$pvalue[2L])
})

test_that("level-2 sampling weight arguments are rejected before fitting", {
    dat <- test_demo_data()
    dat$cluster_weight <- as.numeric(dat$cluster)
    message <- "Sampling weights are not supported"
    for (key in c("sampling_weights_cluster", "sampling.weights.cluster")) {
        weights <- stats::setNames(list("cluster_weight"), key)
        expect_error(cluster_fit(dat, "cluster", test_demo_model,
                                 fit_function_args = weights), message)
    }
})

test_that("references fitted with level-2 sampling weights are rejected", {
    skip_if(utils::packageVersion("lavaan") < "0.7-4")
    dat <- test_demo_data()
    dat$cluster_weight <- as.numeric(dat$cluster)
    reference <- lavaan::cfa(test_demo_model, dat, cluster = "cluster",
                             sampling_weights_cluster = "cluster_weight", se = "none",
                             warn = FALSE)
    expect_error(cluster_fit(reference), "Sampling weights are not supported")
    expect_error(cluster_fit(dat, "cluster", reference), "Sampling weights are not supported")
    expect_identical(.fit_provenance(reference, NULL, FALSE)$unweighted, "FALSE")
})

test_that("MI pooling uses ordinary MI in mixed-estimator fits", {
    dat <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    fit <- cluster_fit(dat, "school", model, estimator = "MLR", warn = FALSE,
                       return_lavaan = TRUE, swain_correction = FALSE)
    fits <- cluster_lavaan_fits(fit)
    fits[[1L]] <- lavaan::cfa(model, dat[dat$school == names(fits)[1L], ],
                             test = "standard")
    attr(fit, "lavaan_fits") <- fits
    got <- pool_cluster_mi(fit, op = "~~", admissible = FALSE)
    expect_true(nrow(got) > 0L)
    target <- got[1L, ]
    mi <- vapply(fits, function(f) {
        local <- lavaan::modindices(f)
        local$mi[local$lhs == target$lhs & local$op == target$op &
                 local$rhs == target$rhs]
    }, numeric(1))
    expect_equal(target$mi.pooled, sum(mi))
    expect_equal(pool_cluster_mi(fit, admissible = FALSE, power = TRUE, del = 0.1),
                 pool_cluster_mi(fit, admissible = FALSE, power = TRUE, delta = 0.1))
    if (utils::packageVersion("lavaan") >= "0.7-4") {
        expect_error(pool_cluster_mi(fit, admissible = FALSE, power = TRUE,
                                     delta_std = "std.lv"), "delta_std|sepc\\.all")
    }
})

test_that("unavailable ordinal robust indices preserve base statistics under warn = 2", {
    dat <- lavaan::HolzingerSwineford1939
    items <- paste0("x", 1:4)
    for (name in items) {
        breaks <- stats::quantile(dat[[name]], c(0, 1/3, 2/3, 1))
        dat[[name]] <- ordered(cut(dat[[name]], breaks, include.lowest = TRUE,
                                   labels = FALSE))
    }
    model <- "f =~ x1 + x2 + x3 + x4
              x1 | a*t1 + t2
              x2 | a*t1 + t2"
    withr::local_options(list(warn = 2))
    run_fit <- function(measures) {
        cluster_fit(dat, "school", model, ordered = items, estimator = "WLSMV",
                    likelihood = "normal", swain_correction = FALSE, warn = FALSE,
                    return_lavaan = TRUE, fit_measures = measures)
    }
    base_measures <- c("chisq", "df", "chisq.scaled")
    base <- run_fit(base_measures)
    fit <- run_fit(c(base_measures, "cfi.robust", "tli.robust", "rmsea.robust"))
    expect_true(all(is.finite(fit$chisq)))
    expect_true(all(is.finite(fit$df)))
    expect_true(all(is.finite(fit$chisq.scaled)))
    expect_equal(fit$chisq, base$chisq)
    expect_identical(fit$admissible, base$admissible)
    expect_true(all(is.na(fit$cfi.robust)))
    expect_true(all(is.na(fit$rmsea.robust)))
    expect_true(all(vapply(cluster_lavaan_fits(fit), inherits, logical(1), "lavaan")))
})
