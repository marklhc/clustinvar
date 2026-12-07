test_that("top-level aliases resolve before combining reference and explicit options", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4\nf ~ ageyr"
    ref <- lavaan::cfa(model, data = d, fixed.x = TRUE)
    run <- function(model, ...) {
        cluster_fit(d, "school", model, ..., warn = FALSE,
                    return_lavaan = TRUE, swain_correction = FALSE)
    }
    dotted <- run(ref, fixed.x = FALSE)
    snake <- run(ref, fixed_x = FALSE, fit_function_args = list(fixed.x = TRUE))
    raw <- run(model, fixed.x = FALSE, fit_function_args = list(fixed_x = TRUE))
    for (x in list(dotted, snake, raw)) {
        expect_true(all(is.finite(x$chisq)))
        expect_equal(x$chisq, dotted$chisq)
        expect_true(all(vapply(cluster_lavaan_fits(x), function(fit) {
            identical(lavaan::lavInspect(fit, "options")[["fixed.x"]], FALSE)
        }, logical(1))))
    }
    # NULL is not treated as an absent argument: on the fitted-reference path
    # it removes the inherited/explicit setting and uses lavaan's own default.
    ref_random <- lavaan::cfa(model, data = d, fixed.x = FALSE)
    reset <- run(ref_random, fixed_x = NULL, fit_function_args = list(fixed.x = FALSE))
    expect_true(all(is.finite(reset$chisq)))
    expect_true(all(vapply(cluster_lavaan_fits(reset), function(fit) {
        isTRUE(lavaan::lavInspect(fit, "options")[["fixed.x"]])
    }, logical(1))))
    expect_error(run(ref, fixed.x = FALSE, fixed_x = TRUE), "conflicting spellings")
})

test_that("aliases preserve internal option names and custom fitter arguments", {
    ref <- test_demo_reference(warn = FALSE)
    x <- cluster_fit(ref, store_vcov = TRUE, check_start = FALSE,
                     control = test_demo_control, warn = FALSE,
                     return_lavaan = TRUE, swain_correction = FALSE)
    fits <- Filter(Negate(is.null), cluster_lavaan_fits(x))
    expect_gt(length(fits), 0L)
    expect_true(all(vapply(fits, function(fit) {
        opts <- lavaan::lavInspect(fit, "options")
        isTRUE(opts[["store.vcov"]]) && identical(opts[["check.start"]], FALSE)
    }, logical(1))))

    fitter <- function(model, data, fixed_x, custom_arg, ...) {
        expect_identical(fixed_x, "custom")
        expect_identical(custom_arg, list(a_b = NULL, a.b = 1))
        lavaan::cfa(model, data, ...)
    }
    d <- lavaan::HolzingerSwineford1939
    y <- cluster_fit(d, "school", "f =~ x1 + x2 + x3 + x4", fit_function = fitter,
        fit_function_args = list(fixed_x = "custom", custom_arg = list(a_b = NULL, a.b = 1)),
        warn = FALSE, swain_correction = FALSE)
    expect_true(all(is.finite(y$chisq)))
})

test_that("moment options are normalized without allowing package-control overrides", {
    model <- "f =~ x1 + x2 + x3 + x4"
    d <- lavaan::HolzingerSwineford1939
    mat <- stats::cov(d[paste0("x", 1:4)])
    y <- cluster_fit(model = model, sample.cov = mat, sample.nobs = nrow(d),
                     std_lv = TRUE, return_lavaan = TRUE)
    expect_true(lavaan::lavInspect(cluster_lavaan_fits(y)[[1L]], "options")[["std.lv"]])
    expect_error(cluster_fit(model = model, sample.cov = mat, sample.nobs = nrow(d),
                             store_vcov = FALSE), "cannot override")
    expect_error(cluster_fit(model = model, sample.cov = mat, sample.nobs = nrow(d),
                             sample_cov_rescale = TRUE), "cannot override")
    expect_error(cluster_invariance(d, "school", model, group_equal = "loadings"),
                 "Use `cluster.equal`")
})

test_that("unsupported lavaan inputs fail before panel or external fitting", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    no_fit <- function(...) stop("fitter should not run")
    expect_error(cluster_fit(d, "school", model, fit_function = no_fit,
                             fit_function_args = list(panel = c(id = "id", time = "wave"))),
                 "panel =.*preprocessing")
    expect_error(cluster_fit(d, "school", model, fit_function = no_fit,
                             PANEL = c(id = "id", time = "wave")),
                 "panel =.*preprocessing")
    expect_error(cluster_fit(d, "school", model, fit_function = no_fit, backend = no_fit),
                 "External lavaan estimation backends")
    expect_error(cluster_fit(d, "school", model, fit_function = no_fit, BACKEND = no_fit),
                 "External lavaan estimation backends")
    expect_error(cluster_fit(d, "school", paste0(model, "\nb :~ b0 + b1*data(x5)"),
                             fit_function = no_fit), "Data-defined parameters")
    expect_error(cluster_fit(d, "school", model, fit_function = no_fit,
                             constraints = "b :~ b0 + b1*data(x5)"),
                 "Data-defined parameters")
    expect_error(cluster_invariance(d, "school", paste0(model, "\nb :~ b0")),
                 "Data-defined parameters")
    ordinary <- cluster_fit(d, "school", paste0(model, "\n# :~ is not an operator here"),
                            warn = FALSE, swain_correction = FALSE)
    expect_true(all(is.finite(ordinary$chisq)))
})

test_that("explicit custom fitter formals can consume panel and backend", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4"
    fitter <- function(model, data, panel, backend, PANEL, ...) {
        expect_identical(panel, "custom panel")
        expect_identical(backend, "custom backend")
        expect_identical(PANEL, "custom uppercase panel")
        lavaan::cfa(model, data, ...)
    }
    x <- cluster_fit(d, "school", model, fit_function = fitter,
        fit_function_args = list(panel = "custom panel", PANEL = "custom uppercase panel"),
        backend = "custom backend", warn = FALSE, swain_correction = FALSE)
    expect_true(all(is.finite(x$chisq)))
})

test_that("wide panel references remain usable but casewise and external fits do not", {
    skip_if_not("panel" %in% names(formals(lavaan::cfa)), "requires lavaan with panel support")
    d <- lavaan::HolzingerSwineford1939
    d$pid <- seq_len(nrow(d))
    long <- stats::reshape(d[c("pid", "school", paste0("x", 1:4))],
        direction = "long", varying = list(paste0("x", 1:4)),
        v.names = "x", timevar = "wave", idvar = "pid")
    model <- "f =~ x1 + x2 + x3 + x4"
    ref <- lavaan::cfa(model, long, panel = c(id = "pid", time = "wave"))
    wide <- cluster_fit(d, "school", ref, swain_correction = FALSE, warn = FALSE)
    direct <- cluster_fit(d, "school", model, panel = NULL,
                          swain_correction = FALSE, warn = FALSE)
    expect_true(all(is.finite(wide$chisq)))
    expect_equal(wide$chisq, direct$chisq, tolerance = 1e-6)
    expect_equal(wide$n_j, direct$n_j)

    withr::local_seed(6)
    panel <- data.frame(pid = rep(seq_len(20), each = 8), wave = rep(seq_len(8), 20))
    panel$y <- rep(stats::rnorm(20), each = 8) + stats::rnorm(nrow(panel))
    lagged <- lavaan::sem("level: 1\ny ~ y[t-1]\nlevel: 2\ny ~~ y", panel,
                          panel = c(id = "pid", time = "wave"), warn = FALSE)
    expect_error(cluster_fit(lagged), "casewise likelihood")
    expect_error(cluster_fit(panel, "pid", lagged), "casewise likelihood")

    backend_ref <- lavaan::cfa(model, d, se = "none", test = "none",
        backend = function(object, args) list(est = unname(lavaan::coef(ref)), converged = TRUE))
    expect_error(cluster_fit(d, "school", backend_ref), "External lavaan estimation backends")
    wrapped <- function(model, data, backend, ...) backend_ref
    expect_error(cluster_fit(d, "school", model, fit_function = wrapped,
                             backend = "custom backend"), "External lavaan estimation backends")
    conditional <- function(model, data, backend, ...) {
        if (nrow(data) < nrow(d)) return(backend_ref)
        lavaan::cfa(model, data, ...)
    }
    expect_error(cluster_fit(d, "school", model, fit_function = conditional,
                             backend = "custom backend"), "External lavaan estimation backends")
})
