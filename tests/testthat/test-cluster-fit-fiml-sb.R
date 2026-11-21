sb_cluster_fixture <- function() {
    data <- lavaan::HolzingerSwineford1939
    list(data = data, model = "f =~ x1 + x2 + x3 + x4 + x5")
}

test_that("cluster_fit computes and pools the standalone SB-FIML statistic exactly once", {
    z <- sb_cluster_fixture()
    got <- cluster_fit(z$data, "school", z$model, test = "fiml.sb",
                       return_lavaan = TRUE)
    expect_false(attr(got, "is_scaled"))
    expect_true(attr(got, "swain_correction"))
    expect_identical(attr(got, "likelihood"), "normal")
    expect_equal(attr(got, "chisq_family")[c("chisq", "df", "pvalue")],
                 list(chisq = "chisq.sb.fiml", df = "df", pvalue = "pvalue.sb.fiml"))
    for (i in seq_len(nrow(got))) {
        id <- got$cluster[i]
        local <- cluster_lavaan_fits(got)[[as.character(id)]]
        direct <- fiml_sb(local)
        expect_equal(got$chisq[i], direct$chisq.raw)
        expect_equal(got$chisq.sb.fiml.swain[i], direct$chisq.sb.fiml.swain)
        expect_identical(attr(got, "provenance")[[as.character(id)]]$test, "fiml.sb")
        expect_identical(attr(got, "provenance")[[as.character(id)]]$unbounded, "TRUE")
        for (test in c("satorra.bentler", "yuan.bentler")) {
            benchmark <- lavaan::cfa(
                z$model, z$data[z$data$school == id, ], test = test, se = "none",
                meanstructure = TRUE, information = "expected",
                h1.information = "structured", omega.information = "expected",
                omega.h1.information = "unstructured"
            )
            # Normal ML with complete data is optimized through slightly
            # different paths in listwise and FIML mode.
            expect_equal(got$chisq.sb.fiml[i],
                         as.numeric(lavaan::fitMeasures(benchmark, "chisq.scaled")),
                         tolerance = 2e-6)
        }
    }
    expect_false("chisq.swain" %in% names(got))
    expect_equal(got$chisq.sb.fiml.swain, got$chisq.sb.fiml * got$c.swain)
    expect_equal(got$rmsea.sb.fiml,
                 sqrt(pmax(got$chisq.sb.fiml - got$df, 0) / (got$df * got$n_j)))
    expect_equal(got$rmsea.sb.fiml.swain,
                 sqrt(pmax(got$chisq.sb.fiml.swain - got$df, 0) / (got$df * got$n_j)))
    for (col in c("pvalue.sb.fiml", "pvalue.sb.fiml.swain")) {
        expect_equal(got[[paste0(col, ".adj")]], p.adjust(got[[col]], "BH"))
    }
    pooled <- pool_cluster_chisq(got, chisq_col = "chisq.sb.fiml", use_swain = TRUE)
    t <- sum(got$chisq.sb.fiml.swain)
    d <- sum(got$df)
    expect_equal(pooled$chisq.sb.fiml.swain, t)
    expect_equal(pooled$df, d)
    expect_equal(pooled$p.value, pchisq(t, d, lower.tail = FALSE))
    expect_gt(t, d)
    expect_equal(pooled$rmsea, sqrt(nrow(got) * (t - d) / (d * sum(got$n_j))))
    raw <- pool_cluster_chisq(got, use_swain = FALSE)
    expect_equal(raw$rmsea, sqrt(nrow(got) * max(sum(got$chisq.sb.fiml) - d, 0) /
                                    (d * sum(got$n_j))))
    legacy_columns <- got
    legacy_columns$chisq <- got$chisq.sb.fiml
    legacy_columns$chisq.swain <- got$chisq.sb.fiml.swain
    expect_equal(pooled$rmsea, pool_cluster_chisq(legacy_columns, chisq_col = "chisq")$rmsea)
    expect_equal(pool_cluster_chisq(got), pooled)
    expect_equal(pool_cluster_chisq(got, use_swain = FALSE)$chisq.sb.fiml,
                 sum(got$chisq.sb.fiml))
    expect_equal(pool_cluster_chisq(got, chisq_col = "chisq", use_swain = FALSE)$chisq,
                 sum(got$chisq))
    expect_output(print(got), "chisq.sb.fiml")
    expect_equal(summary(got), pooled)
    expect_true("rmsea.sb.fiml" %in% summarize_cluster_fit(got)$measure)
    expect_error(pool_cluster_chisq(got, chisq_col = "chisq.scaled"), "does not support scaled")
    expect_error(pool_cluster_chisq(got, pooling = "satterthwaite"), "unsupported for SB-FIML")
    expect_error(cluster_lrt(got, got), "SB-FIML")
    expect_error(cluster_invariance(got), "SB-FIML")
    expect_error(cluster_metric(got, "x1", method = "md"), "SB-FIML")
    expect_error(cluster_scalar(got, "x1", method = "md"), "SB-FIML")

    legacy <- cluster_fit(z$data, "school", z$model)
    standard <- cluster_fit(z$data, "school", z$model, test = "standard")
    expect_equal(lapply(standard, identity), lapply(legacy, identity))
    expect_true(all(vapply(attr(standard, "provenance"),
                           function(p) identical(p$test, "standard"), logical(1))))
    expect_false(any(.fiml_sb_columns(FALSE) %in% names(legacy)))
})

test_that("both raw interfaces use normal FIML and only refitted constraints", {
    z <- sb_cluster_fixture()
    expect_error(cluster_fit(z$data, "school", z$model, test = "fiml.sb",
                             constraint = "all"), 'constraint = "all"')
    for (args in list(list(estimator = "MLR"), list(likelihood = "wishart"),
                      list(missing = "listwise"), list(meanstructure = FALSE),
                      list(h1 = FALSE), list(fit_function_args = list(test = "yuan.bentler")))) {
        expect_error(do.call(cluster_fit, c(list(z$data, "school", z$model,
                                               test = "fiml.sb"), args)), "conflicting")
    }
    expect_error(cluster_fit(sample.cov = diag(3), test = c("fiml.sb", "standard")),
                 "requires raw observations")
    covariance_ref <- lavaan::cfa(z$model, z$data, meanstructure = FALSE, se = "none")
    from_covariance_ref <- cluster_fit(z$data, "school", covariance_ref, test = "fiml.sb")
    expect_true(all(is.finite(from_covariance_ref$chisq.sb.fiml)))

    # A two-level model with saturated between-school covariance, replicated
    # across artificial clusters so the reference has enough between units.
    dat <- z$data
    dat$id <- rep(1:15, length.out = nrow(dat))
    set.seed(15)
    offsets <- matrix(rnorm(15 * 5), 15, 5)
    vars <- paste0("x", 1:5)
    dat[vars] <- dat[vars] + offsets[dat$id, ]
    syntax <- paste("level: 1", z$model, "level: 2",
                    "x1 ~~ x2 + x3 + x4 + x5", "x2 ~~ x3 + x4 + x5",
                    "x3 ~~ x4 + x5", "x4 ~~ x5", sep = "\n")
    ref <- lavaan::cfa(syntax, dat, cluster = "id", missing = "ml",
                       estimator = "MLR", se = "none")
    got <- cluster_fit(ref, test = "fiml.sb", swain_correction = FALSE)
    expect_true(any(is.finite(got$chisq.sb.fiml)))
    expect_false("chisq.sb.fiml.swain" %in% names(got))
    from_data <- cluster_fit(dat, "id", ref, test = "fiml.sb", swain_correction = FALSE)
    expect_equal(got$chisq.sb.fiml[match(from_data$cluster, got$cluster)],
                 from_data$chisq.sb.fiml)
    expect_error(cluster_fit(ref, test = "fiml.sb", constraint = "all"), "requires refitting")
    for (constraint in c("loadings", "lv.variances", "residuals")) {
        restricted <- cluster_fit(ref, test = "fiml.sb", constraint = constraint)
        keep <- is.finite(restricted$chisq.sb.fiml.swain)
        expect_true(any(keep))
        expect_gt(attr(restricted, "n_constrained"), 0L)
        expect_error(pool_cluster_chisq(restricted), "constrained")
        expect_error(pool_cluster_chisq(restricted, chisq_col = "chisq"),
                       "constrained")
        expect_error(pool_cluster_chisq(restricted, use_swain = FALSE),
                       "constrained")
    }
})

test_that("configural SB-FIML pooling labels its p-value as nominal", {
    z <- sb_cluster_fixture()
    got <- cluster_fit(z$data, "school", z$model, test = "fiml.sb", warn = FALSE)
    pooled <- pool_cluster_chisq(got)
    expect_identical(attr(pooled, "p_value_note"),
                     "nominal p-value, not a calibrated joint test")
    expect_output(print(pooled), "nominal p-value")
})

test_that("SB-FIML local failures and Swain scope are reported in rows", {
    z <- sb_cluster_fixture()
    reference <- lavaan::cfa(z$model, z$data, missing = "ml", se = "none")
    pt <- lavaan::parTable(reference)
    pt$upper <- ifelse(pt$op == "=~" & pt$rhs == "x2", .2, Inf)
    bound <- cluster_fit(z$data, "school", pt, test = "fiml.sb")
    expect_true(all(is.na(bound$chisq.sb.fiml) & !bound$admissible))
    expect_true(all(grepl("bounded", bound$admissibility_note)))

    forced <- cluster_fit(z$data, "school", z$model, test = "fiml.sb",
                          optim.force.converged = TRUE)
    expect_true(all(is.na(forced$chisq.sb.fiml) & !forced$admissible))
    expect_true(all(grepl("H0 convergence was forced", forced$note)))

    dat <- z$data
    dat$x2[which(dat$school == dat$school[1])[1:105]] <- NA_real_
    h1 <- cluster_fit(dat, "school", reference, test = "fiml.sb",
                      em.h1.args = list(max_iter = 10, tol = 1e-10,
                                        acceleration = "none", warn = FALSE))
    bad <- h1$cluster == dat$school[1]
    expect_false(h1$admissible[bad])
    expect_match(h1$admissibility_note[bad], "saturated H1 estimation")
    expect_true(is.finite(h1$chisq.sb.fiml[!bad]))

    means <- cluster_fit(z$data, "school", "x1 ~~ x2; x1 ~ 0*1; x2 ~ 1",
                         test = "fiml.sb")
    expect_true(all(is.finite(means$chisq.sb.fiml)))
    expect_true(all(is.na(means$c.swain) & is.na(means$chisq.sb.fiml.swain)))
    expect_true(all(!means$admissible & grepl("covariance-only", means$note)))
    expect_equal(pool_cluster_chisq(means, use_swain = FALSE)$n_clusters, 2)
    means_ref <- lavaan::sem("x1 ~~ x2; x1 ~ 0*1; x2 ~ 1", z$data,
                             missing = "ml", se = "none")
    expect_equal(cluster_fit(z$data, "school", means_ref, test = "fiml.sb")$chisq.sb.fiml,
                 means$chisq.sb.fiml, tolerance = 1e-6)
})

test_that("filtering prioritizes the SB-FIML Swain columns over the base columns", {
    dat <- data.frame(cluster = c("a", "b"), admissible = TRUE, rmsea = .01,
                      rmsea.sb.fiml = .01, rmsea.sb.fiml.swain = c(.02, .2),
                      pvalue = .9, pvalue.sb.fiml = .9,
                      pvalue.sb.fiml.swain = c(.9, .01))
    class(dat) <- c("cluster_fit", "data.frame")
    expect_equal(filter_clusters(dat, rmsea_cutoff = .05, verbose = FALSE)$cluster, "a")
    expect_equal(filter_clusters(dat, p_cutoff = .05, verbose = FALSE)$cluster, "a")
})

test_that("a requested Swain correction is not silently dropped for SB-FIML", {
    z <- sb_cluster_fixture()
    got <- cluster_fit(z$data, "school", z$model, test = "fiml.sb",
                       swain_correction = FALSE, warn = FALSE)
    expect_false("chisq.sb.fiml.swain" %in% names(got))
    expect_warning(
        pool_cluster_chisq(got, chisq_col = "chisq.sb.fiml", use_swain = TRUE),
        "uncorrected"
    )
    expect_silent(
        pool_cluster_chisq(got, chisq_col = "chisq.sb.fiml", use_swain = FALSE)
    )
    # The raw ML family never carries a Swain column in an SB-FIML result.
    expect_warning(
        pool_cluster_chisq(got, chisq_col = "chisq", use_swain = TRUE),
        "uncorrected"
    )
})

test_that("SB-FIML accepts the explicit FIML alias and rejects conflicting options", {
    z <- sb_cluster_fixture()
    default <- cluster_fit(z$data, "school", z$model, test = "fiml.sb", warn = FALSE)
    alias <- cluster_fit(z$data, "school", z$model, test = "FIML.SB",
                         missing = "fiml", warn = FALSE)
    expect_equal(alias$chisq.sb.fiml, default$chisq.sb.fiml)

    resolved <- .fiml_sb_options(list(test = "fiml.sb", missing = "fiml"), "none")
    expect_identical(resolved$test, "standard")
    expect_identical(resolved$missing, "ml")
    expect_identical(resolved$estimator, "ML")
    expect_identical(resolved$likelihood, "normal")
    expect_true(resolved$meanstructure)
    expect_true(resolved$h1)

    expect_error(.fiml_sb_options(list(test = "fiml.sb", missing = "listwise"), "none"),
                 "missing")
    expect_error(.fiml_sb_options(list(test = "fiml.sb", estimator = "MLR"), "none"),
                 "estimator")
    expect_error(.fiml_sb_options(list(test = "fiml.sb", test = "standard"), "none"),
                 "only once")
})

test_that("the supported lavaan information-matrix interface is pinned", {
    internals <- .fiml_sb_internals()
    expect_named(internals, c("info", "firstorder", "delta", "h1_em", "warn"))
    expect_true(all(vapply(internals, is.function, logical(1))))
    expect_true(all(c("lavobject") %in% names(formals(internals$info))))
    expect_true(all(c("lavobject") %in% names(formals(internals$firstorder))))
    expect_true(all(c("lavmodel") %in% names(formals(internals$delta))))
    expect_true(all(c("y", "aux", "mp", "yp", "nobs", "max_iter", "tol",
                      "non_pd_action", "non_pd_tol", "acceleration") %in%
                      names(formals(internals$h1_em))))
    expect_true(all(c("x") %in% names(formals(internals$warn))))
    expect_error(.fiml_sb_internals(package_version("0.6-19")), "Update lavaan")
})

test_that("partially observed SB-FIML uses retained sample sizes and drops empty rows", {
    z <- sb_cluster_fixture()
    dat <- z$data
    school <- dat$school[1]
    rows <- which(dat$school == school)
    dat$x2[rows[seq(1, length(rows), by = 2)]] <- NA_real_
    got <- cluster_fit(dat, "school", z$model, test = "fiml.sb", warn = FALSE)
    kept <- got[got$cluster == school, ]
    retained <- sum(rowSums(!is.na(dat[dat$school == school, paste0("x", 1:5)])) > 0)
    expect_equal(kept$n_j, retained)
    expect_true(is.finite(kept$chisq.sb.fiml))
    expect_equal(kept$rmsea.sb.fiml,
                 sqrt(pmax(kept$chisq.sb.fiml - kept$df, 0) / (kept$df * kept$n_j)))

    dat[dat$school == school, paste0("x", 1:5)] <- NA_real_
    dropped <- cluster_fit(dat, "school", z$model, test = "fiml.sb", warn = FALSE)
    expect_false(school %in% dropped$cluster)
    expect_equal(nrow(dropped), 1L)
    expect_true(is.finite(dropped$chisq.sb.fiml))
})

