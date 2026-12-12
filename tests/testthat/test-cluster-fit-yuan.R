test_that("Yuan is an opt-in selector and preserves ordinary fit statistics", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4 + x5"
    fit <- function(...) cluster_fit(d, "school", model, warn = FALSE, ...)
    expect_identical(fit(small_sample_correction = "swain"), fit())
    plain <- fit(swain_correction = FALSE)
    expect_identical(fit(small_sample_correction = "none"), plain)
    expect_identical(fit(small_sample_correction = "none", swain_correction = FALSE),
                     plain)
    expect_error(fit(small_sample_correction = "yuan", swain_correction = TRUE),
                 "Conflicting.*swain_correction")
    expect_error(fit(small_sample_correction = "swain", swain_correction = FALSE),
                 "Conflicting.*swain_correction")
    for (bad in list(NULL, NA_character_, "y", "bartlett", c("swain", "none"))) {
        expect_error(fit(small_sample_correction = bad), "small_sample_correction.*must be")
    }
    expect_identical(names(tail(formals(cluster_fit.data.frame), 2)),
                     c("...", "small_sample_correction"))
    expect_identical(names(tail(formals(cluster_fit.lavaan), 2)),
                     c("...", "small_sample_correction"))
    expect_identical(names(tail(formals(cluster_fit.default), 2)),
                     c("...", "small_sample_correction"))

    got <- fit(small_sample_correction = "yuan")
    expect_identical(fit(small_sample_correction = "yuan", swain_correction = FALSE), got)
    expect_identical(fit(small_sample_correction = c(method = "yuan")), got)
    base <- c("chisq", "df", "pvalue", "rmsea", "admissible", "admissibility_note")
    expect_equal(as.data.frame(got)[base], as.data.frame(plain)[base])
    expect_false(any(grepl("\\.swain", names(got))))
    expect_null(attr(got, "lavaan_fits"))
    expect_equal(got$c.yuan, 1 - (2 + 10 + 7) / (6 * (got$n_j - 1)))
    expect_equal(got$chisq.yuan, got$chisq * got$c.yuan)
    expect_equal(got$pvalue.yuan, pchisq(got$chisq.yuan, got$df, lower.tail = FALSE))
    expect_equal(got$pvalue.yuan.adj, p.adjust(got$pvalue.yuan, "BH"))
    expect_equal(got$rmsea.yuan,
                 sqrt(pmax(got$chisq.yuan - got$df, 0) / (got$df * (got$n_j - 1))))
    requested <- fit(small_sample_correction = "yuan", fit_measures = "rmsea.yuan",
                     adjust = NULL)
    expect_equal(requested$rmsea.yuan, got$rmsea.yuan)
    expect_false("pvalue.yuan.adj" %in% names(requested))
    expect_equal(pool_cluster_chisq(got, FALSE)$chisq, sum(got$chisq))
    expect_equal(pool_cluster_chisq(got, FALSE, "chisq.yuan")$chisq.yuan,
                 sum(got$chisq.yuan))
})

test_that("Yuan uses the cluster model dimensions and effective likelihood", {
    d <- subset(lavaan::Demo.twolevel, cluster <= 30)
    model <- "level: 1
        y1 ~~ 0*y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
      level: 2
        fb =~ y1 + y2 + y3 + y4"
    ref <- lavaan::cfa(model, data = d, cluster = "cluster", se = "none", warn = FALSE)
    expect_identical(lavaan::lavNames(ref, "lv"), "fb")
    raw <- cluster_fit(d[d$cluster <= 2, ], "cluster", ref,
                       small_sample_correction = "yuan", warn = FALSE)
    expect_equal(raw$c.yuan, 1 - (8 + 7) / (6 * (raw$n_j - 1)))
    fitted <- cluster_fit(ref, small_sample_correction = "yuan",
                          likelihood = "normal", warn = FALSE)
    expect_equal(head(fitted$c.yuan, 2), 1 - (8 + 7) / (6 * head(fitted$n_j, 2)))

    x <- lavaan::HolzingerSwineford1939[paste0("x", 1:6)]
    moments <- cluster_fit(model = "f =~ x1 + x2 + x3\n g =~ x4 + x5 + x6",
        sample.cov = stats::cov(x), sample.mean = colMeans(x), sample.nobs = nrow(x),
        small_sample_correction = "yuan")
    expect_equal(moments$c.yuan, 1 - (4 + 12 + 7) / (6 * (nrow(x) - 1)))
})

test_that("Yuan explains unsupported fits without switching correction families", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4 + x5"
    fixed_mean <- paste(model, "x1 ~ 0*1", sep = "\n")
    fit <- function(model, ...) cluster_fit(d, "school", model, warn = FALSE, ...)
    plain <- fit(fixed_mean, swain_correction = FALSE, meanstructure = TRUE,
                 return_lavaan = TRUE)
    expect_null(attr(plain, "swain_issue"))
    # Old objects could carry blank issues even though they were never checked.
    attr(plain, "swain_issue") <- rep("", nrow(plain))
    post <- .with_yuan_correction(plain, k = 1)
    expect_true(all(is.na(post$chisq.yuan)))
    public <- fit(fixed_mean, meanstructure = TRUE, small_sample_correction = "yuan")
    expect_identical(public$chisq, plain$chisq)
    expect_identical(public$admissible, plain$admissible)
    expect_true(all(is.na(public$chisq.yuan)))
    expect_match(public$note, "restrictions on the observed means", all = TRUE)
    robust <- fit(model, small_sample_correction = "yuan", estimator = "MLR",
                  likelihood = "normal")
    expect_true(all(is.finite(robust$chisq.scaled)))
    expect_true(all(is.na(robust$chisq.yuan)))
    expect_match(robust$note, "ordinary continuous listwise ML", all = TRUE)
    expect_false("chisq.scaled.yuan" %in% names(robust))

    d$x2[1L] <- NA_real_
    listwise <- fit(model, small_sample_correction = "yuan")
    expect_equal(sum(listwise$n_j), nrow(d) - 1)
    expect_true(all(is.finite(listwise$chisq.yuan)))
    fiml <- fit(model, missing = "ml", likelihood = "normal",
                small_sample_correction = "yuan")
    expect_true(all(is.finite(fiml$chisq)))
    expect_true(all(is.na(fiml$chisq.yuan)))
    expect_match(fiml$note, "ordinary continuous listwise ML", all = TRUE)

    sb <- fit(model, test = "fiml.sb")
    expect_identical(fit(model, test = "fiml.sb", small_sample_correction = "swain"),
                     sb)
    unsupported <- fit(model, test = "fiml.sb", small_sample_correction = "yuan")
    expect_equal(unsupported$chisq.sb.fiml, sb$chisq.sb.fiml)
    expect_identical(unsupported$admissible, sb$admissible)
    expect_true(all(is.na(unsupported$chisq.yuan)))
    expect_false("chisq.sb.fiml.swain" %in% names(unsupported))
})

test_that("Yuan is unavailable for fits with inequalities or parameter bounds", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + l*x2 + x3 + x4 + x5"
    fit <- function(model, correction, ...) {
        cluster_fit(d, "school", model, small_sample_correction = correction,
                    warn = FALSE, ...)
    }
    constrained <- paste(model, "l > 1.2", sep = "\n")
    base <- fit(constrained, "none", return_lavaan = TRUE)
    loading <- vapply(cluster_lavaan_fits(base), function(fit) {
        unname(lavaan::coef(fit)["l"])
    }, numeric(1))
    expect_equal(unname(loading), rep(1.2, nrow(base)), tolerance = 1e-5)

    yuan <- fit(constrained, "yuan")
    for (column in c("chisq", "df", "pvalue", "rmsea", "admissible")) {
        expect_identical(yuan[[column]], base[[column]])
    }
    expect_true(all(is.na(yuan$pvalue.yuan)))
    expect_match(yuan$note, "inequality constraints or parameter bounds", all = TRUE)
    expect_error(pool_cluster_chisq(yuan, FALSE, "chisq.yuan", rmsea_ci = TRUE),
                 "No clusters have a valid Yuan-corrected statistic")

    bounded <- fit(model, "yuan", bounds = "pos.var")
    expect_true(all(is.finite(bounded$chisq)))
    expect_true(all(is.na(bounded$pvalue.yuan)))
    expect_match(bounded$note, "inequality constraints or parameter bounds", all = TRUE)
})

test_that("filter_clusters uses the Yuan family for cutoffs on Yuan fits", {
    d <- lavaan::HolzingerSwineford1939
    yuan <- cluster_fit(d, "school", "f =~ x1 + x2 + x3 + x4 + x5",
                        small_sample_correction = "yuan", warn = FALSE)
    id <- as.character(yuan$cluster[1L])
    p_cutoff <- mean(c(yuan$pvalue[1L], yuan$pvalue.yuan[1L]))
    rmsea_cutoff <- mean(c(yuan$rmsea[1L], yuan$rmsea.yuan[1L]))
    expect_lt(yuan$pvalue[1L], p_cutoff)
    expect_gt(yuan$rmsea[1L], rmsea_cutoff)
    filtered <- filter_clusters(yuan, clusters = id, p_cutoff = p_cutoff,
                                rmsea_cutoff = rmsea_cutoff, verbose = FALSE)
    expect_identical(as.character(filtered$cluster), id)

    yuan$pvalue.yuan[1L] <- NA_real_
    expect_equal(nrow(filter_clusters(yuan, clusters = id, p_cutoff = p_cutoff,
                                      verbose = FALSE)), 0L)
    projected <- yuan[, setdiff(names(yuan), "rmsea.yuan")]
    expect_error(filter_clusters(projected, rmsea_cutoff = rmsea_cutoff),
                 "corrected column.*rmsea.yuan")
})

test_that("correction eligibility and saturation stay with the selected row", {
    d <- lavaan::HolzingerSwineford1939
    # The tiny cluster remains in the results but cannot produce a fit.
    d$school <- as.character(d$school)
    d$school[1] <- "tiny"
    model <- "f =~ x1 + x2 + x3"
    swain <- cluster_fit(d, "school", model, warn = FALSE)
    issues <- attr(swain, "swain_issue")
    i <- match("tiny", swain$cluster)
    expect_true(is.na(issues[i]))
    selected <- swain[c(i, 1L), setdiff(names(swain), "cluster")]
    expect_identical(attr(selected, "swain_issue"), issues[c(i, 1L)])
    projected <- .with_yuan_correction(selected, k = 1)
    expect_equal(projected$chisq.yuan, c(NA_real_, 0))

    yuan <- cluster_fit(d, "school", model, warn = FALSE,
                        small_sample_correction = "yuan")
    expect_match(yuan$note[i], "Yuan unavailable")
    chosen <- yuan[c(i, 1L), setdiff(names(yuan), "cluster")]
    pooled <- pool_cluster_chisq(chosen, FALSE, "chisq.yuan")
    expect_equal(pooled$n_clusters, 1L)
    expect_identical(attr(pooled, "yuan_saturated_clusters"), yuan$cluster[1L])
    attr(chosen, "yuan_saturated") <- NULL
    expect_error(pool_cluster_chisq(chosen, FALSE, "chisq.yuan"),
                 "No clusters have a valid Yuan-corrected statistic")
    fake_proof <- .with_yuan_correction(
        cluster_fit(d, "school", model, warn = FALSE, swain_correction = FALSE),
        k = 1, eligible = rep(TRUE, nrow(yuan))
    )
    expect_true(all(is.na(fake_proof$chisq.yuan)))
})

test_that("projected Swain columns do not create saturation evidence for other rows", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3"
    fit <- cluster_fit(d, "school", model, warn = FALSE)
    ids <- as.character(fit$cluster)
    expect_equal(fit$df, c(0, 0))
    expect_equal(fit$chisq.swain, c(0, 0))

    # Both fits have the same observable signature; only one has a stored
    # saturation record in this result, and neither retained its fit object.
    attr(fit, "swain_saturated") <- attr(fit, "swain_saturated")[ids[1]]
    projected <- fit[2:1, setdiff(names(fit), c("cluster", "chisq.swain"))]
    expect_identical(.retained_correction_saturated(projected, "chisq.swain"),
                     c(FALSE, FALSE))
    corrected <- .with_yuan_correction(projected, k = 1)
    expect_equal(corrected$chisq.yuan, c(NA_real_, 0))
    expect_identical(names(attr(corrected, "yuan_saturated")), ids[1])
})
