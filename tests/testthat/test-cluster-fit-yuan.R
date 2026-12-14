test_that("Yuan is an opt-in selector and preserves ordinary fit statistics", {
    d <- lavaan::HolzingerSwineford1939
    model <- "f =~ x1 + x2 + x3 + x4 + x5"
    fit <- function(...) cluster_fit(d, "school", model, warn = FALSE, ...)
    expect_identical(fit(small_sample_correction = "swain"), fit())
    plain <- fit(swain_correction = FALSE)
    expect_identical(fit(small_sample_correction = "none"), plain)
    expect_identical(fit(small_sample_correction = "none", swain_correction = FALSE),
                     plain)
    expect_error(fit(small_sample_correction = "yuan2005", swain_correction = TRUE),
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

    got <- fit(small_sample_correction = "yuan2005")
    expect_identical(fit(small_sample_correction = "yuan2005", swain_correction = FALSE), got)
    expect_identical(fit(small_sample_correction = c(method = "yuan2005")), got)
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
    requested <- fit(small_sample_correction = "yuan2005", fit_measures = "rmsea.yuan",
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
                       small_sample_correction = "yuan2005", warn = FALSE)
    expect_equal(raw$c.yuan, 1 - (8 + 7) / (6 * (raw$n_j - 1)))
    fitted <- cluster_fit(ref, small_sample_correction = "yuan2005",
                          likelihood = "normal", warn = FALSE)
    expect_equal(head(fitted$c.yuan, 2), 1 - (8 + 7) / (6 * head(fitted$n_j, 2)))

    x <- lavaan::HolzingerSwineford1939[paste0("x", 1:6)]
    moments <- cluster_fit(model = "f =~ x1 + x2 + x3\n g =~ x4 + x5 + x6",
        sample.cov = stats::cov(x), sample.mean = colMeans(x), sample.nobs = nrow(x),
        small_sample_correction = "yuan2005")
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
    public <- fit(fixed_mean, meanstructure = TRUE, small_sample_correction = "yuan2005")
    expect_identical(public$chisq, plain$chisq)
    expect_identical(public$admissible, plain$admissible)
    expect_true(all(is.na(public$chisq.yuan)))
    expect_match(public$note, "restrictions on the observed means", all = TRUE)
    robust <- fit(model, small_sample_correction = "yuan2005", estimator = "MLR",
                  likelihood = "normal")
    expect_true(all(is.finite(robust$chisq.scaled)))
    expect_true(all(is.na(robust$chisq.yuan)))
    expect_match(robust$note, "ordinary continuous listwise ML", all = TRUE)
    expect_false("chisq.scaled.yuan" %in% names(robust))

    d$x2[1L] <- NA_real_
    listwise <- fit(model, small_sample_correction = "yuan2005")
    expect_equal(sum(listwise$n_j), nrow(d) - 1)
    expect_true(all(is.finite(listwise$chisq.yuan)))
    fiml <- fit(model, missing = "ml", likelihood = "normal",
                small_sample_correction = "yuan2005")
    expect_true(all(is.finite(fiml$chisq)))
    expect_true(all(is.finite(fiml$chisq.yuan)))
    expect_match(fiml$note[fiml$cluster == d$school[1]], "incomplete FIML")

    sb <- fit(model, test = "fiml.sb")
    expect_identical(fit(model, test = "fiml.sb", small_sample_correction = "swain"),
                     sb)
    corrected <- fit(model, test = "fiml.sb", small_sample_correction = "yuan2005")
    expect_equal(corrected$chisq.sb.fiml, sb$chisq.sb.fiml)
    expect_identical(corrected$admissible, sb$admissible)
    expect_true(all(is.finite(corrected$chisq.sb.fiml.yuan)))
    expect_false(any(c("chisq.yuan", "chisq.sb.fiml.swain") %in% names(corrected)))
})

yuan_fiml_data <- function() {
    withr::local_seed(123)
    do.call(rbind, lapply(LETTERS[1:3], function(id) {
        f <- rnorm(140)
        data.frame(id = id, x1 = f + rnorm(140), x2 = f + rnorm(140),
                   x3 = f + rnorm(140), x4 = f + rnorm(140))
    }))
}

test_that("verified complete normal FIML is equivalent to ordinary listwise Yuan", {
    d <- yuan_fiml_data()
    fit <- function(missing) cluster_fit(d, "id", "F =~ x1 + x2 + x3 + x4",
        likelihood = "normal", missing = missing, warn = FALSE,
        small_sample_correction = "yuan2005",
        fit_measures = c("chisq", "rmsea", "cfi", "tli", "cfi.yuan", "tli.yuan"))
    listwise <- fit("listwise")
    fiml <- fit("ml")
    measures <- c("n_j", "chisq", "df", "pvalue", "rmsea", "cfi", "tli",
                  "baseline.chisq", "baseline.df", "chisq.yuan", "pvalue.yuan",
                  "rmsea.yuan", "cfi.yuan", "tli.yuan")
    expect_equal(as.data.frame(fiml)[measures], as.data.frame(listwise)[measures],
                 tolerance = 1e-6)
    expect_identical(vapply(attr(fiml, "yuan_info"), `[[`, "", "mode"),
                     setNames(rep("complete_fiml", 3L), LETTERS[1:3]))
    excess <- fiml$chisq.yuan - fiml$df
    excess0 <- fiml$baseline.chisq - fiml$baseline.df
    expect_equal(fiml$cfi.yuan, 1 - pmax(excess, 0) / pmax(excess, excess0, 0))
    expect_equal(fiml$tli.yuan, 1 - (excess / fiml$df) / (excess0 / fiml$baseline.df))
    pool <- function(x) pool_cluster_chisq(x, FALSE, "chisq.yuan", rmsea_ci = TRUE,
                                          fit_indices = c("cfi.yuan", "tli.yuan"))
    p_fiml <- pool(fiml)
    p_listwise <- pool(listwise)
    expect_named(p_fiml, names(p_listwise))
    for (col in names(p_fiml)) {
        expect_equal(p_fiml[[col]], p_listwise[[col]], tolerance = 1e-6)
    }
    expect_true(is.finite(p_fiml$rmsea.ci.upper))

    subset <- pool_cluster_chisq(fiml, FALSE, "chisq.yuan",
        fit_indices = c("cfi.yuan", "tli.yuan"), clusters = c("A", "C"))
    take <- fiml$cluster %in% c("A", "C")
    expect_equal(subset$cfi.yuan, 1 - max(sum(excess[take]), 0) /
        max(sum(excess[take]), sum(excess0[take]), 0))
    expect_equal(subset$tli.yuan, 1 - (sum(excess[take]) / sum(fiml$df[take])) /
        (sum(excess0[take]) / sum(fiml$baseline.df[take])))
    expect_identical(attr(subset, "yuan_cfi_tli_included_clusters"), c("A", "C"))
    roundtrip <- unserialize(serialize(fiml, NULL))
    roundtrip$baseline.chisq[2] <- NA_real_
    partially_missing <- pool(roundtrip)
    expect_identical(attr(partially_missing, "included_clusters"), LETTERS[1:3])
    expect_true(is.na(partially_missing$cfi.yuan))

    altered <- fiml
    altered$chisq.yuan[1] <- altered$chisq.yuan[1] + 1
    altered_pool <- pool(altered)
    expect_true(is.na(altered_pool$cfi.yuan))
    expect_match(attr(altered_pool, "fit_index_notes")[["cfi.yuan"]], "incompatible")
    fallback <- pool_cluster_chisq(fiml, fit_indices = "cfi.yuan")
    expect_true(is.na(fallback$cfi.yuan))
    expect_match(attr(fallback, "fit_index_notes")[["cfi.yuan"]], "use_swain = FALSE")
    expect_match(attr(summary(fiml), "swain_fallback_note"), "To pool Yuan")
    expect_true("rmsea.yuan" %in% summarize_cluster_fit(fiml)$measure)
})

test_that("Yuan requires a verified incomplete FIML saturated reference", {
    d <- yuan_fiml_data()
    d$x1[1:80] <- NA_real_
    d$x2[71:120] <- NA_real_
    fit <- function(iterations) cluster_fit(d, "id", "F =~ x1 + x2 + x3 + x4",
        likelihood = "normal", missing = "ml", warn = FALSE,
        em.h1.args = list(max_iter = iterations), small_sample_correction = "yuan2005")
    failed <- suppressWarnings(fit(10L))
    expect_true(is.finite(failed$chisq[1]))
    expect_true(is.na(failed$chisq.yuan[1]))
    expect_match(failed$note[1], "Cannot verify saturated H1")
    expect_true(all(is.finite(failed$chisq.yuan[-1])))
    expect_warning(
        pooled <- pool_cluster_chisq(failed, FALSE, "chisq.yuan"),
        "omitted 1 cluster"
    )
    expect_identical(attr(pooled, "included_clusters"), c("B", "C"))
    expect_true(is.finite(fit(1000L)$chisq.yuan[1]))
})

test_that("reference-constrained fits retain base statistics without Yuan", {
    d <- yuan_fiml_data()
    fit <- function(constraint, correction) cluster_fit(d, "id", "F =~ x1 + x2 + x3 + x4",
        constraint = constraint, warn = FALSE, small_sample_correction = correction)
    for (constraint in c("loadings", "all")) {
        yuan <- fit(constraint, "yuan2005")
        plain <- fit(constraint, "none")
        expect_identical(yuan$chisq, plain$chisq)
        expect_identical(yuan$admissible, plain$admissible)
        expect_true(all(is.na(yuan$chisq.yuan)))
        expect_match(yuan$note, "requires independent configural fits", all = TRUE)
    }
})

test_that("unavailable SB-FIML columns do not block ordinary comparisons", {
    d <- yuan_fiml_data()
    fit <- function(model) cluster_fit(d, "id", model, warn = FALSE, return_lavaan = TRUE,
        fit_measures = c("chisq", "df", "pvalue", "chisq.sb.fiml"))
    configural <- suppressWarnings(fit("F =~ x1 + x2 + x3 + x4"))
    restricted <- suppressWarnings(fit("F =~ x1 + l*x2 + l*x3 + x4"))
    expect_true(all(is.na(configural$chisq.sb.fiml)))
    expect_s3_class(cluster_invariance(configural), "cluster_invariance")
    expect_s3_class(cluster_lrt(restricted, configural), "cluster_lrt")
})

test_that("SB-FIML residual pooling uses normal weights without fit metadata", {
    x <- data.frame(cluster = c("A", "B"), n_j = c(6, 20), df = c(2, 2),
                    chisq.sb.fiml = c(3, 4), chisq.sb.fiml.yuan = c(2, 3),
                    srmr = c(.30, .05))
    for (column in c("chisq.sb.fiml", "chisq.sb.fiml.yuan")) {
        pooled <- pool_cluster_chisq(x, FALSE, column, fit_indices = "srmr.rms")
        expect_equal(pooled$srmr.rms, sqrt(weighted.mean(x$srmr^2, x$n_j)))
    }
})

test_that("fitted-reference case loss is not mistaken for complete FIML", {
    d <- subset(lavaan::Demo.twolevel, cluster <= 30)
    d$y2[1] <- NA
    model <- "level: 1
        y1 ~~ 0*y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
      level: 2
        fb =~ y1 + y2 + y3 + y4"
    ref <- lavaan::cfa(model, d, cluster = "cluster", se = "none", warn = FALSE)
    expect_gt(lavaan::lavInspect(ref, "norig"), lavaan::lavInspect(ref, "nobs"))
    fit <- cluster_fit(ref, likelihood = "normal", missing = "ml", warn = FALSE,
                       small_sample_correction = "yuan2005")
    keep <- is.finite(fit$chisq)
    expect_true(any(keep))
    expect_true(all(is.na(fit$chisq.yuan[keep])))
    expect_match(fit$note[keep], "original FIML completeness could not be verified", all = TRUE)
})

test_that("mixed-pattern FIML labels only contributing sensitivity clusters", {
    d <- yuan_fiml_data()
    # A has two partial patterns; C originally has an empty observation.
    d$x1[1:20] <- NA
    d$x2[15:30] <- NA
    d[281, paste0("x", 1:4)] <- NA
    fit <- function(correction, estimator = "ML") {
        cluster_fit(d, "id", "F =~ x1 + x2 + x3 + x4", likelihood = "normal",
            missing = "ml", estimator = estimator, warn = FALSE,
            small_sample_correction = correction,
            fit_measures = c("chisq", "rmsea", "cfi", "cfi.yuan", "tli.yuan"))
    }
    yuan <- fit("yuan2005")
    plain <- suppressWarnings(fit("none"))
    expect_equal(yuan$n_j, c(140, 140, 139))
    expect_equal(yuan$chisq, plain$chisq)
    expect_equal(yuan$rmsea, plain$rmsea)
    expect_equal(yuan$c.yuan, 1 - 17 / (6 * yuan$n_j))
    expect_equal(yuan$chisq.yuan, yuan$chisq * yuan$c.yuan)
    expect_equal(yuan$rmsea.yuan,
        sqrt(pmax(0, yuan$chisq.yuan - yuan$df) / (yuan$df * yuan$n_j)))
    expect_true(all(is.na(yuan$cfi.yuan[c(1, 3)])))
    expect_true(is.finite(yuan$cfi.yuan[2]))
    expect_match(yuan$note[c(1, 3)], "Empirical Yuan sensitivity", all = TRUE)
    projected <- yuan[3:1, setdiff(names(yuan), "cluster")]
    pooled <- pool_cluster_chisq(projected, FALSE, "chisq.yuan", rmsea_ci = TRUE,
                                 fit_indices = "cfi.yuan")
    expect_equal(pooled$chisq.yuan, sum(yuan$chisq.yuan))
    expect_equal(pooled$n_total, sum(yuan$n_j))
    expect_equal(pooled$rmsea, sqrt(nrow(yuan) * pmax(0, sum(yuan$chisq.yuan - yuan$df)) /
                                      (sum(yuan$df) * sum(yuan$n_j))))
    expect_identical(attr(pooled, "yuan_sensitivity_clusters"), c("C", "A"))
    expect_identical(unname(attr(pooled, "yuan_contributor_modes")),
                     c("incomplete_fiml_sensitivity", "complete_fiml",
                       "incomplete_fiml_sensitivity"))
    expect_match(attr(pooled, "p_value_note"), "nominal.*sensitivity")
    expect_output(print(pooled), "RMSEA \\(empirical Yuan sensitivity\\)")
    expect_true(is.na(pooled$rmsea.ci.upper))
    expect_match(attr(pooled, "rmsea_ci_note"), "incomplete FIML")
    expect_true(is.na(pooled$cfi.yuan))
    complete <- pool_cluster_chisq(projected, FALSE, "chisq.yuan",
        fit_indices = "cfi.yuan", clusters = "B", rmsea_ci = TRUE)
    expect_identical(attr(complete, "yuan_cfi_tli_included_clusters"), "B")
    expect_equal(complete$cfi.yuan, yuan$cfi.yuan[2])
    expect_true(is.finite(complete$rmsea.ci.upper))
    expect_null(attr(complete, "p_value_note"))

    wrong_baseline <- yuan
    wrong_baseline$baseline.chisq[2] <- wrong_baseline$baseline.chisq[1]
    incompatible <- pool_cluster_chisq(wrong_baseline, FALSE, "chisq.yuan",
                                       fit_indices = "cfi.yuan", clusters = "B")
    expect_true(is.na(incompatible$cfi.yuan))
    expect_match(attr(incompatible, "fit_index_notes")[["cfi.yuan"]], "incompatible")
    missing_baseline <- yuan[, setdiff(names(yuan), "baseline.df")]
    no_index <- pool_cluster_chisq(missing_baseline, FALSE, "chisq.yuan",
                                   fit_indices = "cfi.yuan", clusters = "B")
    expect_true(is.na(no_index$cfi.yuan))
    expect_match(attr(no_index, "fit_index_notes")[["cfi.yuan"]], "baseline")
    both <- pool_cluster_chisq(yuan, FALSE, "chisq",
        fit_indices = c("cfi", "cfi.yuan"), clusters = "B")
    expect_equal(both$cfi, yuan$cfi[2])
    expect_equal(both$cfi.yuan, yuan$cfi.yuan[2])

    mlr <- fit("yuan2005", estimator = "MLR")
    expect_true(all(is.na(mlr$chisq.yuan) & is.na(mlr$cfi.yuan)))
    expect_false("chisq.scaled.yuan" %in% names(mlr))
})

test_that("custom SB-FIML Yuan stays separate in local results and explicit pooling", {
    d <- yuan_fiml_data()
    d$x1[1:20] <- NA
    fit <- function(correction) cluster_fit(d, "id", "F =~ x1 + x2 + x3 + x4",
        test = "fiml.sb", warn = FALSE, small_sample_correction = correction)
    yuan <- fit("yuan2005")
    swain <- fit("swain")
    expect_identical(yuan$chisq, swain$chisq)
    expect_identical(yuan$chisq.sb.fiml, swain$chisq.sb.fiml)
    expect_true(all(is.finite(swain$chisq.sb.fiml.swain)))
    expect_equal(yuan$chisq.sb.fiml.yuan, yuan$chisq.sb.fiml * (1 - 17 / (6 * yuan$n_j)))
    expect_equal(yuan$pvalue.sb.fiml.yuan.adj, p.adjust(yuan$pvalue.sb.fiml.yuan, "BH"))
    expect_equal(yuan$rmsea.sb.fiml.yuan,
        sqrt(pmax(0, yuan$chisq.sb.fiml.yuan - yuan$df) / (yuan$df * yuan$n_j)))
    threshold <- mean(c(yuan$pvalue.sb.fiml[3], yuan$pvalue.sb.fiml.yuan[3]))
    expect_identical(filter_clusters(yuan, clusters = "C", p_cutoff = threshold,
                                    verbose = FALSE)$cluster, "C")
    projected <- yuan[, setdiff(names(yuan), "rmsea.sb.fiml.yuan")]
    expect_error(filter_clusters(projected, rmsea_cutoff = 0.1),
                 "corrected column.*rmsea.sb.fiml.yuan")
    expect_error(pool_cluster_chisq(yuan, chisq_col = "chisq.sb.fiml.yuan"),
                 "already selects")
    expect_equal(pool_cluster_chisq(yuan, FALSE)$chisq.sb.fiml, sum(yuan$chisq.sb.fiml))
    pooled <- pool_cluster_chisq(yuan, FALSE, "chisq.sb.fiml.yuan", rmsea_ci = TRUE,
        fit_indices = c("cfi", "cfi.yuan"))
    expect_equal(pooled$chisq.sb.fiml.yuan, sum(yuan$chisq.sb.fiml.yuan))
    expect_equal(pooled$p.value, pchisq(pooled$chisq.sb.fiml.yuan, pooled$df, lower.tail = FALSE))
    expect_true(is.na(pooled$cfi) && is.na(pooled$cfi.yuan) && is.na(pooled$rmsea.ci.upper))
    expect_match(attr(pooled, "rmsea_ci_note"), "unsupported for SB-FIML")
    expect_match(attr(pooled, "p_value_note"), "nominal.*custom SB-FIML")
    expect_output(print(pooled), "Pooled from `chisq.sb.fiml.yuan`")
    plain <- data.frame(chisq.sb.fiml.yuan = yuan$chisq.sb.fiml.yuan, df = yuan$df, n_j = yuan$n_j)
    expect_match(attr(pool_cluster_chisq(plain, FALSE, "chisq.sb.fiml.yuan"),
                      "p_value_note"), "nominal.*custom SB-FIML")
    attr(yuan, "constraint") <- "loadings"
    attr(yuan, "n_constrained") <- 2L
    expect_error(pool_cluster_chisq(yuan, FALSE, "chisq.sb.fiml.yuan"), "constrained")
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

    yuan <- fit(constrained, "yuan2005")
    for (column in c("chisq", "df", "pvalue", "rmsea", "admissible")) {
        expect_identical(yuan[[column]], base[[column]])
    }
    expect_true(all(is.na(yuan$pvalue.yuan)))
    expect_match(yuan$note, "inequality constraints or parameter bounds", all = TRUE)
    expect_error(pool_cluster_chisq(yuan, FALSE, "chisq.yuan", rmsea_ci = TRUE),
                 "No clusters have a valid Yuan-corrected statistic")

    bounded <- fit(model, "yuan2005", bounds = "pos.var")
    expect_true(all(is.finite(bounded$chisq)))
    expect_true(all(is.na(bounded$pvalue.yuan)))
    expect_match(bounded$note, "inequality constraints or parameter bounds", all = TRUE)
})

test_that("filter_clusters uses the Yuan family for cutoffs on Yuan fits", {
    d <- lavaan::HolzingerSwineford1939
    yuan <- cluster_fit(d, "school", "f =~ x1 + x2 + x3 + x4 + x5",
                        small_sample_correction = "yuan2005", warn = FALSE)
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
                        small_sample_correction = "yuan2005")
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
