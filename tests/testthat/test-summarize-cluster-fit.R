# Stage E: cluster distribution summaries via summarize_cluster_fit().
# All expected values are computed independently of the package helpers.

mk_fit <- function(values, adm) {
    x <- data.frame(
        cluster = sprintf("c%d", seq_along(values[[1]])),
        rmsea = values$rmsea,
        srmr = values$srmr,
        admissible = adm
    )
    class(x) <- c("cluster_fit", "data.frame")
    x
}

test_that("singleton input summarizes correctly", {
    x <- mk_fit(list(rmsea = 0.05, srmr = 0.08), adm = TRUE)
    out <- summarize_cluster_fit(x, measures = "rmsea")
    expect_s3_class(out, "data.frame")
    expect_equal(nrow(out), 1L)
    expect_equal(out$measure, "rmsea")
    expect_equal(out$n_total, 1L)
    expect_equal(out$n_eligible, 1L)
    expect_equal(out$n_used, 1L)
    expect_equal(out$n_unusable, 0L)
    expect_equal(out$n_inadmissible, 0L)
    expect_equal(out$n_admissibility_unknown, 0L)
    # quantile(type=7) of a single value is the value itself
    expect_equal(out$q25, 0.05)
    expect_equal(out$median, 0.05)
    expect_equal(out$q75, 0.05)
    expect_equal(out$q90, 0.05)
    expect_equal(out$iqr, 0)
    expect_true(is.na(out$cutoff))
    expect_true(is.na(out$proportion_at_or_below))
})

test_that("all-missing measure yields NA distribution statistics", {
    x <- mk_fit(list(rmsea = c(NA, NA, NA), srmr = c(0.01, 0.02, 0.03)),
                adm = c(TRUE, TRUE, TRUE))
    out <- summarize_cluster_fit(x, measures = "rmsea")
    expect_equal(out$n_used, 0L)
    expect_equal(out$n_unusable, 3L)
    expect_true(all(is.na(c(out$q25, out$median, out$q75, out$q90, out$iqr))))
    expect_true(is.na(out$proportion_at_or_below))
    # srmr on the same input is unaffected
    out2 <- summarize_cluster_fit(x, measures = "srmr")
    expect_equal(out2$n_used, 3L)
    expect_equal(out2$median, 0.02)
})

test_that("mixed valid/nonfinite values count correctly", {
    x <- mk_fit(
        list(rmsea = c(0.05, NA, Inf, 0.07, NaN, 0.10), srmr = 0),
        adm = rep(TRUE, 6)
    )
    out <- summarize_cluster_fit(x, measures = "rmsea")
    expect_equal(out$n_total, 6L)
    expect_equal(out$n_eligible, 6L)
    expect_equal(out$n_used, 3L)
    expect_equal(out$n_unusable, 3L)
    expect_equal(out$n_used + out$n_unusable, out$n_eligible)
    # quantile type 7 on c(0.05, 0.07, 0.10)
    used <- c(0.05, 0.07, 0.10)
    expect_equal(out$q25, stats::quantile(used, 0.25, type = 7, names = FALSE))
    expect_equal(out$median, stats::quantile(used, 0.5, type = 7, names = FALSE))
    expect_equal(out$q75, stats::quantile(used, 0.75, type = 7, names = FALSE))
    expect_equal(out$q90, stats::quantile(used, 0.9, type = 7, names = FALSE))
    expect_equal(out$iqr, out$q75 - out$q25)
})

test_that("admissibility counts describe the full input independently", {
    adm <- c(TRUE, TRUE, FALSE, NA, FALSE, TRUE)
    x <- mk_fit(list(rmsea = c(0.05, 0.06, 0.20, 0.07, 0.21, 0.08), srmr = 0),
                adm = adm)
    # With the filter: inadmissible/unknown rows are ineligible
    out_f <- summarize_cluster_fit(x, measures = "rmsea", admissible = TRUE)
    expect_equal(out_f$n_eligible, 3L)
    expect_equal(out_f$n_used, 3L)
    expect_equal(out_f$n_inadmissible, 2L)
    expect_equal(out_f$n_admissibility_unknown, 1L)
    # Counts describe the FULL input even when filtering
    expect_equal(out_f$n_total, 6L)
    expect_equal(out_f$n_inadmissible, 2L)
    expect_equal(out_f$n_admissibility_unknown, 1L)
    # Without the filter: everything is eligible, counts unchanged
    out_n <- summarize_cluster_fit(x, measures = "rmsea", admissible = FALSE)
    expect_equal(out_n$n_eligible, 6L)
    expect_equal(out_n$n_used, 6L)
    expect_equal(out_n$n_inadmissible, 2L)
    expect_equal(out_n$n_admissibility_unknown, 1L)
})

test_that("inadmissible but finite values are excluded only under the filter", {
    adm <- c(TRUE, FALSE)
    x <- mk_fit(list(rmsea = c(0.05, 0.50), srmr = 0), adm = adm)
    out_f <- summarize_cluster_fit(x, measures = "rmsea")
    expect_equal(out_f$n_used, 1L)
    expect_equal(out_f$median, 0.05)
    out_n <- summarize_cluster_fit(x, measures = "rmsea", admissible = FALSE)
    expect_equal(out_n$median, stats::quantile(c(0.05, 0.50), 0.5, type = 7, names = FALSE))
})

test_that("admissible = TRUE requires the admissible column", {
    x <- mk_fit(list(rmsea = c(0.05, 0.06), srmr = 0), adm = TRUE)
    x$admissible <- NULL
    expect_error(
        summarize_cluster_fit(x, measures = "rmsea", admissible = TRUE),
        "'admissible' column"
    )
    out <- summarize_cluster_fit(x, measures = "rmsea", admissible = FALSE)
    expect_equal(out$n_eligible, 2L)
    expect_equal(out$n_inadmissible, 0L)
    expect_equal(out$n_admissibility_unknown, 0L)
})

test_that("cutoff uses <= semantics with n_used denominator", {
    adm <- rep(TRUE, 5)
    x <- mk_fit(list(rmsea = c(0.02, 0.05, 0.10, 0.11, NA), srmr = 0), adm = adm)
    out <- summarize_cluster_fit(
        x, measures = "rmsea", cutoffs = c(rmsea = 0.10)
    )
    expect_equal(out$cutoff, 0.10)
    # n_used = 4 (the NA row is unusable); values <= 0.10: 3 of 4
    expect_equal(out$n_used, 4L)
    expect_equal(out$proportion_at_or_below, 3 / 4)
    # equality boundary counts as at-or-below
    out_eq <- summarize_cluster_fit(
        x, measures = "rmsea", cutoffs = c(rmsea = 0.05)
    )
    expect_equal(out_eq$proportion_at_or_below, 2 / 4)
    # no cutoff supplied for the measure
    out_none <- summarize_cluster_fit(x, measures = "rmsea")
    expect_true(is.na(out_none$cutoff))
    expect_true(is.na(out_none$proportion_at_or_below))
})

test_that("rmsea variants are separate measures with no silent fallback", {
    x <- data.frame(
        cluster = c("a", "b"),
        rmsea = c(0.05, 0.06),
        rmsea.scaled = c(0.04, 0.05),
        rmsea.robust = c(NA, 0.03),
        admissible = TRUE
    )
    class(x) <- c("cluster_fit", "data.frame")
    # default selection includes all present variants, in priority order
    out <- summarize_cluster_fit(x)
    expect_equal(out$measure, c("rmsea.scaled", "rmsea.robust", "rmsea"))
    expect_equal(out$median, c(0.045, 0.03, 0.055))
    expect_equal(out$n_used, c(2L, 1L, 2L))
    # explicit rmsea.robust must not fall back to rmsea
    out_r <- summarize_cluster_fit(x, measures = "rmsea.robust")
    expect_equal(out_r$measure, "rmsea.robust")
    expect_equal(out_r$n_used, 1L)
    expect_equal(out_r$median, 0.03)
})

test_that("unknown measure or cutoff names fail informatively", {
    x <- mk_fit(list(rmsea = c(0.05, 0.06), srmr = 0), adm = TRUE)
    expect_error(
        summarize_cluster_fit(x, measures = "cfi"),
        "Unknown measures: cfi"
    )
    expect_error(
        summarize_cluster_fit(x, measures = "rmsea", cutoffs = c(cfi = 0.9)),
        "cutoffs name measures not requested"
    )
    expect_error(
        summarize_cluster_fit(x, measures = "rmsea", cutoffs = c(rmsea = NA)),
        "named numeric vector"
    )
    expect_error(
        summarize_cluster_fit(x, measures = "rmsea", cutoffs = c(rmsea = Inf)),
        "named numeric vector"
    )
    expect_error(
        summarize_cluster_fit(x, measures = c("rmsea", "rmsea")),
        "duplicate"
    )
    expect_error(
        summarize_cluster_fit(x, measures = "rmsea", cutoffs = 0.1),
        "named numeric vector"
    )
})

test_that("non-cluster_fit input is rejected", {
    expect_error(summarize_cluster_fit(data.frame(rmsea = 0.05)), "cluster_fit")
})

test_that("negative values of nonnegative measures are unusable", {
    # RMSEA/SRMR are nonnegative by definition; negatives must not enter
    # counts, quantiles, or cutoff proportions.
    adm <- rep(TRUE, 3)
    x <- mk_fit(list(rmsea = c(-0.20, 0.10, 0.20), srmr = c(-0.5, 0.1, 0.2)),
                adm = adm)
    out <- summarize_cluster_fit(x, measures = c("rmsea", "srmr"),
                                 cutoffs = c(rmsea = 0, srmr = 0))
    for (m in c("rmsea", "srmr")) {
        row <- out[out$measure == m, ]
        expect_equal(row$n_used, 2L)
        expect_equal(row$n_unusable, 1L)
        expect_equal(row$n_used + row$n_unusable, row$n_eligible)
        used <- c(0.10, 0.20)
        expect_equal(row$q25, stats::quantile(used, 0.25, type = 7, names = FALSE))
        expect_equal(row$median, 0.15)
        expect_equal(row$q75, stats::quantile(used, 0.75, type = 7, names = FALSE))
        # cutoff 0: no used value is at or below 0
        expect_equal(row$proportion_at_or_below, 0)
    }
    # nonnegativity is not imposed on other explicitly selected measures
    x2 <- mk_fit(list(rmsea = c(0.05, 0.06), srmr = c(0, 0)), adm = c(TRUE, TRUE))
    x2$z <- c(-1, 1)
    class(x2) <- c("cluster_fit", "data.frame")
    out2 <- summarize_cluster_fit(x2, measures = "z")
    expect_equal(out2$n_used, 2L)
    expect_equal(out2$median, 0)
})

test_that("zero-row input returns one row per measure with zero counts", {
    x <- data.frame(
        cluster = character(0),
        rmsea = numeric(0),
        admissible = logical(0)
    )
    class(x) <- c("cluster_fit", "data.frame")
    out <- summarize_cluster_fit(x, measures = "rmsea",
                                 cutoffs = c(rmsea = 0.1))
    expect_equal(nrow(out), 1L)
    expect_equal(out$n_total, 0L)
    expect_equal(out$n_eligible, 0L)
    expect_equal(out$n_used, 0L)
    expect_equal(out$n_unusable, 0L)
    expect_true(all(is.na(c(out$q25, out$median, out$q75, out$q90, out$iqr,
                            out$proportion_at_or_below))))
})

test_that("summary.cluster_fit() remains unchanged", {
    skip_if_not_installed("lavaan")
    library(lavaan)
    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
    '
    fit <- cfa(model, data = demo_subset, cluster = "cluster")
    res <- cluster_fit(fit, constraint = "none", warn = FALSE)

    pooled <- summary(res)
    expect_s3_class(pooled, "cluster_fit_pooled")
    expect_equal(nrow(pooled), 1L)

    # distribution summary is separate and does not alter the pooled result
    dist <- summarize_cluster_fit(res)
    expect_s3_class(dist, "data.frame")
    expect_false(inherits(dist, "cluster_fit_pooled"))
    expect_true(all(c("measure", "n_total", "n_eligible", "n_used",
                      "n_unusable", "n_inadmissible",
                      "n_admissibility_unknown", "q25", "median", "q75",
                      "q90", "iqr", "cutoff",
                      "proportion_at_or_below") %in% names(dist)))
    # default selection: every RMSEA variant column present + srmr when present
    rmsea_variants <- c("rmsea.scaled.swain", "rmsea.robust.swain",
                        "rmsea.swain", "rmsea.scaled", "rmsea.robust", "rmsea")
    expected_measures <- c(rmsea_variants, "srmr")
    expected_measures <- expected_measures[expected_measures %in% names(res)]
    expect_equal(dist$measure, expected_measures)
})
