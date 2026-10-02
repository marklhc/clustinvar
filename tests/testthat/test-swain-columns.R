test_that("Swain correction adds .swain columns alongside base columns", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        warn = FALSE
    )

    # Corrected columns are added alongside the base columns,
    # which are never overwritten or renamed
    expect_true("chisq" %in% names(result))
    expect_true("chisq.swain" %in% names(result))

    expect_true("pvalue" %in% names(result))
    expect_true("pvalue.swain" %in% names(result))

    expect_true("rmsea" %in% names(result))
    expect_true("rmsea.swain" %in% names(result))

    expect_true("c.swain" %in% names(result))

    # df is unaffected by the Swain correction: no .swain counterpart
    expect_true("df" %in% names(result))
    expect_false("df.swain" %in% names(result))
})

test_that("Base columns are unchanged when Swain correction is applied", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result_swain <- cluster_fit(
        fit,
        constraint = "none",
        swain_correction = TRUE,
        warn = FALSE
    )
    result_plain <- cluster_fit(
        fit,
        constraint = "none",
        swain_correction = FALSE,
        warn = FALSE
    )

    # Base columns carry the uncorrected values in both results
    expect_equal(result_swain$chisq, result_plain$chisq, tolerance = 1e-10)
    expect_equal(result_swain$pvalue, result_plain$pvalue, tolerance = 1e-10)
    expect_equal(result_swain$rmsea, result_plain$rmsea, tolerance = 1e-10)
})

test_that("Swain-corrected chi-square equals base times correction factor", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        swain_correction = TRUE,
        warn = FALSE
    )

    expect_equal(
        result$chisq.swain,
        result$chisq * result$c.swain,
        tolerance = 1e-10
    )
})

test_that("P-value adjustment creates .adj columns for both base and .swain p-values", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        swain_correction = TRUE,
        adjust = "BH",
        warn = FALSE
    )

    expect_true("pvalue.adj" %in% names(result))
    expect_true("pvalue.swain.adj" %in% names(result))
})

test_that("Pooling works with both base and .swain columns present", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        swain_correction = TRUE,
        warn = FALSE
    )

    # use_swain = TRUE pools the corrected column
    pooled_swain <- pool_cluster_chisq(result, use_swain = TRUE)
    expect_identical(attr(pooled_swain, "chisq_col"), "chisq.swain")
    expect_equal(pooled_swain$n_clusters, sum(!is.na(result$chisq.swain)))
    expect_equal(
        pooled_swain[["chisq.swain"]],
        sum(result$chisq.swain, na.rm = TRUE),
        tolerance = 1e-10
    )

    # use_swain = FALSE pools the uncorrected base column
    pooled_base <- pool_cluster_chisq(result, use_swain = FALSE)
    expect_identical(attr(pooled_base, "chisq_col"), "chisq")
    expect_equal(pooled_base$n_clusters, sum(!is.na(result$chisq)))
    expect_equal(
        pooled_base$chisq,
        sum(result$chisq, na.rm = TRUE),
        tolerance = 1e-10
    )
})

test_that("swain_correction = FALSE produces no .swain columns", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]

    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '

    fit <- cfa(
        model,
        data = demo_subset,
        cluster = "cluster"
    )

    result <- cluster_fit(
        fit,
        constraint = "none",
        swain_correction = FALSE,
        warn = FALSE
    )

    # No .swain-suffixed columns at all (covers c.swain too)
    expect_false(any(grepl("\\.swain$", names(result))))
})
