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
