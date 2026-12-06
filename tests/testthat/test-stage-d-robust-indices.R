# Stage D: approximate robust pooled RMSEA/CFI/TLI under the methodologist-
# approved configural mean-bias convention. Expected fixture arithmetic below
# is independent of package robust-index helpers.

robust_stage_d_fixture <- function(likelihood = "wishart") {
    x <- data.frame(
        cluster = c("A", "B"),
        n_j = c(101, 201),
        chisq = c(40, 60),
        df = c(10, 20),
        chisq.scaled = c(40 / 1.2, 60 / 1.5),
        df.scaled = c(10, 20),
        chisq.scaling.factor = c(1.2, 1.5),
        baseline.chisq = c(120, 180),
        baseline.df = c(30, 40),
        baseline.chisq.scaled = c(120 / 0.8, 180 / 1.1),
        baseline.df.scaled = c(30, 40),
        baseline.chisq.scaling.factor = c(0.8, 1.1)
    )
    class(x) <- c("cluster_fit", "data.frame")
    attr(x, "constraint") <- "none"
    attr(x, "n_constrained") <- 0L
    attr(x, "P") <- 4L
    attr(x, "likelihood") <- likelihood
    attr(x, "chisq_family") <- list(
        family = "scaled", chisq = "chisq.scaled", df = "df.scaled",
        pvalue = NULL, rmsea = NULL, rmsea.robust = NULL,
        scaling.factor = "chisq.scaling.factor"
    )
    provenance <- replicate(
        2,
        list(
            estimator = "MLR", estimator.effective = "ML",
            test = "standard,yuan.bentler.mplus",
            likelihood = likelihood, missing = "listwise", categorical = "FALSE"
        ),
        simplify = FALSE
    )
    names(provenance) <- as.character(x$cluster)
    attr(x, "provenance") <- provenance
    x
}

test_that("robust pooled indices match the independent Stage D fixture", {
    x <- robust_stage_d_fixture()
    p <- pool_cluster_chisq(
        x, fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"),
        use_swain = FALSE
    )
    projected <- x[setdiff(names(x), "cluster")]
    expect_equal(pool_cluster_chisq(projected,
        fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"),
        use_swain = FALSE), p)

    # Independent arithmetic: target bias 1.2*10 + 1.5*20 = 42;
    # A = (40 + 60) - 42 = 58. Baseline bias = 0.8*30 + 1.1*40 = 68;
    # A0 = (120 + 180) - 68 = 232. J=2, D=30, E=302-2=300.
    expect_equal(p$rmsea.robust, sqrt(2 * 58 / (30 * 300)), tolerance = 1e-12)
    expect_equal(p$rmsea.robust, 0.113529242439, tolerance = 1e-11)
    expect_equal(p$cfi.robust, 1 - 58 / 232, tolerance = 1e-12)
    expect_equal(p$cfi.robust, 0.75, tolerance = 1e-12)
    expect_equal(p$tli.robust, 1 - (58 / 30) / (232 / 70), tolerance = 1e-12)
    expect_equal(p$tli.robust, 5 / 12, tolerance = 1e-12)

    # Existing selected-statistic RMSEA remains distinct and unchanged.
    expect_true("rmsea" %in% names(p))
    expect_true("rmsea.robust" %in% names(p))
    expect_false(isTRUE(all.equal(p$rmsea, p$rmsea.robust)))
    expect_match(attr(p, "fit_index_methods")[["rmsea.robust"]], "mean-bias")
})

test_that("robust pooling accepts saved provenance with a Browne companion", {
    fit <- robust_stage_d_fixture()
    pool <- function(x) pool_cluster_chisq(x, use_swain = FALSE,
        fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"))
    expect_warning(expected <- pool(fit), "Degrees of freedom are not constant")
    provenance <- attr(fit, "provenance")
    provenance$A$test <- paste(provenance$A$test, "browne.residual.nt.model", sep = ",")
    attr(fit, "provenance") <- provenance
    expect_warning(actual <- pool(fit), "Degrees of freedom are not constant")
    expect_equal(actual, expected)
})

test_that("robust RMSEA uses E=N for normal likelihood", {
    x <- robust_stage_d_fixture("normal")
    p <- pool_cluster_chisq(x, fit_indices = "rmsea.robust", use_swain = FALSE)
    expect_equal(p$rmsea.robust, sqrt(2 * 58 / (30 * 302)), tolerance = 1e-12)
    expect_match(attr(p, "fit_index_methods")[["rmsea.robust"]], "E = N \\(normal\\)")
})

test_that("robust indices use raw statistics independent of chisq_col", {
    x <- robust_stage_d_fixture()
    p_raw <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE,
                                fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"))
    p_scaled <- pool_cluster_chisq(x, chisq_col = "chisq.scaled", use_swain = FALSE,
                                   fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"))
    expect_equal(p_scaled$rmsea.robust, p_raw$rmsea.robust, tolerance = 1e-12)
    expect_equal(p_scaled$cfi.robust, p_raw$cfi.robust, tolerance = 1e-12)
    expect_equal(p_scaled$tli.robust, p_raw$tli.robust, tolerance = 1e-12)
})

test_that("robust RMSEA does not require baseline statistics", {
    x <- robust_stage_d_fixture()
    x$baseline.chisq <- NULL
    x$baseline.df <- NULL
    x$baseline.chisq.scaled <- NULL
    x$baseline.df.scaled <- NULL
    x$baseline.chisq.scaling.factor <- NULL

    p <- pool_cluster_chisq(x, fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"),
                            use_swain = FALSE)
    expect_equal(p$rmsea.robust, sqrt(116 / 9000), tolerance = 1e-12)
    expect_true(is.na(p$cfi.robust))
    expect_true(is.na(p$tli.robust))
    expect_match(attr(p, "fit_index_notes")[["cfi.robust"]], "baseline chi-square")
    expect_match(attr(p, "fit_index_notes")[["tli.robust"]], "baseline chi-square")
})

test_that("robust CFI/TLI never use a smaller baseline cohort", {
    x <- robust_stage_d_fixture()
    x$baseline.chisq[2] <- NA_real_
    p <- pool_cluster_chisq(x, fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"),
                            use_swain = FALSE)
    # Robust RMSEA follows the fixed target cohort (both target rows); the
    # incremental indices cannot silently drop B from the baseline side.
    expect_equal(p$rmsea.robust, sqrt(2 * 58 / (30 * 300)), tolerance = 1e-12)
    expect_true(is.na(p$cfi.robust))
    expect_true(is.na(p$tli.robust))
    expect_match(attr(p, "fit_index_notes")[["cfi.robust"]], "finite and nonnegative")
})

test_that("supported original ML-family estimators and robust tests are explicit", {
    for (est in c("ML", "MLM", "MLR")) {
        x <- robust_stage_d_fixture()
        prov <- attr(x, "provenance")
        for (i in seq_along(prov)) prov[[i]]$estimator <- est
        attr(x, "provenance") <- prov
        p <- pool_cluster_chisq(x, fit_indices = "rmsea.robust", use_swain = FALSE)
        expect_false(is.na(p$rmsea.robust))
    }
    for (test in c("satorra.bentler", "yuan.bentler", "yuan.bentler.mplus")) {
        x <- robust_stage_d_fixture()
        prov <- attr(x, "provenance")
        for (i in seq_along(prov)) prov[[i]]$test <- paste("standard", test, sep = ",")
        attr(x, "provenance") <- prov
        p <- pool_cluster_chisq(x, fit_indices = "rmsea.robust", use_swain = FALSE)
        expect_false(is.na(p$rmsea.robust))
    }
})

test_that("unsupported robust provenance returns NA with diagnostics", {
    cases <- list(
        list(field = "estimator.effective", value = "GLS", pattern = "Effective estimator"),
        list(field = "estimator", value = "WLSMV", pattern = "Original estimator"),
        list(field = "test", value = "standard,scaled.shifted", pattern = "not supported"),
        list(field = "test", value = "standard,mean.var.adjusted", pattern = "not supported"),
        list(field = "missing", value = "ml", pattern = "Missing-data"),
        list(field = "missing", value = "fiml.x", pattern = "Missing-data"),
        list(field = "categorical", value = "TRUE", pattern = "Categorical"),
        list(field = "likelihood", value = "unknown", pattern = "likelihood")
    )
    for (case in cases) {
        x <- robust_stage_d_fixture()
        prov <- attr(x, "provenance")
        for (i in seq_along(prov)) prov[[i]][[case$field]] <- case$value
        attr(x, "provenance") <- prov
        # Raw pooling bypasses the separate scaled-pooling guard so this loop
        # specifically retains coverage of Stage D robust-index eligibility.
        chisq_col <- if (case$field == "test") "chisq" else NULL
        p <- pool_cluster_chisq(x, chisq_col = chisq_col,
            fit_indices = "rmsea.robust", use_swain = FALSE)
        expect_true(is.na(p$rmsea.robust), info = case$field)
        expect_match(attr(p, "fit_index_notes")[["rmsea.robust"]], case$pattern)
    }
})

test_that("mixed robust provenance across included clusters is rejected", {
    x <- robust_stage_d_fixture()
    prov <- attr(x, "provenance")
    prov[[2]]$test <- "standard,satorra.bentler"
    attr(x, "provenance") <- prov
    p <- pool_cluster_chisq(x, chisq_col = "chisq",
                            fit_indices = "rmsea.robust", use_swain = FALSE)
    expect_true(is.na(p$rmsea.robust))
    expect_match(attr(p, "fit_index_notes")[["rmsea.robust"]], "differs across included clusters")
})

test_that("named robust provenance follows cluster IDs after row reordering/subsetting", {
    x <- robust_stage_d_fixture()
    provenance <- attr(x, "provenance")
    provenance[["A"]]$estimator.effective <- "GLS"
    attr(x, "provenance") <- provenance
    x <- x[2:1, , drop = FALSE]
    x <- x[1, , drop = FALSE] # cluster B remains eligible; provenance A must not be used

    p <- pool_cluster_chisq(x, fit_indices = "rmsea.robust", use_swain = FALSE)
    expect_true(is.finite(p$rmsea.robust))
})

test_that("named robust provenance cannot fall back to positions for missing IDs", {
    x <- robust_stage_d_fixture()
    provenance <- attr(x, "provenance")
    attr(x, "provenance") <- list(A = provenance[["A"]], C = provenance[["B"]])

    p <- pool_cluster_chisq(x, chisq_col = "chisq",
                            fit_indices = c("rmsea.robust", "cfi.robust"),
                            use_swain = FALSE)
    expect_true(is.na(p$rmsea.robust))
    expect_true(is.na(p$cfi.robust))
    notes <- attr(p, "fit_index_notes")
    expect_match(notes[["rmsea.robust"]], "missing or ambiguous")
    expect_match(notes[["cfi.robust"]], "missing or ambiguous")
})

test_that("constrained or unknown-constraint robust fits are unavailable", {
    x <- robust_stage_d_fixture()
    attr(x, "constraint") <- "loadings"
    attr(x, "n_constrained") <- 3L
    p <- pool_cluster_chisq(x, fit_indices = "rmsea.robust", use_swain = FALSE)
    expect_true(is.na(p$rmsea.robust))
    expect_match(attr(p, "fit_index_notes")[["rmsea.robust"]], "configural")

    attr(x, "constraint") <- NULL
    attr(x, "n_constrained") <- NULL
    p2 <- pool_cluster_chisq(x, fit_indices = "rmsea.robust", use_swain = FALSE)
    expect_true(is.na(p2$rmsea.robust))
    expect_match(attr(p2, "fit_index_notes")[["rmsea.robust"]], "configural")
})

test_that("uncorrected robust indices are unavailable when Swain is effectively selected", {
    x <- robust_stage_d_fixture()
    # Coexisting Swain columns do not prohibit robust indices when disabled.
    x$chisq.swain <- x$chisq * 0.9
    x$chisq.scaled.swain <- x$chisq.scaled * 0.9
    attr(x, "swain_correction") <- TRUE
    p_raw <- pool_cluster_chisq(x, use_swain = FALSE,
                                fit_indices = "rmsea.robust")
    expect_false(is.na(p_raw$rmsea.robust))

    p_swain <- pool_cluster_chisq(x, use_swain = TRUE,
                                  fit_indices = c("rmsea.robust", "cfi.robust"))
    expect_true(is.na(p_swain$rmsea.robust))
    expect_true(is.na(p_swain$cfi.robust))
    expect_match(attr(p_swain, "fit_index_notes")[["rmsea.robust"]], "Robust-plus-Swain")

    # If use_swain=TRUE but no target Swain column exists, raw robust paths work.
    x$chisq.swain <- NULL
    x$chisq.scaled.swain <- NULL
    p_fallback <- pool_cluster_chisq(x, use_swain = TRUE,
                                     fit_indices = "rmsea.robust")
    expect_false(is.na(p_fallback$rmsea.robust))
})

robust_swain_fixture <- function() {
    x <- robust_stage_d_fixture()
    x$chisq.swain <- c(36, 48)
    x$chisq.scaled.swain <- c(36 / 1.2, 48 / 1.5)
    attr(x, "swain_correction") <- TRUE
    x
}

test_that("pooled robust Swain indices correct only the target on its raw scale", {
    x <- robust_swain_fixture()
    indices <- c("rmsea.robust.swain", "cfi.robust.swain")
    for (col in c("chisq", "chisq.scaled")) {
        old <- suppressWarnings(pool_cluster_chisq(x, chisq_col = col, fit_indices = "cfi"))
        p <- suppressWarnings(pool_cluster_chisq(x, chisq_col = col,
            fit_indices = c("cfi", "rmsea.robust", indices)))
        # A = 36 + 48 - (1.2*10 + 1.5*20) = 42.
        # A0 = 120 + 180 - (0.8*30 + 1.1*40) = 232 (no baseline Swain).
        expect_equal(p$rmsea.robust.swain, sqrt(2 * 42 / (30 * 300)), tolerance = 1e-12)
        expect_equal(p$cfi.robust.swain, 1 - 42 / 232, tolerance = 1e-12)
        expect_equal(p[names(old)], old, ignore_attr = TRUE)
        expect_true(is.na(p$rmsea.robust))
        expect_match(attr(p, "fit_index_methods")[["cfi.robust.swain"]], "target-only")
    }
})

test_that("pooled robust Swain indices use exactly the selected omnibus cohort", {
    x <- robust_swain_fixture()
    indices <- c("rmsea.robust.swain", "cfi.robust.swain")
    x$baseline.chisq[2] <- NA_real_
    p <- suppressWarnings(pool_cluster_chisq(x, fit_indices = indices))
    expect_equal(attr(p, "included_clusters"), c("A", "B"))
    expect_equal(p$rmsea.robust.swain, sqrt(2 * 42 / (30 * 300)))
    expect_true(is.na(p$cfi.robust.swain))
    expect_match(attr(p, "fit_index_notes")[["cfi.robust.swain"]], "Baseline")

    x$chisq.scaled.swain[2] <- NA_real_
    expect_warning(p <- pool_cluster_chisq(x, fit_indices = indices), "omitted 1 cluster")
    expect_equal(attr(p, "included_clusters"), "A")
    expect_equal(p$rmsea.robust.swain, sqrt(24 / (10 * 100)))
    expect_equal(p$cfi.robust.swain, 1 - 24 / 96)
})

test_that("pooled robust Swain indices require an effective correction and pure scaling", {
    x <- robust_swain_fixture()
    index <- "rmsea.robust.swain"
    p <- suppressWarnings(pool_cluster_chisq(x, fit_indices = index, use_swain = FALSE))
    expect_true(is.na(p[[index]]))
    expect_match(attr(p, "fit_index_notes")[[index]], "uncorrected column")

    y <- x
    y$chisq.scaled.swain <- NULL
    p <- suppressWarnings(pool_cluster_chisq(y, fit_indices = index, use_swain = TRUE))
    expect_true(is.na(p[[index]]))
    expect_match(attr(p, "swain_fallback_note"), "unavailable")

    y <- x[1L, ]
    y$chisq.scaled <- NULL
    expect_warning(p <- pool_cluster_chisq(y, fit_indices = index, use_swain = FALSE),
                   "Defaulting to 'chisq.scaled.swain'")
    expect_equal(p[[index]], sqrt(24 / (10 * 100)))

    y <- x[1L, ]
    y$df.scaled <- 9
    p <- pool_cluster_chisq(y, fit_indices = index)
    expect_true(is.na(p[[index]]))
    expect_match(attr(p, "fit_index_notes")[[index]], "original target df")
    y$df.scaled <- y$df
    y$chisq.scaled <- y$chisq.scaled + 1
    p <- pool_cluster_chisq(y, fit_indices = index)
    expect_true(is.na(p[[index]]))
    expect_match(attr(p, "fit_index_notes")[[index]], "local scaling factor")
    y$chisq <- NA_real_
    p <- pool_cluster_chisq(y, fit_indices = index)
    expect_equal(p[[index]], sqrt(24 / (10 * 100)))

    y$chisq <- x$chisq[1L]
    provenance <- attr(y, "provenance")
    provenance[["A"]]$missing <- "ml"
    attr(y, "provenance") <- provenance
    p <- pool_cluster_chisq(y, chisq_col = "chisq", fit_indices = index)
    expect_true(is.na(p[[index]]))
    expect_match(attr(p, "fit_index_notes")[[index]], "Missing-data")
})

test_that("scaled robust Swain pooling retains a saturated zero block without raw columns", {
    x <- robust_swain_fixture()
    x$chisq <- x$df <- x$chisq.scaled <- NULL
    x$df.scaled[2] <- x$chisq.scaled.swain[2] <- 0
    x$chisq.scaling.factor[2] <- NA_real_
    index <- "rmsea.robust.swain"
    p <- suppressWarnings(pool_cluster_chisq(x, fit_indices = index))
    expect_equal(attr(p, "included_clusters"), c("A", "B"))
    expect_equal(p[[index]], sqrt(2 * 24 / (10 * 300)))
})

test_that("real Satorra-Bentler Swain RMSEA agrees with the local one-cluster result", {
    set.seed(473)
    n <- 360L
    f <- rnorm(n)
    e <- rnorm(n)
    d <- data.frame(
        cluster = rep(1:2, each = n / 2),
        y1 = f + e + rnorm(n, sd = .6),
        y2 = .8 * f + 1.2 * e + rnorm(n, sd = .6),
        y3 = .7 * f + rnorm(n),
        y4 = .9 * f + rnorm(n)
    )
    x <- cluster_fit(
        d, cluster = "cluster", model = "f =~ y1 + y2 + y3 + y4",
        estimator = "MLM", swain_correction = TRUE,
        fit_measures = c("rmsea.robust", "cfi.robust"), warn = FALSE
    )
    indices <- c("rmsea.robust.swain", "cfi.robust.swain")
    p <- pool_cluster_chisq(x, clusters = 1, fit_indices = indices)
    expect_gt(x$rmsea.robust.swain[1], 0)
    expect_equal(p$rmsea.robust.swain, x$rmsea.robust.swain[1], tolerance = 1e-12)
    expect_lt(p$rmsea.robust.swain, x$rmsea.robust[1])
    expect_match(attr(p, "fit_index_methods")[["rmsea.robust.swain"]], "satorra.bentler")

    pooled <- pool_cluster_chisq(x, fit_indices = indices)
    a <- sum(x$chisq.swain - x$chisq.scaling.factor * x$df)
    a0 <- sum(x$baseline.chisq - x$baseline.chisq.scaling.factor * x$baseline.df)
    expect_equal(pooled$cfi.robust.swain, 1 - a / a0, tolerance = 1e-12)

    default <- cluster_fit(
        d, cluster = "cluster", model = "f =~ y1 + y2 + y3 + y4",
        estimator = "MLM", swain_correction = TRUE, warn = FALSE
    )
    expect_false(any(c("chisq", "df", "baseline.chisq") %in% names(default)))
    pooled_default <- pool_cluster_chisq(default, fit_indices = indices)
    expect_equal(pooled_default$rmsea.robust.swain, pooled$rmsea.robust.swain)
    expect_true(is.na(pooled_default$cfi.robust.swain))
    expect_match(attr(pooled_default, "fit_index_notes")[["cfi.robust.swain"]],
                 'fit_measures = "cfi.robust"', fixed = TRUE)
})

test_that("saturated target and baseline blocks contribute zero bias", {
    x <- robust_stage_d_fixture()
    x$chisq <- c(0, 60)
    x$df <- c(0, 20)
    x$chisq.scaled <- c(0, 60 / 1.5)
    x$chisq.scaling.factor <- c(NA_real_, 1.5)
    x$baseline.chisq <- c(0, 180)
    x$baseline.df <- c(0, 40)
    x$baseline.chisq.scaled <- c(0, 180 / 1.1)
    x$baseline.df.scaled <- c(0, 40)
    x$baseline.chisq.scaling.factor <- c(NA_real_, 1.1)

    p <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE,
                            fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"))
    # Target bias=30, A=30; baseline bias=44, A0=136; D=20,D0=40,E=300,J=2.
    expect_equal(p$rmsea.robust, sqrt(2 * 30 / (20 * 300)), tolerance = 1e-12)
    expect_equal(p$cfi.robust, 1 - 30 / 136, tolerance = 1e-12)
    expect_equal(p$tli.robust, 1 - (30 / 20) / (136 / 40), tolerance = 1e-12)

    # All-target-saturated: robust CFI is defined from the boundary rule,
    # while RMSEA and TLI have zero target df and are unavailable.
    x$chisq <- c(0, 0); x$df <- c(0, 0)
    x$chisq.scaled <- c(0, 0); x$chisq.scaling.factor <- c(NA_real_, NA_real_)
    p2 <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE,
                             fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"))
    expect_true(is.na(p2$rmsea.robust))
    expect_equal(p2$cfi.robust, 1)
    expect_true(is.na(p2$tli.robust))

    # All baseline blocks saturated: baseline bias/excess and D0 are zero.
    x <- robust_stage_d_fixture()
    x$baseline.chisq <- c(0, 0)
    x$baseline.df <- c(0, 0)
    x$baseline.chisq.scaled <- c(0, 0)
    x$baseline.df.scaled <- c(0, 0)
    x$baseline.chisq.scaling.factor <- c(NA_real_, NA_real_)
    p3 <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE,
                             fit_indices = c("cfi.robust", "tli.robust"))
    expect_equal(p3$cfi.robust, 0)
    expect_true(is.na(p3$tli.robust))
})

test_that("invalid robust factors and zero-df nonzero blocks are NA with notes", {
    x <- robust_stage_d_fixture()
    x$chisq.scaling.factor[2] <- NA_real_
    # Default scaled pooling can still produce its omnibus from cluster A,
    # but robust RMSEA must not silently use only that smaller cohort.
    p_scaled <- pool_cluster_chisq(x, fit_indices = "rmsea.robust", use_swain = FALSE)
    expect_true(is.na(p_scaled$rmsea.robust))
    expect_match(attr(p_scaled, "fit_index_notes")[["rmsea.robust"]], "nonsaturated")

    # Selecting raw chisq also retains B; the same unavailable robust result
    # must be reported rather than excluding B.
    p <- pool_cluster_chisq(x, chisq_col = "chisq",
                            fit_indices = "rmsea.robust", use_swain = FALSE)
    expect_true(is.na(p$rmsea.robust))
    expect_match(attr(p, "fit_index_notes")[["rmsea.robust"]], "nonsaturated")

    x <- robust_stage_d_fixture()
    x$df[1] <- 0
    x$chisq[1] <- 4
    p2 <- pool_cluster_chisq(x, fit_indices = "rmsea.robust", use_swain = FALSE)
    expect_true(is.na(p2$rmsea.robust))
    expect_match(attr(p2, "fit_index_notes")[["rmsea.robust"]], "zero-df")
})

test_that("robust RMSEA validates n_j and effective sample size per cluster", {
    x <- robust_stage_d_fixture()
    x$n_j[1] <- 1
    p <- pool_cluster_chisq(x, fit_indices = "rmsea.robust", use_swain = FALSE)
    expect_true(is.na(p$rmsea.robust))
    expect_match(attr(p, "fit_index_notes")[["rmsea.robust"]], "n_j - 1")
})

test_that("robust indices reject malformed sample size columns", {
    x <- robust_stage_d_fixture()
    indices <- c("rmsea.robust", "cfi.robust", "tli.robust")
    for (bad_n in list(as.complex(x$n_j), matrix(x$n_j, ncol = 1L))) {
        x$n_j <- bad_n
        expect_warning(p <- pool_cluster_chisq(x, fit_indices = indices, use_swain = FALSE),
                       "not constant")
        for (index in indices) {
            expect_identical(p[[index]], NA_real_)
            expect_match(attr(p, "fit_index_notes")[[index]], "n_j")
        }
    }
})

test_that("robust pooled boundary rules preserve negative target excess and TLI", {
    x <- robust_stage_d_fixture()
    # Set target raw T below the target bias by 10; baseline remains positive.
    x$chisq <- c(1, 1)
    x$chisq.scaled <- c(1 / 1.2, 1 / 1.5)
    p <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE,
                            fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"))
    expect_equal(p$rmsea.robust, 0)
    expect_equal(p$cfi.robust, 1)
    expected_tli <- 1 - ((2 - 42) / 30) / (232 / 70)
    expect_equal(p$tli.robust, expected_tli, tolerance = 1e-12)
    expect_gt(p$tli.robust, 1)

    x$baseline.chisq <- c(20, 20)
    p2 <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE,
                             fit_indices = "tli.robust")
    expect_true(is.na(p2$tli.robust))
    expect_match(attr(p2, "fit_index_notes")[["tli.robust"]], "baseline bias-adjusted excess ratio")
})

test_that("robust selected-statistic RMSEA and LRT paths remain separate", {
    x <- robust_stage_d_fixture()
    pooled_before <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE)
    p <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE,
                            fit_indices = "rmsea.robust")
    expect_equal(p$rmsea, pooled_before$rmsea)

    lrt <- data.frame(cluster = 1:5, n_j = rep(40, 5), chisq.diff = rep(8, 5),
                      df.diff = rep(1, 5))
    class(lrt) <- c("cluster_lrt", "data.frame")
    attr(lrt, "likelihood") <- "wishart"
    expect_error(pool_cluster_chisq(lrt, fit_indices = "rmsea.robust"),
                 "not supported for cluster_lrt")
    expect_equal(pool_cluster_chisq(lrt)$rmsea, sqrt(35 / 975), tolerance = 1e-12)
})

test_that("real MLR cluster fits retain provenance and match independent bias arithmetic", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(471)
    J <- 3L
    n_per <- 240L
    N <- J * n_per
    f <- rnorm(N)
    d <- data.frame(
        cluster = rep(seq_len(J), each = n_per),
        y1 = f + rnorm(N), y2 = 0.8 * f + rnorm(N),
        y3 = 0.7 * f + rnorm(N), y4 = 0.9 * f + rnorm(N)
    )
    fit <- cluster_fit(
        d, cluster = "cluster", model = "f =~ y1 + y2 + y3 + y4",
        estimator = "MLR",
        fit_measures = c("chisq", "df", "cfi", "tli", "srmr"),
        swain_correction = FALSE, warn = FALSE
    )
    provenance <- attr(fit, "provenance")
    expect_setequal(names(provenance), as.character(seq_len(J)))
    expect_true(all(vapply(provenance, function(p) p$estimator == "MLR" &&
        p$estimator.effective == "ML" &&
        grepl("yuan.bentler.mplus", p$test), logical(1))))

    pooled <- pool_cluster_chisq(
        fit, fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"),
        use_swain = FALSE
    )
    # Independent reconstruction from the retained raw statistics and each
    # side's own overall factor (no package robust helper is used here).
    A <- sum(fit$chisq - fit$chisq.scaling.factor * fit$df)
    A0 <- sum(fit$baseline.chisq -
        fit$baseline.chisq.scaling.factor * fit$baseline.df)
    D <- sum(fit$df)
    D0 <- sum(fit$baseline.df)
    N_eff <- sum(fit$n_j) - nrow(fit)
    expected_rmsea <- sqrt(nrow(fit) * max(A, 0) / (D * N_eff))
    expected_cfi <- 1 - max(A, 0) / max(A, A0, 0)
    expected_tli <- 1 - (A / D) / (A0 / D0)

    expect_equal(pooled$rmsea.robust, expected_rmsea, tolerance = 1e-12)
    expect_equal(pooled$cfi.robust, expected_cfi, tolerance = 1e-12)
    expect_equal(pooled$tli.robust, expected_tli, tolerance = 1e-12)
    expect_match(attr(pooled, "fit_index_methods")[["rmsea.robust"]], "mean-bias")
})

test_that("requesting per-cluster rmsea.robust collects its raw dependencies without a baseline", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(472)
    n_per <- 160L
    f <- rnorm(3L * n_per)
    d <- data.frame(
        cluster = rep(1:3, each = n_per),
        y1 = f + rnorm(length(f)), y2 = 0.8 * f + rnorm(length(f)),
        y3 = 0.7 * f + rnorm(length(f)), y4 = 0.9 * f + rnorm(length(f))
    )
    fit <- cluster_fit(
        d, cluster = "cluster", model = "f =~ y1 + y2 + y3 + y4",
        estimator = "MLR", fit_measures = "rmsea.robust",
        swain_correction = FALSE, warn = FALSE
    )
    expect_true(all(c("chisq", "df", "chisq.scaling.factor") %in% names(fit)))
    expect_false(any(grepl("^baseline", names(fit))))
    pooled <- pool_cluster_chisq(fit, fit_indices = "rmsea.robust", use_swain = FALSE)
    expect_true(is.finite(pooled$rmsea.robust))
})

test_that("normal-likelihood robust pooling agrees with a lavaan multigroup oracle", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(471)
    J <- 3L
    n_per <- 240L
    N <- J * n_per
    f <- rnorm(N)
    d <- data.frame(
        cluster = rep(seq_len(J), each = n_per),
        y1 = f + rnorm(N), y2 = 0.8 * f + rnorm(N),
        y3 = 0.7 * f + rnorm(N), y4 = 0.9 * f + rnorm(N)
    )
    model <- "f =~ y1 + y2 + y3 + y4"
    cluster_res <- cluster_fit(
        d, cluster = "cluster", model = model, estimator = "MLR",
        likelihood = "normal",
        fit_measures = c("chisq", "df", "cfi", "tli"),
        swain_correction = FALSE, warn = FALSE
    )
    pooled <- pool_cluster_chisq(
        cluster_res,
        fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"),
        use_swain = FALSE
    )

    mg <- lavaan::cfa(
        model, data = d, group = "cluster", estimator = "MLR",
        likelihood = "normal", warn = FALSE
    )
    oracle <- lavaan::fitMeasures(
        mg, c("chisq", "chisq.scaled", "df", "baseline.chisq", "baseline.df",
              "cfi.robust", "tli.robust", "rmsea.robust")
    )

    # Normal likelihood aligns the statistic convention; the configural
    # independent-group target and baseline statistics are additive.
    expect_equal(pooled$chisq.scaled, oracle[["chisq.scaled"]], tolerance = 1e-5)
    expect_equal(pooled$df, oracle[["df"]])
    expect_equal(sum(cluster_res$baseline.chisq), oracle[["baseline.chisq"]],
                 tolerance = 1e-8)
    expect_equal(sum(cluster_res$baseline.df), oracle[["baseline.df"]])
    # lavaan's single multigroup robust correction and the package's explicit
    # sum of per-group mean-bias terms coincide for this supported fixture.
    expect_equal(pooled$cfi.robust, oracle[["cfi.robust"]], tolerance = 1e-7)
    expect_equal(pooled$tli.robust, oracle[["tli.robust"]], tolerance = 1e-7)
    expect_equal(pooled$rmsea.robust, oracle[["rmsea.robust"]], tolerance = 1e-6)
})

test_that("shifted robust tests reject scaled pooling with guidance", {
    for (shifted in c("standard,scaled.shifted", "standard,mean.var.adjusted")) {
        x <- robust_stage_d_fixture()
        prov <- attr(x, "provenance")
        for (i in seq_along(prov)) prov[[i]]$test <- shifted
        attr(x, "provenance") <- prov
        expect_error(
            pool_cluster_chisq(x, use_swain = FALSE),
            "Scaled pooling is not supported"
        )
        # The unscaled column remains available for explicit raw pooling.
        p <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE)
        expect_true(is.finite(p$chisq))
    }
})
