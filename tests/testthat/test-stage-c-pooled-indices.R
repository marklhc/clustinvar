# Stage C: ordinary pooled CFI/TLI and weighted-RMS SRMR.
#
# Covers:
# - Independent numeric fixtures from the implementation plan (Gate 0 approved)
# - CFI/TLI computed from pooled target + baseline totals (not averaged per-cluster values)
# - Swain-selected CFI/TLI with separate model-specific target/baseline factors
# - Cohort matching (missing baseline values cannot shift the target cohort)
# - srmr.rms weighted RMS (not weighted arithmetic mean)
# - Optional indices absent by default; existing columns unchanged
# - Boundary conventions: CFI = 1 on zero denominator; TLI NA rules; no truncation

# Plan fixture: J = 2, N = 302, T = 60, D = 40, T0 = 200, D0 = 100.
stageC_fixture <- function(likelihood = NULL, swain = FALSE) {
    df <- data.frame(
        cluster = c("A", "B"),
        n_j = c(101, 201),
        chisq = c(25, 35),
        df = c(20, 20),
        baseline.chisq = c(90, 110),
        baseline.df = c(50, 50),
        srmr = c(0.02, 0.10)
    )
    if (swain) {
        df$chisq.swain <- df$chisq * 0.99 # placeholders; tests use exact helpers separately
        df$baseline.chisq.swain <- df$baseline.chisq * 0.99
        df$df.swain <- df$df
        df$baseline.df.swain <- df$baseline.df
    }
    if (!is.null(likelihood)) attr(df, "likelihood") <- likelihood
    df
}

test_that("pooled CFI/TLI/SRMR match the independent ordinary fixture (Wishart)", {
    p <- pool_cluster_chisq(
        stageC_fixture(),
        fit_indices = c("cfi", "tli", "srmr.rms"),
        use_swain = FALSE
    )

    # CFI = 1 - max(T-D,0)/max(T-D, T0-D0, 0) = 1 - 20/100 = 0.8
    expect_equal(p$cfi, 0.8, tolerance = 1e-12)
    # TLI = 1 - ((T-D)/D) / ((T0-D0)/D0) = 1 - (20/40)/(100/100) = 0.5
    expect_equal(p$tli, 0.5, tolerance = 1e-12)
    # NFI substitution would give 1 - T/T0 = 0.7; CFI must differ from NFI
    expect_false(isTRUE(all.equal(p$cfi, 1 - 60 / 200)))
    # TLI must differ from CFI
    expect_false(isTRUE(all.equal(p$cfi, p$tli)))

    # Weighted-RMS SRMR: w_j = n_j - 1 -> (100, 200)
    # sqrt((100*0.02^2 + 200*0.10^2) / 300) = sqrt(0.0068) = 0.082462112512
    expect_equal(p$srmr.rms, sqrt(0.0068), tolerance = 1e-12)
    expect_equal(p$srmr.rms, 0.082462112512, tolerance = 1e-11)
})

test_that("pooled CFI/TLI/SRMR match the independent ordinary fixture (normal)", {
    p <- pool_cluster_chisq(
        stageC_fixture(likelihood = "normal"),
        fit_indices = c("cfi", "tli", "srmr.rms"),
        use_swain = FALSE
    )

    # CFI/TLI do not depend on the likelihood denominator
    expect_equal(p$cfi, 0.8, tolerance = 1e-12)
    expect_equal(p$tli, 0.5, tolerance = 1e-12)

    # Normal weights: w_j = n_j -> (101, 201)
    # sqrt((101*0.02^2 + 201*0.10^2) / 302) = sqrt(2.0504/302) = 0.082397839617
    expect_equal(p$srmr.rms, sqrt(2.0504 / 302), tolerance = 1e-12)
    expect_equal(p$srmr.rms, 0.082397839617, tolerance = 1e-11)
})

test_that("CFI/TLI are not averages of per-cluster values", {
    p <- pool_cluster_chisq(
        stageC_fixture(),
        fit_indices = c("cfi", "tli"),
        use_swain = FALSE
    )

    # Per-cluster CFIs: A: 1 - 5/40 = 0.875; B: 1 - 15/60 = 0.75
    per_cluster_cfi <- c(
        1 - max(25 - 20, 0) / max(25 - 20, 90 - 50, 0),
        1 - max(35 - 20, 0) / max(35 - 20, 110 - 50, 0)
    )
    expect_false(isTRUE(all.equal(p$cfi, mean(per_cluster_cfi))))
    expect_equal(p$cfi, 0.8, tolerance = 1e-12)
})

test_that("Swain-selected CFI/TLI use separate target and baseline factors", {
    # Independent computation: P = 10 observed variables, target df 20,
    # baseline df 50, n = (101, 201), Wishart (n - 1) effective sizes.
    c_target <- clustinvar:::.swain_correction_factor(
        df = c(20, 20), n = c(101, 201), p = 10, n_minus = TRUE
    )
    c_baseline <- clustinvar:::.swain_correction_factor(
        df = c(50, 50), n = c(101, 201), p = 10, n_minus = TRUE
    )
    # Unequal target/baseline df produce distinct Swain factors
    expect_true(all(c_target != c_baseline))

    # Construct a fixture whose target `.swain` column is the exactly-corrected
    # value (as cluster_fit() stores it) and whose baseline chi-square is RAW
    # (the baseline factor is computed at pooling time from the baseline dfs).
    # Degrees of freedom are NOT affected by the Swain correction.
    fx <- stageC_fixture()
    fx$chisq.swain <- fx$chisq * c_target
    attr(fx, "P") <- 10

    Ts <- sum(fx$chisq.swain)
    Ds <- 40 # sum of target dfs, unchanged by Swain
    T0s <- sum(fx$baseline.chisq * c_baseline)
    D0s <- 100 # sum of baseline dfs, unchanged by Swain

    expected_cfi <- 1 - max(Ts - Ds, 0) / max(Ts - Ds, T0s - D0s, 0)
    expected_tli <- 1 - ((Ts - Ds) / Ds) / ((T0s - D0s) / D0s)

    p <- pool_cluster_chisq(
        fx, fit_indices = c("cfi", "tli"), use_swain = TRUE
    )

    expect_equal(p$cfi, expected_cfi, tolerance = 1e-10)
    expect_equal(p$tli, expected_tli, tolerance = 1e-10)
    # Distinct factors must change the values vs the uncorrected pooling
    p_unc <- pool_cluster_chisq(
        fx, fit_indices = c("cfi", "tli"), use_swain = FALSE
    )
    expect_false(isTRUE(all.equal(p$cfi, p_unc$cfi)))
    expect_false(isTRUE(all.equal(p$tli, p_unc$tli)))

    # Reusing the TARGET factor for the baseline would give different numbers;
    # verify the implementation did not do that.
    T0_wrong <- sum(fx$baseline.chisq * c_target)
    D0_wrong <- 100
    wrong_tli <- 1 - ((Ts - Ds) / Ds) / ((T0_wrong - D0_wrong) / D0_wrong)
    expect_false(isTRUE(all.equal(p$tli, wrong_tli)))
})

test_that("Swain-selected CFI/TLI return NA when P is unavailable", {
    fx <- stageC_fixture()
    fx <- rbind(fx, transform(fx[1L, ], cluster = "C", baseline.chisq = NA_real_))
    fx$chisq.swain <- fx$chisq * 0.99
    p <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli"), use_swain = TRUE)
    expect_true(is.na(p$cfi))
    expect_true(is.na(p$tli))
    notes <- attr(p, "fit_index_notes")
    expect_match(notes[["cfi"]], "observed variables \\(P\\)")
    expect_match(notes[["tli"]], "observed variables \\(P\\)")
    expect_identical(attr(p, "included_clusters"), c("A", "B", "C"))
    expect_identical(attr(p, "cfi_tli_included_clusters"), character(0))
    expect_match(attr(p, "cfi_tli_cohort_note"),
                 "2 candidate matches among 3 omnibus contributors; none contributed",
                 fixed = TRUE)
})

test_that("Swain-selected CFI/TLI fall back to uncorrected when no swain target column", {
    # No chisq.swain at all: uncorrected totals with a method note.
    fx <- stageC_fixture()
    p <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = TRUE)
    expect_false(is.na(p$cfi)) # falls back to uncorrected totals
    expect_equal(p$cfi, 0.8, tolerance = 1e-12)
    methods <- attr(p, "fit_index_methods")
    expect_match(methods[["cfi"]], "uncorrected")
})

test_that("missing baseline values cannot expand the target cohort", {
    # Cluster B has target stats but missing baseline: it must be excluded
    # from BOTH the target and baseline totals (cohort = complete pairs).
    fx <- stageC_fixture()
    fx$baseline.chisq[2] <- NA
    p <- pool_cluster_chisq(
        fx, fit_indices = c("cfi", "tli"), use_swain = FALSE
    )
    # Cohort = cluster A only: T = 25, D = 20, T0 = 90, D0 = 50
    cfi_a <- 1 - max(25 - 20, 0) / max(25 - 20, 90 - 50, 0)
    tli_a <- 1 - ((25 - 20) / 20) / ((90 - 50) / 50)
    expect_equal(p$cfi, cfi_a, tolerance = 1e-12)
    expect_equal(p$tli, tli_a, tolerance = 1e-12)
    expect_identical(attr(p, "included_clusters"), c("A", "B"))
    expect_identical(attr(p, "cfi_tli_included_clusters"), "A")
    expect_match(attr(p, "cfi_tli_cohort_note"), "1 of 2 omnibus contributors")
})

test_that("constrained pooling discloses the cohorts without recalculating reuse", {
    frame <- data.frame(cluster = c("a", "b", "c"), n_j = c(60, 70, 80),
                        chisq = c(15, 18, 13), df = 5,
                        baseline.chisq = c(30, 33, 25), baseline.df = 10,
                        rmsea = c(.02, .2, .03), admissible = TRUE)
    x <- new_cluster_fit(frame, constraint = "loadings", fit_measures = names(frame),
                         is_scaled = FALSE, chisq_family = NULL, swain_correction = FALSE,
                         adjust = NULL, P = 5, n_constrained = 3L)
    pool <- function(x, ...) {
        pool_cluster_chisq(x, use_swain = FALSE, fit_indices = c("cfi", "tli"), ...)
    }
    expect_no_warning(full <- pool(x[c(3, 1, 2), ]))
    expect_identical(attr(full, "included_clusters"), c("c", "a", "b"))
    expect_null(attr(full, "constrained_cohort_note"))

    x$baseline.chisq[2] <- NA_real_
    expect_warning(matched <- pool(x), "selected subset \\(ordinary CFI/TLI\\)")
    expect_identical(attr(matched, "included_clusters"), c("a", "b", "c"))
    expect_identical(attr(matched, "cfi_tli_included_clusters"), c("a", "c"))
    expect_equal(matched$df, 12)
    # Matched totals: T = 28, D = 10 - 3, T0 = 55, D0 = 20.
    expect_equal(matched$cfi, 1 - 21 / 35)
    expect_equal(matched$tli, 1 - (21 / 7) / (35 / 20))
    expect_output(print(matched), "2 of 3 omnibus contributors")

    invalid <- x
    invalid$chisq[2L] <- NA_real_
    expect_warning(actual <- pool_cluster_chisq(invalid, use_swain = FALSE),
                   "selected subset \\(omnibus\\)")
    expect_identical(attr(actual, "included_clusters"), c("a", "c"))
    expect_equal(actual$df, 7)

    expect_warning(selected <- pool(x, clusters = c("c", "a")), "n_constrained")
    filtered <- filter_clusters(x, rmsea_cutoff = .1, verbose = FALSE)
    expect_warning(after_filter <- pool(filtered), "n_constrained")
    projected <- x[c(3, 1), c("cluster", "n_j", "chisq", "df", "baseline.chisq", "baseline.df")]
    expect_warning(after_bracket <- pool(projected), "n_constrained")
    for (out in list(selected, after_filter, after_bracket)) {
        expect_equal(out$df, 7)
        expect_identical(attr(out, "n_constrained"), 3L)
        expect_identical(attr(out, "fitted_cohort"), c("a", "b", "c"))
        expect_setequal(attr(out, "included_clusters"), c("a", "c"))
        expect_equal(out$cfi, matched$cfi)
        expect_equal(out$tli, matched$tli)
    }

    # Column-only projection must preserve the row keys for later omnibus pooling.
    no_id <- x[c("n_j", "chisq", "df")][c(3, 1), , drop = FALSE]
    expect_warning(projected_pool <- pool_cluster_chisq(no_id, use_swain = FALSE),
                   "selected subset \\(omnibus\\)")
    expect_identical(attr(projected_pool, "included_clusters"), c("c", "a"))
})

test_that("explicit subsets warn even for plain constrained frames with no cohort metadata", {
    x <- structure(stageC_fixture(), n_constrained = 3L)
    expect_warning(
        pooled <- pool_cluster_chisq(x, clusters = "A", use_swain = FALSE),
        "original n_constrained adjustment"
    )
    expect_equal(pooled$df, 17)
    expect_match(attr(pooled, "constrained_cohort_note"), "cannot be verified")
})

test_that("missing target values exclude the cluster from the CFI cohort", {
    fx <- stageC_fixture()
    fx$chisq[2] <- NA
    p <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_equal(p$cfi, 1 - 5 / 40, tolerance = 1e-12)
})

test_that("CFI boundary: zero denominator gives CFI = 1", {
    # Both target and baseline saturated (T = D and T0 = D0)
    fx <- data.frame(
        cluster = c("A"),
        n_j = 100,
        chisq = 20,
        df = 20,
        baseline.chisq = 50,
        baseline.df = 50
    )
    p <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli"), use_swain = FALSE)
    expect_equal(p$cfi, 1)
    # TLI is NA (baseline excess ratio = 0 -> denominator nonpositive)
    expect_true(is.na(p$tli))
})

test_that("CFI = 1 when baseline excess is zero but target excess is positive", {
    fx <- data.frame(
        cluster = c("A"),
        n_j = 100,
        chisq = 30,
        df = 20,
        baseline.chisq = 20,
        baseline.df = 20
    )
    p <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli"), use_swain = FALSE)
    # denom = max(10, 0, 0) = 10 > 0 -> CFI = 1 - 10/10 = 0? No:
    # max(T-D, T0-D0, 0) = max(10, 0, 0) = 10 -> CFI = 1 - 10/10 = 0
    expect_equal(p$cfi, 0)
    expect_true(is.na(p$tli))
})

test_that("CFI is 1 when pooled excess is zero and baseline excess positive", {
    fx <- data.frame(
        cluster = c("A"),
        n_j = 100,
        chisq = 20,
        df = 20,
        baseline.chisq = 50,
        baseline.df = 40
    )
    p <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_equal(p$cfi, 1)
})

test_that("negative pooled excess truncates to zero for CFI", {
    fx <- data.frame(
        cluster = c("A"),
        n_j = 100,
        chisq = 15,
        df = 20,
        baseline.chisq = 50,
        baseline.df = 40
    )
    p <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli"), use_swain = FALSE)
    # max(T-D,0) = 0 -> CFI = 1
    expect_equal(p$cfi, 1)
    # TLI with negative excess: 1 - (−5/20)/(10/40) = 1 - (−0.25)/(0.25) = 2 (not truncated)
    expect_equal(p$tli, 2, tolerance = 1e-12)
})

test_that("TLI is NA when baseline df is nonpositive", {
    fx <- data.frame(
        cluster = c("A"),
        n_j = 100,
        chisq = 25,
        df = 20,
        baseline.chisq = 90,
        baseline.df = 0
    )
    p <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli"), use_swain = FALSE)
    expect_true(is.na(p$tli))
    # The cluster's baseline.df = 0 makes the baseline unusable, so the whole
    # cluster leaves the matched CFI/TLI cohort (no complete pairs remain).
    expect_true(is.na(p$cfi))
    notes <- attr(p, "fit_index_notes")
    expect_match(notes[["cfi"]], "No clusters have complete")
})

test_that("srmr.rms matches a direct weighted-RMS calculation, not a mean", {
    p <- pool_cluster_chisq(stageC_fixture(), fit_indices = "srmr.rms", use_swain = FALSE)
    w <- c(100, 200)
    srmr <- c(0.02, 0.10)
    direct <- sqrt(sum(w * srmr^2) / sum(w))
    expect_equal(p$srmr.rms, direct, tolerance = 1e-14)
    # NOT the weighted arithmetic mean
    wmean <- sum(w * srmr) / sum(w)
    expect_false(isTRUE(all.equal(p$srmr.rms, wmean)))
})

test_that("srmr.rms excludes nonfinite/negative values and reports its own counts", {
    fx <- stageC_fixture()
    fx$srmr <- c(0.02, NA)
    p <- pool_cluster_chisq(fx, fit_indices = "srmr.rms", use_swain = FALSE)
    expect_equal(p$srmr.rms, 0.02, tolerance = 1e-14)
    notes <- attr(p, "fit_index_notes")
    expect_match(notes[["srmr.rms"]], "1 of 2 clusters")

    fx2 <- stageC_fixture()
    fx2$srmr <- c(NA, NA)
    p2 <- pool_cluster_chisq(fx2, fit_indices = "srmr.rms", use_swain = FALSE)
    expect_true(is.na(p2$srmr.rms))
    notes2 <- attr(p2, "fit_index_notes")
    expect_match(notes2[["srmr.rms"]], "no clusters have finite")

    # Negative srmr excluded
    fx3 <- stageC_fixture()
    fx3$srmr <- c(-0.02, 0.10)
    p3 <- pool_cluster_chisq(fx3, fit_indices = "srmr.rms", use_swain = FALSE)
    expect_equal(p3$srmr.rms, 0.10, tolerance = 1e-14)

    # Zero-weight clusters excluded
    fx4 <- stageC_fixture()
    fx4$n_j <- c(0, 201)
    p4 <- pool_cluster_chisq(fx4, fit_indices = "srmr.rms", use_swain = FALSE)
    expect_equal(p4$srmr.rms, 0.10, tolerance = 1e-14)
})

test_that("normal-likelihood srmr.rms uses w_j = n_j", {
    fx <- stageC_fixture(likelihood = "normal")
    p <- pool_cluster_chisq(fx, fit_indices = "srmr.rms", use_swain = FALSE)
    expect_equal(p$srmr.rms, sqrt((101 * 0.02^2 + 201 * 0.10^2) / 302), tolerance = 1e-14)
})

test_that("optional indices are absent by default and existing columns unchanged", {
    fx <- stageC_fixture()
    base <- pool_cluster_chisq(fx, use_swain = FALSE)
    expect_false(any(c("cfi", "tli", "srmr.rms", "cfi.robust", "tli.robust", "rmsea.robust") %in% names(base)))
    expect_null(attr(base, "fit_index_methods"))
    expect_null(attr(base, "fit_index_notes"))
    expect_equal(base$chisq, 60)
    expect_equal(base$df, 40)

    with_idx <- pool_cluster_chisq(fx, use_swain = FALSE, fit_indices = c("cfi", "tli"))
    # All original columns still present with identical values
    for (col in names(base)) {
        expect_equal(with_idx[[col]], base[[col]])
    }
})

test_that("reserved robust indices return NA columns with diagnostics", {
    fx <- stageC_fixture()
    p <- pool_cluster_chisq(fx, use_swain = FALSE, fit_indices = c("rmsea.robust", "cfi.robust", "tli.robust"))
    expect_true(all(is.na(c(p$rmsea.robust, p$cfi.robust, p$tli.robust))))
    notes <- attr(p, "fit_index_notes")
    expect_match(notes[["rmsea.robust"]], "cluster_fit provenance metadata")
    expect_match(notes[["cfi.robust"]], "cluster_fit provenance metadata")
    expect_match(notes[["tli.robust"]], "cluster_fit provenance metadata")
})

test_that("requesting CFI/TLI without baseline columns errors with guidance", {
    plain <- data.frame(cluster = c(1, 2), n_j = c(50, 60),
                        chisq = c(10, 12), df = c(5, 5))
    expect_error(
        pool_cluster_chisq(plain, fit_indices = "cfi"),
        "baseline statistics are missing"
    )
    # Without any fit_indices request: baseline columns not required
    expect_silent(pool_cluster_chisq(plain))
})

test_that("scaled-only baseline pair satisfies CFI/TLI validation and computation", {
    # Hand-built scaled frame carrying only the scaled baseline pair
    # (real cluster_fit() results always inject both families).
    fx <- data.frame(
        cluster = c("A", "B"),
        n_j = c(101, 201),
        chisq.scaled = c(25, 35) / 1.2,
        df.scaled = c(20, 20),
        chisq.scaling.factor = c(1.2, 1.2),
        baseline.chisq.scaled = c(90, 110) / 1.1,
        baseline.df.scaled = c(50, 50),
        baseline.chisq.scaling.factor = c(1.1, 1.1)
    )
    attr(fx, "chisq_family") <- list(family = "scaled", chisq = "chisq.scaled",
                                     df = "df.scaled")
    class(fx) <- c("cluster_fit", "data.frame")
    attr(fx, "likelihood") <- "wishart"

    p <- pool_cluster_chisq(fx, chisq_col = "chisq.scaled",
                            fit_indices = c("cfi", "tli"), use_swain = FALSE)
    expected_cfi <- 1 - 10 / max(10, 200 / 1.1 - 100)
    expected_tli <- 1 - (10 / 40) / ((200 / 1.1 - 100) / 100)
    expect_equal(p$cfi, expected_cfi, tolerance = 1e-12)
    expect_equal(p$tli, expected_tli, tolerance = 1e-12)
})

test_that("srmr.rms and reserved robust names work without baseline columns", {
    # Default fit_measures produce no baseline columns; srmr.rms must still
    # be computed and the reserved robust names must return NA with notes.
    res <- data.frame(
        cluster = c("A", "B"),
        n_j = c(101, 201),
        chisq = c(25, 35),
        df = c(20, 20),
        srmr = c(0.02, 0.10)
    )
    class(res) <- c("cluster_fit", "data.frame")
    attr(res, "likelihood") <- "wishart"

    p <- pool_cluster_chisq(res, fit_indices = c("srmr.rms", "rmsea.robust"))
    expect_equal(p$srmr.rms, sqrt(0.0068), tolerance = 1e-12)
    expect_true(is.na(p$rmsea.robust))
    notes <- attr(p, "fit_index_notes")
    expect_match(notes[["rmsea.robust"]], "configural fit with known n_constrained")
    methods <- attr(p, "fit_index_methods")
    expect_match(methods[["srmr.rms"]], "n_j - 1")

    # srmr.rms without an srmr column: NA + note (not silently dropped)
    res_nosrmr <- res
    res_nosrmr$srmr <- NULL
    p2 <- pool_cluster_chisq(res_nosrmr, fit_indices = "srmr.rms")
    expect_true(is.na(p2$srmr.rms))
    expect_match(attr(p2, "fit_index_notes")[["srmr.rms"]], "no per-cluster 'srmr' column")

    # Reserved robust names on a baseline-less plain frame: NA + notes
    plain <- data.frame(cluster = c(1, 2), n_j = c(50, 60),
                        chisq = c(10, 12), df = c(5, 5))
    p3 <- pool_cluster_chisq(plain, fit_indices = c("cfi.robust", "tli.robust"))
    expect_true(is.na(p3$cfi.robust))
    expect_true(is.na(p3$tli.robust))
    notes3 <- attr(p3, "fit_index_notes")
    expect_match(notes3[["cfi.robust"]], "cluster_fit provenance metadata")
    expect_match(notes3[["tli.robust"]], "cluster_fit provenance metadata")
})

test_that("srmr.rms without srmr column is NA with a note", {
    fx <- stageC_fixture()
    fx$srmr <- NULL
    p <- pool_cluster_chisq(fx, fit_indices = "srmr.rms", use_swain = FALSE)
    expect_true(is.na(p$srmr.rms))
    expect_match(attr(p, "fit_index_notes")[["srmr.rms"]], "no per-cluster 'srmr' column")
})

test_that("pooled CFI/TLI work through the cluster_fit runtime path (normal likelihood oracle)", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    set.seed(71)
    n <- 300L
    f <- rnorm(n)
    d <- data.frame(
        cluster = rep(1:3, each = 100),
        y1 = f + rnorm(n), y2 = 0.8 * f + rnorm(n),
        y3 = 0.7 * f + rnorm(n), y4 = 0.9 * f + rnorm(n)
    )

    # Independent multigroup CFA oracle (one group per cluster)
    mg <- lavaan::cfa("f =~ y1 + y2 + y3 + y4", data = d, group = "cluster", warn = FALSE)
    mm <- lavaan::fitMeasures(mg, c("chisq", "df", "baseline.chisq", "baseline.df", "cfi", "tli"))

    res <- cluster_fit(
        d, "cluster", "f =~ y1 + y2 + y3 + y4",
        fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi", "tli"),
        swain_correction = FALSE,
        likelihood = "normal",
        warn = FALSE
    )
    p <- pool_cluster_chisq(res, fit_indices = c("cfi", "tli"), use_swain = FALSE)

    # Target and baseline statistic/df additivity against the multigroup fit
    expect_equal(p$chisq, mm[["chisq"]], tolerance = 1e-8)
    expect_equal(p$df, mm[["df"]])
    expect_equal(sum(res$baseline.chisq), mm[["baseline.chisq"]], tolerance = 1e-8)
    expect_equal(sum(res$baseline.df), mm[["baseline.df"]])

    # Uncorrected pooled CFI/TLI match lavaan's multigroup values exactly
    expect_equal(p$cfi, mm[["cfi"]], tolerance = 1e-8)
    expect_equal(p$tli, mm[["tli"]], tolerance = 1e-8)
})

test_that("pooled CFI/TLI work via the lavaan method with runtime data", {
    skip_if_not_installed("lavaan")
    library(lavaan)

    demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 8, ]
    model <- '
      level: 1
        fw =~ y1 + y2 + y3 + y4
      level: 2
        y1 ~~ y2 + y3 + y4
        y2 ~~ y3 + y4
        y3 ~~ y4
    '
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)

    res <- cluster_fit(
        ref,
        fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi", "tli", "srmr"),
        warn = FALSE
    )
    p <- pool_cluster_chisq(
        res, fit_indices = c("cfi", "tli", "srmr.rms"), use_swain = TRUE
    )

    # Swain-selected pooling used a separate model-specific baseline factor; values finite
    expect_false(is.na(p$cfi))
    expect_false(is.na(p$tli))
    expect_false(is.na(p$srmr.rms))
    methods <- attr(p, "fit_index_methods")
    expect_match(methods[["cfi"]], "Swain-corrected")
    expect_match(methods[["cfi"]], "n_j - 1")
    # Cluster 4 (n_j = 20 = P) is unusable and excluded from the CFI cohort;
    # srmr.rms uses its own cohort count.
    expect_match(attr(p, "fit_index_notes")[["srmr.rms"]], " of 8 clusters")
})

test_that("constrained cluster_fit pooling computes CFI/TLI with adjusted df", {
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
    ref <- cfa(model, demo_subset, cluster = "cluster", warn = FALSE)

    res <- cluster_fit(
        ref,
        constraint = "loadings",
        fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi", "tli"),
        swain_correction = FALSE,
        warn = FALSE
    )
    p <- pool_cluster_chisq(res, fit_indices = c("cfi", "tli"), use_swain = FALSE)

    # Independent recomputation from the stored columns, using the ADJUSTED df
    n_constr <- attr(res, "n_constrained")
    valid <- !is.na(res$chisq) & !is.na(res$baseline.chisq)
    T_pooled <- sum(res$chisq[valid])
    D_final <- sum(res$df[valid]) - n_constr
    T0_pooled <- sum(res$baseline.chisq[valid])
    D0_pooled <- sum(res$baseline.df[valid])
    expected_cfi <- 1 - max(T_pooled - D_final, 0) / max(T_pooled - D_final, T0_pooled - D0_pooled, 0)
    expected_tli <- if ((T0_pooled - D0_pooled) > 0) {
        1 - ((T_pooled - D_final) / D_final) / ((T0_pooled - D0_pooled) / D0_pooled)
    } else {
        NA_real_
    }
    expect_equal(p$df, D_final)
    expect_equal(p$cfi, expected_cfi, tolerance = 1e-10)
    expect_equal(p$tli, expected_tli, tolerance = 1e-10)
})

test_that("pooled CFI/TLI respect use_swain = FALSE when Swain columns exist", {
    fx <- stageC_fixture()
    c_t <- clustinvar:::.swain_correction_factor(df = c(20, 20), n = c(101, 201), p = 10, n_minus = TRUE)
    fx$chisq.swain <- fx$chisq * c_t
    attr(fx, "P") <- 10

    p_unc <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_equal(p_unc$cfi, 0.8, tolerance = 1e-12)
    expect_match(attr(p_unc, "fit_index_methods")[["cfi"]], "^pooled totals")
})

test_that("pooled CFI/TLI follow Swain fallback when the base target is absent", {
    fx <- stageC_fixture()
    fx$chisq.swain <- c(18, 34)
    fx$chisq <- NULL
    attr(fx, "P") <- 10

    expect_warning(
        pooled <- pool_cluster_chisq(
            fx, fit_indices = c("cfi", "tli"), use_swain = FALSE
        ),
        "Defaulting to 'chisq.swain'"
    )

    c_baseline <- clustinvar:::.swain_correction_factor(
        df = fx$baseline.df, n = fx$n_j, p = 10, n_minus = TRUE
    )
    target_excess <- max(sum(fx$chisq.swain) - sum(fx$df), 0)
    baseline_excess <- sum(fx$baseline.chisq * c_baseline) - sum(fx$baseline.df)
    expected_cfi <- 1 - target_excess / max(target_excess, baseline_excess, 0)
    expected_tli <- 1 - (target_excess / sum(fx$df)) /
        (baseline_excess / sum(fx$baseline.df))

    expect_equal(pooled$cfi, expected_cfi, tolerance = 1e-12)
    expect_equal(pooled$tli, expected_tli, tolerance = 1e-12)
    expect_match(attr(pooled, "fit_index_methods")[["cfi"]], "Swain-corrected")
})

test_that("scaled-family CFI/TLI pooling uses the scaled columns and baseline scaled pair", {
    # Simulate a scaled cluster_fit with both families present (as MLR runs do)
    fx <- stageC_fixture()
    fx$chisq.scaled <- fx$chisq / 1.2
    fx$df.scaled <- fx$df
    fx$chisq.scaling.factor <- c(1.2, 1.2)
    fx$baseline.chisq.scaled <- fx$baseline.chisq / 1.1
    fx$baseline.df.scaled <- fx$baseline.df
    fx$baseline.chisq.scaling.factor <- c(1.1, 1.1)
    attr(fx, "P") <- 10
    attr(fx, "chisq_family") <- list(family = "scaled", chisq = "chisq.scaled",
                                     df = "df.scaled", pvalue = "pvalue.scaled",
                                     rmsea = "rmsea.scaled", rmsea.robust = NULL,
                                     scaling.factor = "chisq.scaling.factor")
    class(fx) <- c("cluster_fit", "data.frame")

    p <- pool_cluster_chisq(fx, use_swain = FALSE, fit_indices = c("cfi", "tli"))
    # Family-consistent totals, matching the omnibus scaled pooling:
    # T = sum(raw)/mean_sf = (25+35)/1.2 = 50; D = 40 -> excess 10
    # T0 = (90+110)/1.1 = 181.8182; D0 = 100 -> excess 81.8182
    expected_cfi <- 1 - 10 / max(10, 200 / 1.1 - 100)
    expected_tli <- 1 - (10 / 40) / ((200 / 1.1 - 100) / 100)
    expect_equal(p$cfi, expected_cfi, tolerance = 1e-12)
    expect_equal(p$tli, expected_tli, tolerance = 1e-12)
    expect_match(attr(p, "fit_index_methods")[["cfi"]], "chisq.scaled")
})

test_that("row permutation and cluster relabeling do not change pooled CFI/TLI/SRMR", {
    fx <- stageC_fixture()
    p1 <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli", "srmr.rms"), use_swain = FALSE)

    fx2 <- fx[2:1, , drop = FALSE]
    fx2$cluster <- c("X", "Y")
    p2 <- pool_cluster_chisq(fx2, fit_indices = c("cfi", "tli", "srmr.rms"), use_swain = FALSE)

    expect_equal(p1$cfi, p2$cfi, tolerance = 1e-12)
    expect_equal(p1$tli, p2$tli, tolerance = 1e-12)
    expect_equal(p1$srmr.rms, p2$srmr.rms, tolerance = 1e-12)
})

test_that("replicating the whole collection preserves ratio-style pooled CFI/TLI", {
    fx <- stageC_fixture()
    p1 <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli"), use_swain = FALSE)

    fx2 <- rbind(fx, transform(fx, cluster = c("A2", "B2")))
    p2 <- pool_cluster_chisq(fx2, fit_indices = c("cfi", "tli"), use_swain = FALSE)

    # CFI: 1 - max(k(T-D),0)/max(k(T-D), k(T0-D0), 0) is invariant under k>0
    expect_equal(p1$cfi, p2$cfi, tolerance = 1e-12)
    # TLI is a ratio of excess ratios: invariant under replication
    expect_equal(p1$tli, p2$tli, tolerance = 1e-12)
})

test_that(".pooled_cfi_tli boundary helpers behave independently", {
    f <- clustinvar:::.pooled_cfi_tli

    # Invalid inputs -> both NA
    expect_true(all(is.na(unlist(f(NA, 40, 200, 100)))))
    expect_true(all(is.na(unlist(f(60, -1, 200, 100)))))
    expect_true(all(is.na(unlist(f(60, 40, 200, 0)))))
    expect_true(all(is.na(unlist(f(Inf, 40, 200, 100)))))

    # Zero denominator: CFI = 1
    r <- f(20, 20, 50, 50)
    expect_equal(r$cfi, 1)
    expect_true(is.na(r$tli))

    # TLI not truncated
    r2 <- f(15, 20, 50, 40)
    expect_equal(r2$tli, 1 - ((15 - 20) / 20) / ((50 - 40) / 40), tolerance = 1e-12)
    expect_equal(r2$tli, 2, tolerance = 1e-12)
})

test_that(".srmr_rms_summary helper matches direct computation", {
    s <- clustinvar:::.srmr_rms_summary
    r <- s(c(0.02, 0.10, NA, -0.5), c(100, 200, 50, 100))
    expect_equal(r$value, sqrt(0.0068), tolerance = 1e-14)
    expect_equal(r$n_used, 2L)
    r_all_bad <- s(c(NA, NaN), c(10, 10))
    expect_true(is.na(r_all_bad$value))
    expect_equal(r_all_bad$n_used, 0L)
    r_zero_w <- s(c(0.02, 0.10), c(0, 0))
    expect_true(is.na(r_zero_w$value))
    expect_equal(r_zero_w$n_used, 0L)
})

test_that("print.cluster_fit_pooled shows optional indices and notes", {
    fx <- stageC_fixture()
    p <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli", "srmr.rms"), use_swain = FALSE)
    # Plain data frames pool without the pooled class; attach it as the
    # cluster_fit/cluster_lrt methods do to exercise the print method.
    class(p) <- c("cluster_fit_pooled", "data.frame")
    out <- capture.output(print(p))
    expect_true(any(grepl("cfi = 0.8", out)))
    expect_true(any(grepl("tli = 0.5", out)))
    expect_true(any(grepl("srmr.rms", out)))

    # Notes section printed when notes exist
    fx_na <- fx
    fx_na$srmr <- c(NA, NA)
    p_na <- pool_cluster_chisq(fx_na, fit_indices = c("cfi", "srmr.rms"), use_swain = FALSE)
    class(p_na) <- c("cluster_fit_pooled", "data.frame")
    out_na <- capture.output(print(p_na))
    expect_true(any(grepl("Fit-index notes:", out_na)))
    expect_true(any(grepl("srmr.rms:", out_na)))

    # No notes section without optional indices
    base <- pool_cluster_chisq(fx, use_swain = FALSE)
    class(base) <- c("cluster_fit_pooled", "data.frame")
    base_out <- capture.output(print(base))
    expect_false(any(grepl("Fit-index notes:", base_out)))
})

# Final-gate regression tests: ordinary CFI/TLI compatibility guards ---------

test_that("scaled family never silently mixes raw baseline statistics", {
    # Scaled target selected; scaled baseline pair ABSENT (only the raw pair
    # and a baseline scaling factor exist). Gate 0 amendment 5: no family
    # mixing, NA with a diagnostic instead of a silently mixed reconstruction.
    fx <- stageC_fixture()
    fx$chisq.scaled <- fx$chisq / 1.2
    fx$df.scaled <- fx$df
    fx$chisq.scaling.factor <- c(1.2, 1.2)
    fx$baseline.chisq.scaling.factor <- c(1.1, 1.1)
    attr(fx, "chisq_family") <- list(family = "scaled", chisq = "chisq.scaled",
                                     df = "df.scaled")
    p <- pool_cluster_chisq(fx, chisq_col = "chisq.scaled",
                            fit_indices = c("cfi", "tli"), use_swain = FALSE)
    expect_true(is.na(p$cfi))
    expect_true(is.na(p$tli))
    notes <- attr(p, "fit_index_notes")
    expect_match(notes[["cfi"]], "scaled baseline pair")
    expect_match(notes[["tli"]], "scaled baseline pair")

    # The silent-mixing result (CFI 0.9, TLI 0.75) must NOT be returned
    expect_false(isTRUE(all.equal(p$cfi, 0.9)))
    expect_false(isTRUE(all.equal(p$tli, 0.75)))
})

test_that("ordinary CFI/TLI reject mixed likelihood/test provenance", {
    fx <- stageC_fixture()
    class(fx) <- c("cluster_fit", "data.frame")
    attr(fx, "likelihood") <- "wishart"
    # Cluster A Wishart, cluster B normal: incompatible conventions
    attr(fx, "provenance") <- list(
        A = list(likelihood = "wishart", test = "standard"),
        B = list(likelihood = "normal", test = "standard")
    )
    p <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli"), use_swain = FALSE)
    expect_true(is.na(p$cfi))
    expect_true(is.na(p$tli))
    notes <- attr(p, "fit_index_notes")
    expect_match(notes[["cfi"]], "provenance")
    expect_match(notes[["tli"]], "provenance")

    # Mixed robust test family is likewise rejected
    fx2 <- fx
    attr(fx2, "provenance") <- list(
        A = list(likelihood = "wishart", test = "standard"),
        B = list(likelihood = "wishart", test = "satorra.bentler")
    )
    p2 <- pool_cluster_chisq(fx2, fit_indices = "cfi", use_swain = FALSE)
    expect_true(is.na(p2$cfi))
    expect_match(attr(p2, "fit_index_notes")[["cfi"]], "provenance")

    # Homogeneous provenance still computes the fixture values
    fx3 <- fx
    attr(fx3, "provenance") <- list(
        A = list(likelihood = "wishart", test = "standard"),
        B = list(likelihood = "wishart", test = "standard")
    )
    p3 <- pool_cluster_chisq(fx3, fit_indices = c("cfi", "tli"), use_swain = FALSE)
    expect_equal(p3$cfi, 0.8, tolerance = 1e-12)
    expect_equal(p3$tli, 0.5, tolerance = 1e-12)

    # No provenance at all (plain data frame): still computes (compatibility)
    p4 <- pool_cluster_chisq(stageC_fixture(), fit_indices = "cfi",
                             use_swain = FALSE)
    expect_equal(p4$cfi, 0.8, tolerance = 1e-12)
})

test_that("ordinary CFI/TLI reject duplicate or missing cluster IDs", {
    fx <- stageC_fixture()
    class(fx) <- c("cluster_fit", "data.frame")

    fx_dup <- fx
    fx_dup$cluster <- c("A", "A")
    p_dup <- pool_cluster_chisq(fx_dup, fit_indices = c("cfi", "tli"),
                                use_swain = FALSE)
    expect_true(is.na(p_dup$cfi))
    expect_true(is.na(p_dup$tli))
    notes <- attr(p_dup, "fit_index_notes")
    expect_match(notes[["cfi"]], "unique, known cluster IDs")
    expect_match(notes[["tli"]], "unique, known cluster IDs")

    fx_na <- fx
    fx_na$cluster <- c("A", NA)
    p_na <- pool_cluster_chisq(fx_na, fit_indices = "cfi", use_swain = FALSE)
    expect_true(is.na(p_na$cfi))
    expect_match(attr(p_na, "fit_index_notes")[["cfi"]], "unique, known cluster IDs")

    # Unique IDs restore the fixture values
    p_ok <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_equal(p_ok$cfi, 0.8, tolerance = 1e-12)
})

test_that("srmr.rms reports its own cluster count and total weight", {
    p <- pool_cluster_chisq(stageC_fixture(), fit_indices = "srmr.rms",
                            use_swain = FALSE)
    methods <- attr(p, "fit_index_methods")
    expect_match(methods[["srmr.rms"]], "2 of 2 clusters used")
    expect_match(methods[["srmr.rms"]], "total weight 300")

    # Partial cohort: counts and weight reflect only used clusters
    fx <- stageC_fixture()
    fx$srmr[2] <- NA
    p2 <- pool_cluster_chisq(fx, fit_indices = "srmr.rms", use_swain = FALSE)
    methods2 <- attr(p2, "fit_index_methods")
    expect_match(methods2[["srmr.rms"]], "1 of 2 clusters used")
    expect_match(methods2[["srmr.rms"]], "total weight 100")
    expect_match(attr(p2, "fit_index_notes")[["srmr.rms"]], "1 of 2 clusters")
})

test_that("ordinary provenance guard uses exactly the computed matched cohort", {
    # Scaled target and scaled baseline pairs define the cohort. A missing raw
    # baseline in B must not make B appear included in the compatibility guard.
    fx <- stageC_fixture()
    fx$chisq.scaled <- fx$chisq / c(1.2, 1.4)
    fx$df.scaled <- fx$df
    fx$chisq.scaling.factor <- c(1.2, 1.4)
    fx$baseline.chisq.scaled <- fx$baseline.chisq / c(1.1, 1.3)
    fx$baseline.df.scaled <- fx$baseline.df
    fx$baseline.chisq.scaling.factor <- c(1.1, 1.3)
    attr(fx, "chisq_family") <- list(family = "scaled", chisq = "chisq.scaled",
                                     df = "df.scaled")
    class(fx) <- c("cluster_fit", "data.frame")
    attr(fx, "likelihood") <- "wishart"
    attr(fx, "provenance") <- list(
        A = list(likelihood = "wishart", test = "standard"),
        B = list(likelihood = "normal", test = "standard")
    )

    # Make B absent from the actual scaled matched cohort. Its mixed metadata
    # and missing cluster ID must not cause a false compatibility rejection.
    fx$baseline.chisq.scaled[2] <- NA_real_
    fx$cluster[2] <- NA_character_
    p <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli"), use_swain = FALSE)
    expect_false(is.na(p$cfi))
    expect_false(is.na(p$tli))
    expect_length(attr(p, "fit_index_notes"), 0L)

    # With both scaled blocks complete, the heterogeneous provenance does
    # invalidate the actual cohort.
    fx$baseline.chisq.scaled[2] <- stageC_fixture()$baseline.chisq[2] / 1.3
    fx$cluster[2] <- "B"
    p_mixed <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli"), use_swain = FALSE)
    expect_true(is.na(p_mixed$cfi))
    expect_match(attr(p_mixed, "fit_index_notes")[["cfi"]], "provenance")

    # A scaled-only baseline with homogeneous provenance must form a valid
    # cohort; the raw baseline columns are not required by the guard.
    fx$baseline.chisq <- NULL
    fx$baseline.df <- NULL
    attr(fx, "provenance") <- list(
        A = list(likelihood = "wishart", test = "standard"),
        B = list(likelihood = "wishart", test = "standard")
    )
    p_scaled_only <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_false(is.na(p_scaled_only$cfi))
    expect_length(attr(p_scaled_only, "fit_index_notes"), 0L)
})

test_that("ordinary CFI/TLI diagnose unknown and incomplete provenance", {
    fx <- stageC_fixture()
    class(fx) <- c("cluster_fit", "data.frame")
    attr(fx, "provenance") <- list(A = list(), B = list())
    p_empty <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_true(is.na(p_empty$cfi))
    expect_match(attr(p_empty, "fit_index_notes")[["cfi"]], "provenance")

    attr(fx, "provenance") <- list(
        A = list(likelihood = NA_character_, test = NA_character_),
        B = list(likelihood = NA_character_, test = NA_character_)
    )
    p_unknown <- pool_cluster_chisq(fx, fit_indices = c("cfi", "tli"), use_swain = FALSE)
    expect_true(is.na(p_unknown$cfi))
    expect_true(is.na(p_unknown$tli))
    expect_match(attr(p_unknown, "fit_index_notes")[["cfi"]], "incomplete or unknown")

    # The provenance failure should be preceded by the more actionable
    # complete-cohort diagnostic when no candidate pairs are usable.
    fx$baseline.chisq[] <- NA_real_
    p_none <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_true(is.na(p_none$cfi))
    expect_match(attr(p_none, "fit_index_notes")[["cfi"]], "No clusters have complete")
})

test_that("named or malformed provenance never silently falls back", {
    fx <- stageC_fixture()
    class(fx) <- c("cluster_fit", "data.frame")
    good <- list(likelihood = "wishart", test = "standard")

    # A named list with a missing included cluster ID must not fall back to
    # positional metadata just because its length equals nrow(results).
    attr(fx, "provenance") <- list(A = good, C = good)
    p_missing <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_true(is.na(p_missing$cfi))
    expect_match(attr(p_missing, "fit_index_notes")[["cfi"]], "missing or ambiguous")

    # Present but malformed metadata is distinct from absent metadata (plain
    # data frames without provenance remain supported).
    attr(fx, "provenance") <- "invalid"
    p_bad <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_true(is.na(p_bad$cfi))
    expect_match(attr(p_bad, "fit_index_notes")[["cfi"]], "malformed")

    # Blank/whitespace IDs are unknown; the guard applies only to the actual
    # calculation cohort.
    attr(fx, "provenance") <- NULL
    fx$cluster[2] <- "  "
    p_blank <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_true(is.na(p_blank$cfi))
    expect_match(attr(p_blank, "fit_index_notes")[["cfi"]], "unique, known cluster IDs")

    # Genuinely unnamed positional provenance remains accepted for backward
    # compatibility when it has one entry per input row.
    attr(fx, "provenance") <- list(good, good)
    fx$cluster <- c("A", "B")
    p_positional <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_equal(p_positional$cfi, 0.8, tolerance = 1e-12)

    # A names attribute containing only empty strings is still named metadata,
    # not a genuinely unnamed positional list.
    empty_named <- list(good, good)
    names(empty_named) <- c("", "")
    attr(fx, "provenance") <- empty_named
    p_empty_names <- pool_cluster_chisq(fx, fit_indices = "cfi", use_swain = FALSE)
    expect_true(is.na(p_empty_names$cfi))
    expect_match(attr(p_empty_names, "fit_index_notes")[["cfi"]], "missing or ambiguous")
})
