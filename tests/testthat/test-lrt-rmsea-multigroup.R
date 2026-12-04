lrt_rmsea_data <- function() {
    withr::local_seed(5391)
    do.call(rbind, lapply(seq_len(3), function(j) {
        n <- c(120, 210, 130)[j]
        y <- outer(rnorm(n), c(1, .9, .8, 1.1, .7))
        y <- y + sweep(matrix(rnorm(n * 5), n, 5), 2, c(.3, 1.4, .6, .8, .9), "*")
        colnames(y) <- paste0("y", 1:5)
        data.frame(cluster = LETTERS[j], y)
    }))
}

lrt_rmsea_model <- "f =~ y1+y2+y3+y4+y5"
lrt_rmsea_restricted <- paste(lrt_rmsea_model, "y1 ~~ v*y1", "y2 ~~ v*y2", sep = "\n")

lrt_rmsea_fit <- function(dat, model, likelihood = "normal", ...) {
    cluster_fit(dat, cluster = "cluster", model = model, likelihood = likelihood,
                return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL,
                warn = FALSE, ...)
}

lrt_rmsea_pool <- function(x, use_swain = FALSE, ...) {
    pool_cluster_chisq(x, use_swain = use_swain,
                       fit_indices = "rmsea.diff.multigroup", ...)
}

test_that("multigroup RMSEA-D agrees with nested lavaan ML comparisons", {
    dat <- lrt_rmsea_data()
    dat <- dat[dat$cluster != "C", ]
    # Each equality is local, not an equality between parameters in different groups.
    restriction <- paste(lrt_rmsea_model, "y1 ~~ c(a,b)*y1", "y2 ~~ c(a,b)*y2", sep = "\n")
    for (likelihood in c("normal", "wishart")) {
        r <- lrt_rmsea_fit(dat, lrt_rmsea_restricted, likelihood)
        u <- lrt_rmsea_fit(dat, lrt_rmsea_model, likelihood)
        lrt <- cluster_lrt(r, u, swain_correction = FALSE)
        expect_identical(lrt$note, c("", ""))
        pooled <- lrt_rmsea_pool(lrt)
        legacy <- pool_cluster_chisq(lrt)
        expect_false("rmsea.diff.multigroup" %in% names(legacy))
        for (col in names(legacy)) expect_identical(pooled[[col]], legacy[[col]])
        expect_identical(attr(pooled, "included_clusters"), c("A", "B"))
        expect_gt(pooled$rmsea.diff.multigroup, 0)
        joint_u <- lavaan::cfa(lrt_rmsea_model, dat, group = "cluster", likelihood = likelihood)
        joint_r <- lavaan::cfa(restriction, dat, group = "cluster", likelihood = likelihood)
        oracle <- lavaan::lavTestLRT(joint_r, joint_u)[2L, ]
        test <- oracle[["Chisq diff"]]
        df <- oracle[["Df diff"]]
        expect_equal(pooled$chisq.diff.pooled, test, tolerance = 1e-7)
        expect_equal(pooled$df, df)
        N <- nrow(dat)
        N_eff <- if (likelihood == "normal") N else N - 2L
        expect_equal(pooled$rmsea, sqrt((test - df) / (df * N_eff)), tolerance = 1e-7)
        expect_equal(pooled$rmsea.diff.multigroup, sqrt(2 * (test - df) / (df * N_eff)),
                     tolerance = 1e-7)
        expect_equal(pooled$rmsea.diff.multigroup,
                     oracle$RMSEA * sqrt(N / N_eff), tolerance = 1e-7)
        one <- lrt_rmsea_pool(lrt, clusters = "B")
        expect_equal(one$n_clusters, 1)
        expect_identical(one$rmsea.diff.multigroup, one$rmsea)
    }
})

test_that("only actual LRT contributors enter multigroup RMSEA-D", {
    dat <- lrt_rmsea_data()
    r <- lrt_rmsea_fit(dat[dat$cluster != "C", ], lrt_rmsea_restricted, "wishart")
    u <- lrt_rmsea_fit(dat, lrt_rmsea_model, "wishart")
    lrt <- cluster_lrt(r, u, swain_correction = FALSE)
    cols <- c("n_j", "chisq.diff", "df.diff")
    projected <- lrt[cols][c(3L, 2L, 1L), cols, drop = FALSE]
    pooled <- lrt_rmsea_pool(projected, clusters = c("A", "B", "C"))
    expect_identical(attr(pooled, "included_clusters"), c("B", "A"))
    expect_equal(pooled$n_clusters, 2)
    expect_equal(pooled$n_total, 330)
    expect_equal(pooled$rmsea.diff.multigroup, sqrt(2) * pooled$rmsea)
    selected <- lrt_rmsea_pool(projected, clusters = "A")
    expect_identical(attr(selected, "included_clusters"), "A")
    expect_equal(selected$chisq.diff.pooled, lrt$chisq.diff[1L])
    expect_equal(selected$rmsea.diff.multigroup, selected$rmsea)
    dupe <- lrt_rmsea_pool(projected[c(2L, 2L), , drop = FALSE])
    expect_true(is.na(dupe$rmsea.diff.multigroup))
    expect_match(attr(dupe, "fit_index_notes")[[1L]], "unique, known")
    expect_error(lrt_rmsea_pool(lrt, rmsea_ci = TRUE), "intervals are not supported")
    expect_error(lrt_rmsea_pool(r), "requires a `cluster_lrt` object")
})

test_that("unsupported LRT sources do not affect legacy inference", {
    dat <- lrt_rmsea_data()
    dat <- dat[dat$cluster != "C", ]
    check_unavailable <- function(x, pattern, use_swain = FALSE) {
        pooled <- lrt_rmsea_pool(x, use_swain = use_swain)
        legacy <- pool_cluster_chisq(x, use_swain = use_swain)
        expect_true(is.na(pooled$rmsea.diff.multigroup))
        expect_match(attr(pooled, "fit_index_notes")[[1L]], pattern)
        for (col in names(legacy)) expect_identical(pooled[[col]], legacy[[col]])
    }
    r <- lrt_rmsea_fit(dat, lrt_rmsea_restricted)
    u <- lrt_rmsea_fit(dat, lrt_rmsea_model)
    lrt <- cluster_lrt(r, u)
    check_unavailable(lrt, "Swain-corrected", use_swain = TRUE)
    expect_true(is.finite(lrt_rmsea_pool(lrt)$rmsea.diff.multigroup))

    # In a robust LRT the scaled difference uses the same `chisq.diff` name.
    r_robust <- lrt_rmsea_fit(dat, lrt_rmsea_restricted, estimator = "MLM")
    u_robust <- lrt_rmsea_fit(dat, lrt_rmsea_model, estimator = "MLM")
    robust <- cluster_lrt(r_robust, u_robust, swain_correction = FALSE)
    expect_true(all(is.finite(robust$chisq.diff)))
    check_unavailable(robust, "ordinary unscaled ML")

    # Retained fits can disagree with object-level flags and the first pair.
    replace_b <- function(ordinary, robust) {
        attr(ordinary, "lavaan_fits")["B"] <- cluster_lavaan_fits(robust)["B"]
        ordinary
    }
    mixed <- cluster_lrt(replace_b(r, r_robust), replace_b(u, u_robust),
                         swain_correction = FALSE)
    mixed <- mixed[2:1, c("n_j", "chisq.diff", "df.diff"), drop = FALSE]
    check_unavailable(mixed, "Cluster 'B'.*ordinary unscaled ML")
    expect_true(is.finite(lrt_rmsea_pool(mixed, clusters = "A")$rmsea.diff.multigroup))

    # Equal positive endpoint counts give a zero net df adjustment.
    r_fixed <- lrt_rmsea_fit(dat, lrt_rmsea_restricted, constraint = "loadings")
    u_fixed <- lrt_rmsea_fit(dat, lrt_rmsea_model, constraint = "loadings")
    expect_gt(attr(r_fixed, "n_constrained"), 0)
    expect_equal(attr(r_fixed, "n_constrained"), attr(u_fixed, "n_constrained"))
    # The two automatically estimated reference solutions need not nest.
    reused <- suppressWarnings(cluster_lrt(r_fixed, u_fixed, swain_correction = FALSE))
    expect_equal(attr(reused, "n_constrained"), 0)
    check_unavailable(reused, "no reused reference estimates")

    legacy <- lrt
    attr(legacy, "lrt_rmsea_endpoint_issue") <- NULL
    attr(legacy, "lrt_rmsea_checks") <- NULL
    check_unavailable(legacy, "Unverified LRT provenance")
    attr(r, "n_constrained") <- NULL
    unverifiable <- cluster_lrt(r, u, swain_correction = FALSE)
    check_unavailable(unverifiable, "Missing endpoint")
    missing_n <- lrt[, c("cluster", "chisq.diff", "df.diff")]
    check_unavailable(missing_n, "sample size")
})

test_that("multigroup RMSEA-D rejects changes to the verified contributor records", {
    dat <- lrt_rmsea_data()
    r <- lrt_rmsea_fit(dat, lrt_rmsea_restricted)
    u <- lrt_rmsea_fit(dat, lrt_rmsea_model)
    lrt <- cluster_lrt(r, u, swain_correction = FALSE)
    for (column in c("chisq.diff", "df.diff", "n_j", "cluster")) {
        changed <- lrt
        if (column == "cluster") {
            changed$cluster <- rev(changed$cluster)
        } else {
            changed[[column]][1L] <- changed[[column]][1L] + 1
        }
        pooled <- lrt_rmsea_pool(changed, clusters = "A")
        legacy <- pool_cluster_chisq(changed, use_swain = FALSE, clusters = "A")
        expect_identical(pooled$rmsea.diff.multigroup, NA_real_)
        expect_match(attr(pooled, "fit_index_notes")[[1L]], "differs from the verified LRT")
        for (col in names(legacy)) expect_identical(pooled[[col]], legacy[[col]])
        expect_true(is.finite(lrt_rmsea_pool(changed, clusters = "B")$rmsea.diff.multigroup))
    }
})

test_that("multigroup RMSEA-D excludes explicit bounds and inequality constraints", {
    dat <- lrt_rmsea_data()
    u <- lrt_rmsea_fit(dat, lrt_rmsea_model)
    restriction <- paste(lrt_rmsea_model, "y3 ~~ z*y3", "y4 ~~ z*y4", sep = "\n")
    bounded_models <- c(
        paste(restriction, "y1 ~~ lower(1.5)*y1", sep = "\n"),
        paste(restriction, "y1 ~~ v*y1", "v > 1.5", sep = "\n")
    )
    for (model in bounded_models) {
        r <- lrt_rmsea_fit(dat, model)
        opts <- lavaan::lavInspect(cluster_lavaan_fits(r)[[1L]], "options")
        expect_identical(opts$bounds, "none")
        lrt <- cluster_lrt(r, u, swain_correction = FALSE)
        legacy <- pool_cluster_chisq(lrt, use_swain = FALSE)
        pooled <- lrt_rmsea_pool(lrt)
        expect_true(is.finite(legacy$rmsea))
        expect_identical(pooled$rmsea, legacy$rmsea)
        expect_identical(pooled$rmsea.diff.multigroup, NA_real_)
        expect_match(attr(pooled, "fit_index_notes")[[1L]], "bounds and inequality")
    }
})

test_that("explicit NET non-nesting is recorded without changing legacy LRT results", {
    dat <- lrt_rmsea_data()
    r <- lrt_rmsea_fit(dat, paste(lrt_rmsea_restricted, "y2 ~~ y3", sep = "\n"))
    u <- lrt_rmsea_fit(dat, paste(lrt_rmsea_model, "y3 ~~ y4", sep = "\n"))
    warnings <- character()
    lrt <- withCallingHandlers(cluster_lrt(r, u, swain_correction = FALSE),
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    expect_true(any(grepl("NET check", warnings, fixed = TRUE)))
    fits_r <- cluster_lavaan_fits(r)
    fits_u <- cluster_lavaan_fits(u)
    for (i in seq_len(nrow(lrt))) {
        id <- lrt$cluster[i]
        direct_warnings <- character()
        direct <- withCallingHandlers(lavaan::lavTestLRT(fits_r[[id]], fits_u[[id]]),
            warning = function(w) {
                direct_warnings <<- c(direct_warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            })
        net_failed <- any(grepl("NET check", direct_warnings, fixed = TRUE))
        expect_identical(grepl("NET check.*not nested", lrt$note[i]), net_failed)
        expect_equal(lrt$chisq.diff[i], tail(direct[["Chisq diff"]], 1))
        expect_equal(lrt$df.diff[i], tail(direct[["Df diff"]], 1))
        expect_equal(lrt$pvalue[i], tail(direct[["Pr(>Chisq)"]], 1))
    }
    expect_equal(lrt$pvalue.adj, stats::p.adjust(lrt$pvalue, "BH"))
    pooled <- lrt_rmsea_pool(lrt)
    legacy <- pool_cluster_chisq(lrt, use_swain = FALSE)
    expect_true(is.finite(legacy$rmsea))
    expect_identical(pooled$rmsea.diff.multigroup, NA_real_)
    expect_match(attr(pooled, "fit_index_notes")[[1L]], "NET check.*not nested")
    for (col in names(legacy)) expect_identical(pooled[[col]], legacy[[col]])
})
