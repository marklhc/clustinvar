test_that("serialized positional lavaan fits support ID-keyed inference", {
    set.seed(20261116)
    ids <- c("g9", "g12", "g2")
    dat <- do.call(rbind, lapply(seq_along(ids), function(j) {
        n <- c(120, 180, 240)[j]
        eta <- rnorm(n, c(-.8, .3, 1.2)[j], c(.9, 1.1, .8)[j])
        y <- outer(eta, c(1, .8, 1.2, .7)) + matrix(rnorm(n * 4, sd = .7), n, 4)
        y <- sweep(y, 2, c(0, .4, -.3, .2), "+")
        if (j == 3) y[, 2] <- y[, 2] + .25
        colnames(y) <- paste0("y", 1:4)
        data.frame(cluster = ids[j], y)
    }))
    fit <- function(model) {
        cluster_fit(dat, cluster = "cluster", model = model,
            constraint = "none", likelihood = "wishart", meanstructure = TRUE,
            se = "standard", information = "expected", store.vcov = TRUE,
            return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL, warn = FALSE)
    }
    model <- "f =~ y1+y2+y3+y4"
    cfg <- fit(model)
    free <- fit(paste(model, "y2 ~~ y3", sep = "\n"))
    read_legacy <- function(x) {
        attr(x, "lavaan_fits") <- unname(cluster_lavaan_fits(x))
        unserialize(serialize(x, NULL))
    }
    legacy <- read_legacy(cfg)
    fits <- cluster_lavaan_fits(legacy)
    expect_identical(names(fits), as.character(cfg$cluster))
    expect_equal(lapply(fits, lavaan::coef), lapply(cluster_lavaan_fits(cfg), lavaan::coef))
    expect_null(names(attr(legacy, "lavaan_fits", exact = TRUE)))
    projected <- legacy[c(3L, 1L), "n_j", drop = FALSE]
    expect_identical(names(cluster_lavaan_fits(projected)), cfg$cluster[c(3L, 1L)])
    project <- function(x) x[, setdiff(names(x), "cluster"), drop = FALSE]
    kept <- names(fits)[-2L]
    projected <- project(legacy)

    for (estimate in list(cluster_metric, cluster_scalar)) {
        md <- estimate(cfg, "y1", method = "md")
        legacy_md <- estimate(legacy, "y1", method = "md")
        expect_identical(legacy_md$cluster, names(fits))
        expect_equal(legacy_md$md, md$md)
        projected_md <- estimate(projected, "y1", method = "md", clusters = kept)
        expect_identical(projected_md$cluster, kept)
        expect_equal(projected_md$md, estimate(cfg, "y1", method = "md", clusters = kept)$md)
        named_profile <- estimate(cfg, "y1", method = "profile", max_steps = 10)
        legacy_profile <- estimate(legacy, "y1", method = "profile", max_steps = 10)
        expect_identical(legacy_profile$profile$status, "score_converged")
        expect_true(is.finite(legacy_profile$profile$likelihood_ratio$statistic))
        expect_equal(legacy_profile$profile$likelihood_ratio,
                     named_profile$profile$likelihood_ratio)
    }
    expect_equal(cluster_lrt(legacy, read_legacy(free), swain_correction = FALSE),
                 cluster_lrt(cfg, free, swain_correction = FALSE))
    expect_equal(cluster_lrt(projected, project(free), swain_correction = FALSE),
                 cluster_lrt(cfg, free, swain_correction = FALSE))
    # Factor codes must never be mistaken for the cluster labels.
    relabel <- function(x, ids) {
        attr(x, "lavaan_fits") <- stats::setNames(cluster_lavaan_fits(x),
                                                 as.character(ids))
        x$cluster <- ids
        x
    }
    for (ids in list(factor(c("B", "A", "C"), levels = c("B", "C", "A")),
                     c(2L, 3L, 10L))) {
        left <- relabel(cfg, ids)
        right <- relabel(free, ids)
        expected <- cluster_lrt(left, right, swain_correction = FALSE)
        expect_identical(expected$cluster, as.character(sort(ids)))
        expect_true(all(is.finite(expected$chisq.diff)))
        expect_equal(cluster_lrt(left, project(right)[3:1, ], swain_correction = FALSE),
                     expected)
        expect_equal(cluster_lrt(project(left), project(right), swain_correction = FALSE),
                     expected)
    }
    legacy_without_provenance <- legacy
    attr(legacy_without_provenance, "provenance") <- NULL
    reused <- cluster_invariance(legacy_without_provenance, estimator = "ML",
                                 likelihood = "wishart")
    expect_identical(reused$configural$cluster, names(fits))
    projected_reuse <- cluster_invariance(project(legacy_without_provenance),
        estimator = "ML", likelihood = "wishart", clusters = kept)
    expect_identical(names(cluster_lavaan_fits(projected_reuse$configural)), kept)
    mi <- pool_cluster_mi(legacy, op = "~~")
    expect_gt(nrow(mi), 0L)
    expect_equal(mi, pool_cluster_mi(cfg, op = "~~"))
    expect_equal(pool_cluster_mi(projected, op = "~~", clusters = kept),
                 pool_cluster_mi(cfg, op = "~~", clusters = kept))
    expect_identical(mi$clusters[[1L]], names(fits))

    with_null <- legacy
    attr(with_null, "lavaan_fits")[2L] <- list(NULL)
    expect_identical(names(cluster_lavaan_fits(with_null)), names(fits))
    expect_null(cluster_lavaan_fits(with_null)[[names(fits)[2L]]])
    expect_error(cluster_metric(with_null, "y1"), "not a converged admissible")
    expect_equal(pool_cluster_mi(with_null, op = "~~", clusters = names(fits)[-2L]),
                 pool_cluster_mi(cfg, op = "~~", clusters = names(fits)[-2L]))

    wrong_length <- legacy
    attr(wrong_length, "lavaan_fits") <- unname(fits)[-2L]
    expect_null(names(cluster_lavaan_fits(wrong_length)))
    expect_error(pool_cluster_mi(wrong_length), "No selected clusters have stored")
    partial <- legacy
    attr(partial, "lavaan_fits") <- stats::setNames(unname(fits), c(names(fits)[1L], "", NA))
    expect_identical(names(cluster_lavaan_fits(partial)), c(names(fits)[1L], "", NA_character_))
    expect_error(cluster_scalar(partial, "y1"), "do not cover every selected")
    for (bad_ids in list(c("A", "A", "B"), c("A", "", "B"), c(1, Inf, 2), c(1, NA, 2))) {
        bad <- legacy
        bad$cluster <- bad_ids
        expect_null(names(cluster_lavaan_fits(bad)))
    }
    absent <- legacy
    attr(absent, "lavaan_fits") <- NULL
    attr(absent, "lavaan_fits_extra") <- fits
    expect_error(cluster_lavaan_fits(absent), "No lavaan objects stored")
    expect_error(cluster_lrt(absent, free), "not created with return_lavaan")
})

test_that("projected IDs are aligned by cluster_fit subsetting, not by base frames", {
    x <- structure(data.frame(cluster = c("A", "B", "C"), chisq = c(5, 20, 100),
                              df = 2, n_j = 50),
                   class = c("cluster_fit", "data.frame"))
    projected <- x[c("chisq", "df", "n_j")]
    pooled <- pool_cluster_chisq(projected[3:1, ], clusters = "A")
    expect_equal(pooled$chisq, 5)
    expect_identical(attr(pooled, "included_clusters"), "A")

    plain <- as.data.frame(projected)[3:1, ]
    expect_error(pool_cluster_chisq(plain, clusters = "A"), "no 'cluster' column")
    expect_null(attr(pool_cluster_chisq(plain), "included_clusters"))
    plain$cluster <- c("C", "B", "A")
    expect_equal(pool_cluster_chisq(plain, clusters = "A")$chisq, 5)

    attr(projected, "cluster_row_ids") <- c("A", "B")
    expect_error(pool_cluster_chisq(projected, clusters = "A"), "no 'cluster' column")
})

test_that("cluster and pooled print methods tolerate incomplete legacy results", {
    cfg <- structure(data.frame(cluster = c(12345678901, 23456789012),
        n_j = c(10428, 10429), chisq = c(10.123456789, .0000000123456789),
        pvalue = c(1e-6, .123456)), class = c("cluster_fit", "data.frame"))
    txt <- paste(capture.output(ans <- withVisible(print(cfg))), collapse = "\n")
    expect_match(txt, "<cluster_fit> 2 clusters", fixed = TRUE)
    expect_match(txt, "12345678901")
    expect_match(txt, "10429")
    expect_match(txt, "< ?0\\.001")
    expect_match(txt, "10.1", fixed = TRUE)
    expect_false(grepl("10\\.123456789|constraint", txt))
    expect_identical(ans, list(value = cfg, visible = FALSE))
    attr(cfg, "constraint") <- "none"
    attr(cfg, "likelihood") <- "normal"
    expect_output(print(cfg), "constraint = 'none', likelihood = normal", fixed = TRUE)

    pooled <- structure(data.frame(chisq = 10, df = 2, p.value = .007),
                        class = c("cluster_fit_pooled", "data.frame"))
    expect_output(print(pooled), "Pooled chi-square\\(2\\) = 10")
    for (removed in c("chisq", "df", "p.value")) {
        subset <- pooled[setdiff(names(pooled), removed)]
        class(subset) <- class(pooled)
        txt <- capture.output(ans <- withVisible(print(subset)))
        expect_true(any(grepl("<cluster_fit_pooled>", txt, fixed = TRUE)))
        expect_false(any(grepl("Pooled chi-square", txt, fixed = TRUE)))
        expect_identical(ans, list(value = subset, visible = FALSE))
    }
    attr(pooled, "chisq_col") <- "chisq.scaled"
    expect_false(any(grepl("Pooled chi-square", capture.output(print(pooled)), fixed = TRUE)))
})

test_that("a scaled-only baseline never substitutes for the raw target family", {
    x <- data.frame(cluster = c("A", "B"), n_j = c(50, 60),
        chisq = c(10, 12), df = c(4, 4),
        baseline.chisq.scaled = c(30, 36), baseline.df.scaled = c(10, 10))
    for (as_fit in c(FALSE, TRUE)) {
        if (as_fit) class(x) <- c("cluster_fit", "data.frame")
        ordinary <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE)
        got <- pool_cluster_chisq(x, chisq_col = "chisq", use_swain = FALSE,
                                  fit_indices = c("cfi", "tli"))
        expect_true(is.na(got$cfi) && is.na(got$tli))
        expect_match(attr(got, "fit_index_notes")[["cfi"]],
                     "raw baseline pair (baseline.chisq, baseline.df)", fixed = TRUE)
        expect_match(attr(got, "fit_index_notes")[["tli"]],
                     "scaled baseline statistics are not compatible", fixed = TRUE)
        for (column in names(ordinary)) expect_equal(got[[column]], ordinary[[column]])
    }
})

test_that("distribution summaries reject non-vector and mistyped inputs", {
    x <- structure(data.frame(rmsea = c(.1, .2), admissible = c(TRUE, NA)),
                   class = c("cluster_fit", "data.frame"))
    for (bad in list(c("x", NA), factor(c("1", "2")), list(NA, NA),
                     c(1 + 2i, 2 + 0i), c(TRUE, NA), matrix(c(.1, .2), 2L))) {
        invalid <- x
        invalid[["rmsea"]] <- bad
        expect_error(summarize_cluster_fit(invalid), "'rmsea'.*real numeric vector")
    }
    for (bad in list(c(1, 0), c("TRUE", "FALSE"), matrix(c(TRUE, NA), 2L))) {
        invalid <- x
        invalid[["admissible"]] <- bad
        expect_error(summarize_cluster_fit(invalid, admissible = FALSE),
                     "'admissible' column must be a logical vector")
    }
    for (bad in list(NA, NULL, 1L, c(TRUE, FALSE), matrix(TRUE))) {
        expect_error(summarize_cluster_fit(x, admissible = bad),
                     "`admissible` must be TRUE or FALSE", fixed = TRUE)
    }
    x[["rmsea"]] <- rep(NA, 2L)
    got <- summarize_cluster_fit(x, admissible = FALSE)
    expect_equal(got$n_used, 0L)
    expect_equal(got$n_unusable, 2L)
    expect_equal(got$n_admissibility_unknown, 1L)
})

test_that("consumers reject pre-rename Yuan results instead of falling back to raw fit", {
    fresh <- structure(data.frame(cluster = "A", n_j = 100, chisq = 5,
        df = 2, pvalue = .08, rmsea = .12, admissible = TRUE),
        class = c("cluster_fit", "data.frame"))
    for (column in c("pvalue.yuan.adj", "rmsea.yuan", NA_character_)) {
        old <- fresh
        if (is.na(column)) {
            attr(old, "yuan_correction") <- TRUE
        } else {
            names(old)[names(old) == "pvalue"] <- column
            old$pvalue <- .08
        }
        expect_error(filter_clusters(old, p_cutoff = .05, rmsea_cutoff = .15),
                     'Retired Yuan.*small_sample_correction = "yuan2005"')
        expect_error(summarize_cluster_fit(old), "Retired Yuan")
        expect_error(pool_cluster_chisq(old), "Retired Yuan")
        expect_error(print(old), "Retired Yuan")
    }
    pooled <- structure(data.frame(chisq.yuan = 5, df = 2, p.value = .08),
                        class = c("cluster_fit_pooled", "data.frame"))
    expect_error(print(pooled), "Retired Yuan")
})
