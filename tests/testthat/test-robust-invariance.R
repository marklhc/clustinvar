robust_invariance_data <- function(seed = 42, n_j = c(80, 90, 100)) {
    set.seed(seed)
    do.call(rbind, lapply(seq_along(n_j), function(j) {
        eta <- rnorm(n_j[j])
        data.frame(
            cluster = paste0("c", j),
            y1 = 0.8 * eta + rnorm(n_j[j]),
            y2 = 0.9 * eta + 1 + rnorm(n_j[j]),
            y3 = 1.0 * eta + 2 + rnorm(n_j[j]),
            y4 = 0.7 * eta + 1 + rnorm(n_j[j])
        )
    }))
}

robust_configural_fixture <- function(estimator, data = robust_invariance_data(),
                                      model = "f =~ y1 + y2 + y3 + y4",
                                      return_lavaan = TRUE, ...) {
    args <- list(data = data, cluster = "cluster", model = model,
                 estimator = estimator, return_lavaan = return_lavaan, ...)
    test_fixture("robust-invariance-configural", args,
                 function() do.call(cluster_invariance, args))
}

test_that("fresh MLM Wishart measures support robust pools without retained fits", {
    dat <- robust_invariance_data()
    dat$y4 <- dat$y4 + 0.5 * (dat$y1 - dat$y2)
    model <- "f =~ y1 + y2 + y3 + y4"
    measures <- c("rmsea.robust", "cfi.robust", "tli.robust", "srmr")
    baseline <- c("baseline.chisq", "baseline.df", "baseline.chisq.scaling.factor",
                  "baseline.chisq.scaled", "baseline.df.scaled")
    fit <- function(...) cluster_invariance(dat, "cluster", model, estimator = "MLM",
        likelihood = "wishart", return_lavaan = FALSE, ...)
    base <- fit(swain_correction = TRUE)
    local <- fit(fit_measures = measures, swain_correction = TRUE)
    cfg <- local$configural
    normal_default <- cluster_invariance(dat, "cluster", model, estimator = "MLR",
                                         return_lavaan = FALSE)$configural
    expect_identical(attr(normal_default, "likelihood"), "normal")
    expect_false("chisq.scaled.swain" %in% names(normal_default))
    expect_false(any(c(measures, baseline) %in% names(base$configural)))
    base_names <- names(base$configural)
    expect_identical(as.data.frame(cfg)[base_names], as.data.frame(base$configural)[base_names])
    expect_identical(local$configural_test, base$configural_test)
    expect_null(attr(cfg, "lavaan_fits"))
    expect_true(all(is.finite(as.matrix(as.data.frame(cfg)[c(measures, baseline)]))))
    reference <- cluster_fit(dat, "cluster", model, constraint = "none", estimator = "MLM",
        likelihood = "wishart", meanstructure = TRUE, return_lavaan = FALSE,
        swain_correction = TRUE, fit_measures = c("chisq.scaled", "rmsea.scaled", measures))
    cohort <- function(x) filter_clusters(x, clusters = c("c1", "c3"), verbose = FALSE)
    expect_identical(cohort(cfg)$cluster, c("c1", "c3"))
    for (nm in c(measures, baseline)) {
        expect_equal(cohort(cfg)[[nm]], cohort(reference)[[nm]], tolerance = 1e-8)
    }
    for (use_swain in c(FALSE, TRUE)) {
        indices <- c("srmr.rms", if (use_swain) c("rmsea.robust.swain", "cfi.robust.swain")
                     else c("rmsea.robust", "cfi.robust", "tli.robust"))
        pool <- function(x) as.data.frame(pool_cluster_chisq(cohort(x),
            fit_indices = indices, use_swain = use_swain))
        pooled <- pool(cfg)
        expect_true(all(is.finite(as.matrix(pooled[indices]))))
        expect_equal(pooled, pool(reference), tolerance = 1e-8)
    }
})

robust_family <- function(estimator) {
    switch(estimator,
        MLM = "satorra.bentler",
        MLR = "yuan.bentler.mplus",
        MLMV = "scaled.shifted",
        MLMVS = "mean.var.adjusted"
    )
}

block_diag_base <- function(mats) {
    dims <- vapply(mats, nrow, integer(1))
    out <- matrix(0, sum(dims), sum(dims))
    start <- 0L
    for (m in mats) {
        idx <- start + seq_len(nrow(m))
        out[idx, idx] <- m
        start <- start + nrow(m)
    }
    out
}

# Independent reconstruction of the metric MD statistic from the retained fits.
independent_metric_md <- function(cfg, marker) {
    fits <- attr(cfg, "lavaan_fits")
    ids <- as.character(cfg$cluster)
    z <- list(); v <- list()
    for (id in ids) {
        fit <- fits[[id]]
        pt <- lavaan::parTable(fit)
        rows <- which(pt$op == "=~")
        vars <- pt$rhs[rows]
        ord <- c(match(marker, vars), setdiff(seq_along(vars), match(marker, vars)))
        rows <- rows[ord]
        lambda <- pt$est[rows]
        free <- pt$free[rows]
        vc <- lavaan::lavInspect(fit, "vcov")
        cl <- matrix(0, length(rows), length(rows))
        active <- which(free > 0L)
        cl[active, active] <- vc[free[active], free[active], drop = FALSE]
        jac <- cbind(-lambda[-1] / lambda[1]^2, diag(1 / lambda[1], length(lambda) - 1L))
        z[[id]] <- lambda[-1] / lambda[1]
        v[[id]] <- jac %*% cl %*% t(jac)
    }
    q <- length(z[[1]])
    J <- length(ids)
    C <- matrix(0, q * (J - 1L), q * J)
    for (j in 2:J) {
        rows <- (j - 2L) * q + seq_len(q)
        C[rows, seq_len(q)] <- -diag(q)
        C[rows, (j - 1L) * q + seq_len(q)] <- diag(q)
    }
    V <- block_diag_base(v)
    zz <- unlist(z, use.names = FALSE)
    stat <- drop(t(C %*% zz) %*% solve(C %*% V %*% t(C)) %*% (C %*% zz))
    list(statistic = stat, df = q * (J - 1L))
}

# Independent joint loading-ratio/intercept-contrast MD, optionally dropping the
# loading-intercept cross-block.
independent_scalar_md <- function(cfg, marker, keep_cross = TRUE) {
    fits <- attr(cfg, "lavaan_fits")
    ids <- as.character(cfg$cluster)
    z <- list(); v <- list()
    for (id in ids) {
        fit <- fits[[id]]
        pt <- lavaan::parTable(fit)
        load_rows <- which(pt$op == "=~")
        vars <- pt$rhs[load_rows]
        ord <- c(match(marker, vars), setdiff(seq_along(vars), match(marker, vars)))
        vars <- vars[ord]
        load_rows <- load_rows[match(vars, pt$rhs[load_rows])]
        int_rows <- which(pt$op == "~1" & pt$lhs %in% vars)
        int_rows <- int_rows[match(vars, pt$lhs[int_rows])]
        lambda <- pt$est[load_rows]
        nu <- pt$est[int_rows]
        vc <- lavaan::lavInspect(fit, "vcov")
        parameter_rows <- c(load_rows, int_rows)
        free <- pt$free[parameter_rows]
        cov_parameter <- matrix(0, length(parameter_rows), length(parameter_rows))
        active <- which(free > 0L)
        cov_parameter[active, active] <- vc[free[active], free[active], drop = FALSE]
        p <- length(vars); q <- p - 1L
        ratios <- lambda[-1L] / lambda[1L]
        contrasts <- nu[-1L] - ratios * nu[1L]
        d_ratio <- cbind(-lambda[-1L] / lambda[1L]^2, diag(1 / lambda[1L], q))
        d_common <- matrix(0, 2L * q, 2L * p)
        d_common[seq_len(q), seq_len(p)] <- d_ratio
        d_common[q + seq_len(q), seq_len(p)] <- -nu[1L] * d_ratio
        d_common[q + seq_len(q), p + 1L] <- -ratios
        d_common[q + seq_len(q), p + 1L + seq_len(q)] <- diag(q)
        if (!keep_cross) {
            cov_parameter[seq_len(p), (p + 1L):(2L * p)] <- 0
            cov_parameter[(p + 1L):(2L * p), seq_len(p)] <- 0
        }
        z[[id]] <- c(ratios, contrasts)
        v[[id]] <- d_common %*% cov_parameter %*% t(d_common)
    }
    q <- length(z[[1]])
    J <- length(ids)
    C <- matrix(0, q * (J - 1L), q * J)
    for (j in 2:J) {
        rows <- (j - 2L) * q + seq_len(q)
        C[rows, seq_len(q)] <- -diag(q)
        C[rows, (j - 1L) * q + seq_len(q)] <- diag(q)
    }
    V <- block_diag_base(v)
    zz <- unlist(z, use.names = FALSE)
    stat <- drop(t(C %*% zz) %*% solve(C %*% V %*% t(C)) %*% (C %*% zz))
    list(statistic = stat, df = q * (J - 1L))
}

test_that("robust configural fits and omnibus match direct lavaan", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    for (est in c("MLM", "MLR", "MLMV", "MLMVS")) {
        cfg <- robust_configural_fixture(est, data = dat, model = model)
        expect_identical(attr(cfg$configural, "likelihood"), "normal")
        expect_true(isTRUE(attr(cfg$configural, "is_scaled")))
        expect_true(all(c("chisq.scaled", "df.scaled", "pvalue.scaled",
            "chisq.scaling.factor") %in% names(cfg$configural)))
        expect_identical(cfg$configural_test$status, "ok")
        expect_identical(cfg$configural_test$test_family, robust_family(est))
        expect_true(all(cfg$configural$admissible))

        stats <- numeric(0); dfs <- numeric(0)
        for (id in unique(dat$cluster)) {
            ref <- lavaan::cfa(model, data = dat[dat$cluster == id, ],
                estimator = est, likelihood = "normal", meanstructure = TRUE,
                warn = FALSE)
            info <- lavaan::lavInspect(ref, "test")[[robust_family(est)]]
            stats <- c(stats, unname(as.numeric(info$stat)))
            dfs <- c(dfs, unname(as.numeric(info$df)))
            i <- match(id, cfg$configural$cluster)
            expect_equal(cfg$configural$chisq[i],
                unname(lavaan::fitMeasures(ref, "chisq")), tolerance = 1e-8)
            expect_equal(cfg$configural$chisq.scaled[i],
                unname(as.numeric(info$stat)), tolerance = 1e-8)
            expect_equal(cfg$configural$df.scaled[i],
                unname(as.numeric(info$df)), tolerance = 1e-8)
            expect_equal(cfg$configural$chisq.scaling.factor[i],
                unname(as.numeric(info$scaling.factor)), tolerance = 1e-8)
        }
        expect_equal(cfg$configural_test$statistic, sum(stats), tolerance = 1e-8)
        expect_equal(cfg$configural_test$df, sum(dfs), tolerance = 1e-8)
        expect_equal(cfg$configural_test$p_value,
            pchisq(sum(stats), sum(dfs), lower.tail = FALSE), tolerance = 1e-10)
    }
})

test_that("robust configural omnibus honors selection and retained fits", {
    cfg <- robust_configural_fixture("MLM")
    selected <- cluster_invariance(cfg$configural, clusters = c("c1", "c3"))
    expect_identical(selected$configural_test$clusters, c("c1", "c3"))
    per_cluster <- attr(cfg$configural, "robust_test")
    expect_equal(selected$configural_test$statistic,
        sum(vapply(c("c1", "c3"), function(id) per_cluster[[id]]$statistic, numeric(1))),
        tolerance = 1e-12)
    expect_error(
        cluster_invariance(cfg$configural, clusters = c("c1", "c3"),
            estimator = "MLR"),
        "not 'MLR'"
    )

    no_fits <- robust_configural_fixture("MLM", return_lavaan = FALSE)
    expect_identical(no_fits$configural_test$status, "ok")
    expect_null(attr(no_fits$configural, "lavaan_fits"))
})

test_that("robust configural rejects profile and moment input", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    expect_error(
        cluster_invariance(dat, cluster = "cluster", model = model,
            cluster.equal = "loadings", marker = "y1", estimator = "MLM",
            swain_correction = TRUE),
        "method = \"md\""
    )
    covs <- lapply(split(dat, dat$cluster), function(d) cov(d[, -1]))
    sizes <- vapply(split(dat, dat$cluster), nrow, numeric(1))
    expect_error(
        cluster_invariance(model = model, sample.cov = covs,
            sample.nobs = sizes, estimator = "MLM", swain_correction = TRUE),
        "Robust estimators require raw data"
    )
})

test_that("fresh robust Swain matches cluster_fit for each reported test family", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    measures <- c("chisq", "df", "pvalue", "rmsea", "chisq.scaled", "df.scaled",
        "pvalue.scaled", "rmsea.scaled", "chisq.scaling.factor")
    for (est in c("MLM", "MLR", "MLMV", "MLMVS")) {
        plain <- robust_configural_fixture(est, return_lavaan = FALSE)
        opt_in <- robust_configural_fixture(est, return_lavaan = FALSE,
            swain_correction = TRUE)
        cfg <- opt_in$configural
        ref <- cluster_fit(dat, "cluster", model, constraint = "none",
            estimator = est, likelihood = "normal", meanstructure = TRUE,
            fit_measures = measures, swain_correction = TRUE, warn = FALSE)
        corrected <- c("c.swain", "chisq.scaled.swain", "pvalue.scaled.swain",
            "rmsea.scaled.swain", "chisq.swain", "pvalue.swain", "rmsea.swain",
            "pvalue.swain.adj", "pvalue.scaled.swain.adj")
        expect_true(all(corrected %in% names(cfg)))
        expect_true(all(is.finite(as.matrix(cfg[corrected]))))
        expect_identical(cfg$cluster, ref$cluster)
        expect_equal(unname(as.matrix(cfg[c(measures, corrected)])),
            unname(as.matrix(ref[c(measures, corrected)])), tolerance = 1e-8)
        expect_equal(lapply(names(plain$configural), function(nm) cfg[[nm]]),
            lapply(names(plain$configural), function(nm) plain$configural[[nm]]))
        expect_false(any(corrected %in% names(plain$configural)))
        expect_false(attr(plain$configural, "swain_correction"))
        expect_true(attr(cfg, "swain_correction"))
        expect_false(any(c("df.swain", "df.scaled.swain", "rmsea.robust.swain") %in% names(cfg)))
        expect_null(attr(cfg, "lavaan_fits"))
        expect_identical(attr(cfg, "robust_test"), attr(plain$configural, "robust_test"))
        expect_identical(attr(cfg, "test_components"), attr(plain$configural, "test_components"))
        expect_identical(opt_in$configural_test, plain$configural_test)
        expect_equal(cfg$chisq.scaled.swain, cfg$chisq.scaled * cfg$c.swain)
        expect_equal(cfg$pvalue.scaled.swain,
            pchisq(cfg$chisq.scaled.swain, cfg$df.scaled, lower.tail = FALSE))
        if (est == "MLMV") {
            shifts <- vapply(attr(cfg, "robust_test"), `[[`, numeric(1), "shift_parameter")
            expect_true(any(abs(shifts) > 1e-6))
        }
        if (est == "MLMVS") {
            expect_true(any(abs(cfg$df.scaled - round(cfg$df.scaled)) > 1e-6))
            expect_true(any(abs(cfg$chisq.swain - cfg$chisq * cfg$c.swain) > 1e-6))
            expect_error(pool_cluster_chisq(cfg, pooling = "satterthwaite"), "use_swain = FALSE")
            pool <- function(x) pool_cluster_chisq(x, use_swain = FALSE, pooling = "satterthwaite")
            expect_equal(pool(cfg), pool(plain$configural))
        }
        if (est %in% c("MLMV", "MLMVS")) {
            expect_error(pool_cluster_chisq(cfg), "Scaled pooling is not supported")
        } else {
            expect_identical(attr(pool_cluster_chisq(cfg), "chisq_col"), "chisq.scaled.swain")
            expect_identical(attr(pool_cluster_chisq(cfg, use_swain = FALSE), "chisq_col"),
                "chisq.scaled")
        }
    }
})

test_that("robust Swain uses fitted sample sizes and the likelihood convention", {
    dat <- robust_invariance_data()
    dat$y1[1L] <- NA_real_
    for (lik in c("normal", "wishart")) {
        cfg <- robust_configural_fixture("MLR", data = dat, likelihood = lik,
            return_lavaan = FALSE, swain_correction = TRUE, adjust = "none")$configural
        expect_equal(cfg$n_j, c(79, 90, 100))
        expect_equal(cfg$c.swain,
            .swain_correction_factor(cfg$df.scaled, cfg$n_j, p = 4, n_minus = lik == "wishart"))
        expect_false(any(grepl("\\.adj$", names(cfg))))
    }
})

test_that("restricted observed means withhold robust Swain, not fit inference", {
    model <- "f =~ y1 + y2 + y3 + y4\n y1 ~ 0*1"
    plain <- robust_configural_fixture("MLR", model = model, return_lavaan = FALSE)
    opt_in <- robust_configural_fixture("MLR", model = model, return_lavaan = FALSE,
        swain_correction = TRUE)
    cfg <- opt_in$configural
    expect_true(all(cfg$admissible))
    expect_true(all(is.finite(cfg$chisq.scaled)))
    expect_true(all(grepl("restrictions on the observed means", cfg$note)))
    expect_true(all(is.na(as.matrix(cfg[grep("\\.swain($|\\.adj$)", names(cfg))]))))
    expect_identical(cfg$admissibility_note, plain$configural$admissibility_note)
    expect_identical(opt_in$configural_test, plain$configural_test)
    expect_identical(cluster_invariance(cfg, swain_correction = TRUE)$configural, cfg)
})

test_that("robust Swain adjusts fresh selections and preserves stored diagnostics", {
    full <- robust_configural_fixture("MLR", return_lavaan = FALSE, swain_correction = TRUE)
    ids <- c("c3", "c1")
    fresh <- robust_configural_fixture("MLR", return_lavaan = FALSE,
        clusters = ids, swain_correction = TRUE)
    stored <- cluster_invariance(full$configural, clusters = ids)$configural
    expect_identical(fresh$configural$cluster, stored$cluster)
    for (col in c("pvalue", "pvalue.scaled", "pvalue.swain", "pvalue.scaled.swain")) {
        adj <- paste0(col, ".adj")
        expect_equal(fresh$configural[[adj]], p.adjust(fresh$configural[[col]], "BH"))
        expect_equal(stored[[adj]], full$configural[[adj]][full$configural$cluster %in% ids])
    }
    expect_identical(cluster_invariance(full$configural, clusters = ids,
        swain_correction = FALSE, adjust = NULL)$configural, stored)
    expect_identical(cluster_invariance(full$configural, clusters = ids,
        swain_correction = TRUE, adjust = NULL)$configural, stored)
    projected <- stored[, setdiff(names(stored), "chisq.scaled.swain")]
    expect_true(attr(projected, "swain_correction"))
    expect_error(
        cluster_invariance(projected, swain_correction = TRUE),
        "do not contain.*chisq.scaled.swain"
    )
})

test_that("robust metric MD matches an independent Wald reconstruction", {
    for (est in c("MLM", "MLR", "MLMV", "MLMVS")) {
        cfg <- robust_configural_fixture(est)$configural
        md <- cluster_metric(cfg, marker = "y1", method = "md")
        ref <- independent_metric_md(cfg, "y1")
        expect_equal(md$md$Q, ref$statistic, tolerance = 1e-8)
        expect_identical(md$md$df, ref$df)
        expect_identical(md$diagnostics$covariance_mode, "robust")
        expect_match(md$md$covariance_source, "robust parameter covariance")
    }
})

test_that("robust scalar MD uses the full joint covariance", {
    dat <- robust_invariance_data(seed = 99)
    cfg <- robust_configural_fixture("MLR", data = dat)$configural
    scalar <- cluster_scalar(cfg, marker = "y1", method = "md")
    full <- independent_scalar_md(cfg, "y1", keep_cross = TRUE)
    drop <- independent_scalar_md(cfg, "y1", keep_cross = FALSE)
    expect_equal(scalar$md$Q, full$statistic, tolerance = 1e-8)
    expect_identical(scalar$md$df, full$df)
    expect_false(isTRUE(all.equal(full$statistic, drop$statistic)))
})

retained_fiml_fixture <- function(dat, missing = "fiml", se = "robust.huber.white",
                                  estimator = "MLR", swain_correction = FALSE) {
    cluster_fit(dat, cluster = "cluster", model = "f =~ y1 + y2 + y3 + y4",
        constraint = "none", estimator = estimator, likelihood = "normal",
        missing = missing, meanstructure = TRUE, std.lv = TRUE, se = se,
        information = "observed", store.vcov = TRUE, return_lavaan = TRUE,
        swain_correction = swain_correction, adjust = NULL, warn = FALSE)
}

fiml_md_reference <- function(fit) {
    theta <- lavaan::coef(fit)
    n <- lavaan::lavInspect(fit, "nobs")
    scores <- lavaan::lavScores(fit)
    expect_equal(nrow(scores), as.integer(n))
    expect_identical(colnames(scores), names(theta))
    inv_info <- solve(lavaan::lavInspect(fit, "information.observed"))
    sandwich <- inv_info %*% crossprod(scores / n) %*% t(inv_info)
    expect_equal(unname(sandwich), unname(lavaan::vcov(fit)), tolerance = 1e-8)

    transform <- function(b) {
        names(b) <- names(theta)
        items <- paste0("y", c(2, 1, 3, 4))
        load <- b[paste0("f=~", items)]
        intercept <- b[paste0(items, "~1")]
        ratio <- load[-1L] / load[1L]
        c(ratio, intercept[-1L] - ratio * intercept[1L])
    }
    jac <- vapply(seq_along(theta), function(k) {
        step <- replace(numeric(length(theta)), k, 1e-5)
        (transform(theta + step) - transform(theta - step)) / 2e-5
    }, numeric(6L))
    list(est = unname(transform(theta)), covariance = jac %*% sandwich %*% t(jac))
}

expect_fiml_md <- function(ans, refs, coord) {
    p <- length(coord)
    j <- length(refs)
    z <- unlist(lapply(refs, function(x) x$est[coord]), use.names = FALSE)
    covs <- lapply(refs, function(x) x$covariance[coord, coord, drop = FALSE])
    v <- block_diag_base(covs)
    design <- kronecker(matrix(1, j, 1L), diag(p))
    contrasts <- kronecker(cbind(-1, diag(j - 1L)), diag(p))
    d <- drop(contrasts %*% z)
    q <- drop(crossprod(d, solve(contrasts %*% v %*% t(contrasts), d)))
    df <- p * (j - 1L)
    cov_common <- solve(crossprod(design, solve(v, design)))
    common <- drop(cov_common %*% crossprod(design, solve(v, z)))
    expect_equal(ans$md$Q, q, tolerance = 1e-6)
    expect_equal(ans$md$df, df)
    expect_equal(ans$md$p_value, pchisq(q, df, lower.tail = FALSE), tolerance = 1e-6)
    expect_equal(unname(ans$md$covariance), cov_common, tolerance = 1e-6)
    expect_equal(unname(ans$common$md), common, tolerance = 1e-6)
    for (i in seq_along(refs)) {
        summary <- ans$diagnostics$loading_summaries[[i]]
        expect_equal(unname(summary$covariance), unname(covs[[i]]), tolerance = 1e-6)
        expect_null(summary$moments)
    }
}

test_that("retained MLR FIML MD uses the observed-data sandwich under MCAR and MAR", {
    complete <- robust_invariance_data(n_j = c(290, 330, 370))
    complete$y3[complete$cluster == "c3"] <- 1.2 * complete$y3[complete$cluster == "c3"]
    for (mar in c(FALSE, TRUE)) {
        set.seed(104)
        dat <- complete
        lp <- -1 + 0.4 * match(dat$cluster, c("c1", "c2", "c3")) +
            if (mar) 0.8 * dat$y1 else 0
        dat$y3[runif(nrow(dat)) < plogis(lp)] <- NA
        dat$y4[runif(nrow(dat)) < 0.15] <- NA
        dat <- rbind(dat, data.frame(cluster = "c1", y1 = NA, y2 = NA, y3 = NA, y4 = NA))
        cfg <- retained_fiml_fixture(dat, swain_correction = mar)
        expect_true(all(cfg$admissible))
        expect_equal(cfg$n_j, c(290, 330, 370))
        expect_gt(sum(cfg$n_j), sum(complete.cases(dat)))

        direct <- lapply(split(dat, dat$cluster), function(d) lavaan::cfa(
            "f =~ y1 + y2 + y3 + y4", data = d, estimator = "MLR",
            missing = "ml", likelihood = "normal", meanstructure = TRUE,
            std.lv = TRUE, warn = FALSE))
        retained <- cluster_lavaan_fits(cfg)
        for (id in names(direct)) {
            expect_equal(lavaan::coef(retained[[id]]), lavaan::coef(direct[[id]]))
            expect_equal(lavaan::vcov(retained[[id]]), lavaan::vcov(direct[[id]]))
        }
        refs <- lapply(direct, fiml_md_reference)
        metric <- cluster_metric(cfg, marker = "y2", method = "md")
        scalar <- cluster_scalar(cfg, marker = "y2", method = "md")
        expect_fiml_md(metric, refs, 1:3)
        expect_fiml_md(scalar, refs, 1:6)
        expect_gt(abs(scalar$md$Q - independent_scalar_md(cfg, "y2", keep_cross = FALSE)$statistic),
                  1e-4)

        reused <- cluster_invariance(cfg, cluster.equal = c("loadings", "intercepts"),
            marker = "y2", method = "md", swain_correction = mar)
        expect_identical(reused$configural, cfg)
        if (mar) expect_true(all(is.finite(cfg$chisq.scaled.swain)))
        expect_identical(reused$configural_test$status, "unavailable")
        expect_match(reused$configural_test$reason, "Missing-data handling")
        expect_equal(reused$result$md, scalar$md)
    }
})

test_that("complete-data FIML and normal listwise MLR give the same MD results", {
    dat <- robust_invariance_data(n_j = c(270, 310, 350))
    fiml <- retained_fiml_fixture(dat)
    listwise <- retained_fiml_fixture(dat, missing = "listwise")
    for (id in fiml$cluster) {
        f <- cluster_lavaan_fits(fiml)[[id]]
        l <- cluster_lavaan_fits(listwise)[[id]]
        expect_equal(lavaan::coef(f), lavaan::coef(l), tolerance = 1e-6)
        expect_equal(lavaan::vcov(f), lavaan::vcov(l), tolerance = 1e-6)
    }
    for (fit_md in list(cluster_metric, cluster_scalar)) {
        f <- fit_md(fiml, marker = "y2", method = "md")
        l <- fit_md(listwise, marker = "y2", method = "md")
        expect_equal(f$common, l$common, tolerance = 1e-6)
        expect_equal(f$md, l$md, tolerance = 1e-6)
    }

    fits <- attr(fiml, "lavaan_fits")
    fits[["c2"]] <- cluster_lavaan_fits(listwise)[["c2"]]
    attr(fiml, "lavaan_fits") <- fits
    expect_error(cluster_metric(fiml, "y2", method = "md"), "c2.*missing-data mode")
    expect_s3_class(cluster_scalar(fiml, "y2", method = "md", clusters = c("c1", "c3")),
        "cluster_scalar")
})

test_that("retained FIML MD rejects other covariance methods and missing modes", {
    dat <- robust_invariance_data(n_j = c(200, 230, 260))
    dat$y3[seq(1L, nrow(dat), by = 5L)] <- NA
    good <- retained_fiml_fixture(dat)
    wrong_se <- retained_fiml_fixture(dat, se = "standard")
    wrong_missing <- retained_fiml_fixture(dat, missing = "ml.x")
    ordinary <- retained_fiml_fixture(dat, estimator = "ML", se = "standard")
    expect_error(cluster_metric(wrong_se, "y2", method = "md"), "HC0")
    expect_error(cluster_scalar(wrong_missing, "y2", method = "md"), "requires listwise")
    expect_error(cluster_scalar(ordinary, "y2", method = "md"), "ordinary ML requires Wishart")
    for (fit_profile in list(cluster_metric, cluster_scalar)) {
        expect_error(fit_profile(good, "y2", method = "profile"), 'method = "md"')
    }
    expect_error(cluster_invariance(dat, "cluster", "f =~ y1 + y2 + y3 + y4",
        estimator = "MLR", missing = "fiml"), "Unknown arguments: `missing`")

    # Check lavaan's resolved overrides even if the basic MLR options match.
    opts <- lavaan::lavInspect(cluster_lavaan_fits(good)[[1L]], "options")
    for (override in list(list(information.bread = "expected"),
                          list(information.meat = "expected"),
                          list(information.meat.hc = "HC1"),
                          list(observed.information = rep("h1", 2L)))) {
        expect_error(clustinvar:::.md_covariance_mode(utils::modifyList(opts, override)),
            "Hessian bread")
    }
})

test_that("ordinary ML invariance is unchanged by robust support", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model)
    expect_null(cfg$configural_test)
    metric <- cluster_invariance(dat, cluster = "cluster", model = model,
        cluster.equal = "loadings", marker = "y1", method = "md")
    expect_identical(metric$result$diagnostics$covariance_mode, "model.based")
    expect_match(metric$result$md$covariance_source, "model-based")
})

test_that("robust cluster_fit objects can be reused by cluster_invariance", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_fit(dat, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "MLM",
        likelihood = "normal", meanstructure = TRUE, se = "robust.sem",
        information = "expected", store.vcov = TRUE,
        return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL)
    out <- cluster_invariance(cfg)
    expect_identical(out$configural_test$status, "ok")
    expect_identical(out$configural_test$test_family, "satorra.bentler")
    metric <- cluster_invariance(cfg, cluster.equal = "loadings",
        marker = "y1", method = "md")
    expect_true(is.finite(metric$result$md$Q))
    expect_identical(metric$result$diagnostics$covariance_mode, "robust")
})

test_that("robust configural omnibus works without retained lavaan fits", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_fit(dat, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "MLM",
        likelihood = "normal", store.vcov = FALSE, return_lavaan = FALSE,
        swain_correction = FALSE, adjust = NULL)
    out <- cluster_invariance(cfg)
    expect_identical(out$configural_test$status, "ok")
    expect_equal(out$configural_test$statistic,
        sum(cfg$chisq.scaled), tolerance = 1e-10)
    expect_equal(out$configural_test$df, sum(cfg$df.scaled), tolerance = 1e-10)
    for (id in unique(dat$cluster)) {
        ref <- lavaan::cfa(model, data = dat[dat$cluster == id, ],
            estimator = "MLM", likelihood = "normal", meanstructure = TRUE,
            warn = FALSE)
        info <- lavaan::lavInspect(ref, "test")[["satorra.bentler"]]
        i <- match(id, cfg$cluster)
        expect_equal(cfg$chisq.scaled[i], unname(as.numeric(info$stat)),
            tolerance = 1e-8)
    }
})

test_that("no-fit omnibus rejects contradictory provenance tests", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_fit(dat, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "MLMVS",
        likelihood = "normal", store.vcov = FALSE, return_lavaan = FALSE,
        swain_correction = FALSE, adjust = NULL)
    out <- cluster_invariance(cfg)
    expect_identical(out$configural_test$status, "ok")
    expect_identical(out$configural_test$test_family, "mean.var.adjusted")

    prov <- attr(cfg, "provenance")
    prov[["c2"]]$test <- "standard,scaled.shifted"
    attr(cfg, "provenance") <- prov
    bad <- cluster_invariance(cfg)
    expect_identical(bad$configural_test$status, "unavailable")
    expect_match(bad$configural_test$reason, "c2")

    prov <- attr(cfg, "provenance")
    prov[["c2"]]$test <- NA_character_
    attr(cfg, "provenance") <- prov
    missing <- cluster_invariance(cfg)
    expect_identical(missing$configural_test$status, "unavailable")

    prov <- attr(cfg, "provenance")
    prov[["c2"]]$test <- "standard, mean.var.adjusted"
    attr(cfg, "provenance") <- prov
    whitespace <- cluster_invariance(cfg)
    expect_identical(whitespace$configural_test$status, "ok")
})

test_that("configural omnibus rejects unsupported retained-fit provenance", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"

    # A real robust fit with lavaan's FIML handling must not be treated as
    # listwise/complete-data robust inference, even when its robust test exists.
    fiml <- cluster_fit(dat, cluster = "cluster", model = model,
        constraint = "none", estimator = "MLR", missing = "fiml",
        se = "robust.huber.white", information = "observed",
        store.vcov = TRUE, return_lavaan = TRUE,
        swain_correction = FALSE, adjust = NULL)
    fiml_out <- cluster_invariance(fiml)
    expect_identical(fiml_out$configural_test$status, "unavailable")
    expect_match(fiml_out$configural_test$reason, "Missing-data handling")

    # Without fits, retained robust-test statistics still require provenance
    # confirming continuous outcomes and listwise handling.
    nofit <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLM", return_lavaan = FALSE)
    prov <- attr(nofit$configural, "provenance")
    prov[["c2"]]$categorical <- "TRUE"
    attr(nofit$configural, "provenance") <- prov
    rt <- attr(nofit$configural, "robust_test")
    attr(nofit$configural, "robust_test") <- rt
    categorical_out <- cluster_invariance(nofit$configural)
    expect_identical(categorical_out$configural_test$status, "unavailable")
    expect_match(categorical_out$configural_test$reason, "Categorical outcomes")

    prov_supported <- attr(nofit$configural, "provenance")
    attr(nofit$configural, "provenance") <- NULL
    no_provenance <- cluster_invariance(nofit$configural)
    expect_identical(no_provenance$configural_test$status, "unavailable")
    expect_match(no_provenance$configural_test$reason, "fitting provenance")

    prov <- prov_supported
    prov[["c2"]]$categorical <- "FALSE"
    prov[["c2"]]$estimator.effective <- "GLS"
    attr(nofit$configural, "provenance") <- prov
    effective_out <- cluster_invariance(nofit$configural)
    expect_identical(effective_out$configural_test$status, "unavailable")
    expect_match(effective_out$configural_test$reason, "Effective estimator")
})

test_that("mixed robust families are unavailable but a homogeneous subset works", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLM", return_lavaan = FALSE)
    attr(cfg$configural, "robust_test") <- NULL
    prov <- attr(cfg$configural, "provenance")
    prov[["c2"]]$estimator <- "MLMV"
    prov[["c2"]]$test <- "standard,scaled.shifted"
    attr(cfg$configural, "provenance") <- prov
    mixed <- cluster_invariance(cfg$configural)
    expect_identical(mixed$configural_test$status, "unavailable")
    expect_match(mixed$configural_test$reason, "different robust test families")

    subset <- cluster_invariance(cfg$configural, clusters = c("c1", "c3"))
    expect_identical(subset$configural_test$status, "ok")
    expect_identical(subset$configural_test$test_family, "satorra.bentler")
})

test_that("scaled pooling guard uses real shifted fits and raw pooling", {
    for (est in c("MLMV", "MLMVS")) {
        cfg <- robust_configural_fixture(est, return_lavaan = FALSE)
        expect_error(pool_cluster_chisq(cfg$configural, use_swain = FALSE),
            "Scaled pooling is not supported")
        expect_error(pool_cluster_chisq(cfg$configural, chisq_col = "chisq.scaled",
            use_swain = FALSE), "Scaled pooling is not supported")
        raw <- pool_cluster_chisq(cfg$configural, chisq_col = "chisq",
            use_swain = FALSE)
        expect_equal(raw$chisq, sum(cfg$configural$chisq), tolerance = 1e-10)
        expect_equal(raw$df, sum(cfg$configural$df), tolerance = 1e-10)
    }
    shifted_with_fits <- robust_configural_fixture("MLMV")$configural
    attr(shifted_with_fits, "provenance") <- NULL
    attr(shifted_with_fits, "robust_test") <- NULL
    expect_error(pool_cluster_chisq(shifted_with_fits, use_swain = FALSE),
        "Scaled pooling is not supported")

    mlm <- robust_configural_fixture("MLM", return_lavaan = FALSE)
    components_only <- mlm$configural
    attr(components_only, "provenance") <- NULL
    attr(components_only, "robust_test") <- NULL
    attr(components_only, "lavaan_fits") <- NULL
    attr(components_only, "test_components") <- setNames(
        lapply(seq_len(nrow(components_only)), function(i) {
            list(selected_test = "mean.var.adjusted")
        }), as.character(components_only$cluster))
    expect_error(pool_cluster_chisq(components_only, use_swain = FALSE),
        "Scaled pooling is not supported")
    expect_true(is.finite(pool_cluster_chisq(mlm$configural, use_swain = FALSE)$chisq))

    # robust_test alone must also trigger the guard
    shifted <- mlm$configural
    attr(shifted, "provenance") <- NULL
    attr(shifted, "robust_test") <- list(
        c1 = list(test = "scaled.shifted"),
        c2 = list(test = "scaled.shifted"),
        c3 = list(test = "scaled.shifted")
    )
    expect_error(pool_cluster_chisq(shifted, use_swain = FALSE),
        "Scaled pooling is not supported")

    # Selecting away the shifted cluster restores scaled pooling.
    mixed <- mlm$configural
    prov <- attr(mixed, "provenance")
    prov[["c2"]]$test <- "standard,scaled.shifted"
    attr(mixed, "provenance") <- prov
    expect_true(is.finite(
        pool_cluster_chisq(mixed, clusters = c("c1", "c3"), use_swain = FALSE)$chisq
    ))

    # Genuinely provenance-free legacy objects keep backward-compatible pooling.
    legacy <- mlm$configural
    attr(legacy, "provenance") <- NULL
    attr(legacy, "robust_test") <- NULL
    expect_true(is.finite(pool_cluster_chisq(legacy, use_swain = FALSE)$chisq))
})

test_that("shifted scalar MD matches an independent joint reconstruction", {
    dat <- robust_invariance_data(seed = 99)
    cfg <- robust_configural_fixture("MLMV", data = dat)$configural
    scalar <- cluster_scalar(cfg, marker = "y1", method = "md")
    full <- independent_scalar_md(cfg, "y1", keep_cross = TRUE)
    expect_equal(scalar$md$Q, full$statistic, tolerance = 1e-8)
    expect_equal(scalar$md$p_value,
        pchisq(scalar$md$Q, scalar$md$df, lower.tail = FALSE),
        tolerance = 1e-10)
    expect_equal(scalar$md$log_p_value,
        pchisq(scalar$md$Q, scalar$md$df, lower.tail = FALSE, log.p = TRUE),
        tolerance = 1e-10)
})

test_that("MD Q is independent of configural correction metadata", {
    cfg <- robust_configural_fixture("MLM")
    expect_gt(stats::sd(cfg$configural$chisq.scaling.factor), 0)
    expect_true(any(abs(cfg$configural$chisq.scaled - cfg$configural$chisq) > 1e-6))
    expect_true(any(cfg$configural$pvalue.adj != cfg$configural$pvalue))

    md_before <- cluster_metric(cfg$configural, marker = "y1", method = "md")
    modified <- cfg$configural
    modified$chisq.scaled <- modified$chisq.scaled * 2
    modified$df.scaled <- modified$df.scaled + 1
    modified$chisq.scaling.factor <- modified$chisq.scaling.factor * 0.5
    modified$pvalue.scaled <- rep(0.001, nrow(modified))
    attr(modified, "swain_correction") <- TRUE
    attr(modified, "adjust") <- "none"
    md_after <- cluster_metric(modified, marker = "y1", method = "md")
    expect_equal(md_after$md$Q, md_before$md$Q, tolerance = 1e-10)
    expect_equal(md_after$md$p_value, md_before$md$p_value, tolerance = 1e-10)
})

test_that("robust and model-based covariance produce different metric Q", {
    set.seed(7)
    n_j <- c(80, 90, 100)
    dat <- do.call(rbind, lapply(seq_along(n_j), function(j) {
        eta <- rnorm(n_j[j])
        e <- matrix(rnorm(n_j[j] * 4), n_j[j], 4)
        e <- (e - mean(e)) / stats::sd(e)
        e <- e + 0.8 * (e^2 - 1)
        data.frame(cluster = paste0("c", j),
            y1 = 0.8 * eta + e[, 1], y2 = 0.9 * eta + e[, 2],
            y3 = 1.0 * eta + e[, 3], y4 = 0.7 * eta + e[, 4])
    }))
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg_ml <- cluster_fit(dat, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "ML", likelihood = "wishart",
        meanstructure = TRUE, se = "standard", information = "expected",
        store.vcov = TRUE, return_lavaan = TRUE, swain_correction = FALSE,
        adjust = NULL)
    cfg_robust <- cluster_fit(dat, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "MLM", likelihood = "wishart",
        meanstructure = TRUE, se = "robust.sem", information = "expected",
        store.vcov = TRUE, return_lavaan = TRUE, swain_correction = FALSE,
        adjust = NULL)
    q_ml <- cluster_metric(cfg_ml, marker = "y1", method = "md")$md$Q
    q_robust <- cluster_metric(cfg_robust, marker = "y1", method = "md")$md$Q
    expect_equal(lapply(attr(cfg_ml, "lavaan_fits"), lavaan::coef),
        lapply(attr(cfg_robust, "lavaan_fits"), lavaan::coef), tolerance = 1e-8)
    expect_equal(lapply(attr(cfg_ml, "lavaan_fits"), function(f) as.numeric(lavaan::fitMeasures(f, "chisq"))),
        lapply(attr(cfg_robust, "lavaan_fits"), function(f) as.numeric(lavaan::fitMeasures(f, "chisq"))),
        tolerance = 1e-8)
    expect_false(isTRUE(all.equal(q_ml, q_robust)))
})

test_that("selection aligns all cluster-keyed metadata", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLM", return_lavaan = TRUE)
    sel <- cluster_invariance(cfg$configural, clusters = c("c3", "c1"))
    expect_identical(sel$configural$cluster, c("c1", "c3"))
    expect_identical(names(attr(sel$configural, "lavaan_fits")), c("c1", "c3"))
    expect_identical(names(attr(sel$configural, "provenance")), c("c1", "c3"))
    expect_identical(names(attr(sel$configural, "robust_test")), c("c1", "c3"))
    md <- cluster_metric(sel$configural, marker = "y1", method = "md")
    expect_identical(names(md$md$contributions), c("c1", "c3"))
    expect_equal(sum(md$md$contributions), md$md$Q, tolerance = 1e-10)
    direct <- cluster_metric(sel$configural, marker = "y1", method = "md")
    expect_equal(md$md$contributions, direct$md$contributions, tolerance = 1e-10)
})

test_that("filter_clusters aligns robust metadata", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLM", return_lavaan = TRUE)
    cfg$configural$admissible[2] <- FALSE
    filtered <- filter_clusters(cfg$configural, verbose = FALSE)
    expect_identical(as.character(filtered$cluster), c("c1", "c3"))
    expect_identical(names(attr(filtered, "lavaan_fits")), c("c1", "c3"))
    expect_identical(names(attr(filtered, "provenance")), c("c1", "c3"))
    expect_identical(names(attr(filtered, "robust_test")), c("c1", "c3"))
    out <- cluster_invariance(filtered)
    expect_identical(out$configural_test$status, "ok")
})

test_that("configural omnibus handles saturated and invalid blocks", {
    make_obj <- function(rt, df) {
        prov <- lapply(seq_len(nrow(df)), function(i) {
            list(estimator = "MLM", estimator.effective = "ML",
                test = "standard,satorra.bentler", likelihood = "normal",
                std.ov = "FALSE", unweighted = "TRUE", single.group = "TRUE",
                single.level = "TRUE", unbounded = "TRUE",
                missing = "listwise", categorical = "FALSE")
        })
        names(prov) <- df$cluster
        clustinvar:::new_cluster_fit(df, constraint = "none",
            fit_measures = c("chisq", "df", "pvalue", "chisq.scaled",
                "df.scaled", "pvalue.scaled", "chisq.scaling.factor"),
            is_scaled = TRUE,
            chisq_family = list(chisq = "chisq.scaled", df = "df.scaled",
                pvalue = "pvalue.scaled", rmsea = "rmsea.scaled"),
            swain_correction = FALSE, adjust = NULL, P = 4,
            provenance = prov, robust_test = rt)
    }
    base_df <- data.frame(cluster = c("c1", "c2"), n_j = c(80, 90),
        chisq = c(0, 2), df = c(0, 1), pvalue = c(NA, 0.15),
        chisq.scaled = c(0, 1.8), df.scaled = c(0, 1),
        pvalue.scaled = c(NA, 0.18), chisq.scaling.factor = c(NA, 1.2),
        admissible = c(TRUE, TRUE), admissibility_note = c("", ""),
        note = c("", ""), stringsAsFactors = FALSE)
    rt <- list(
        c1 = list(estimator = "MLM", test = "satorra.bentler", statistic = NA_real_,
            df = 0, p_value = NA_real_, scaling_factor = NA_real_, shift_parameter = NA_real_),
        c2 = list(estimator = "MLM", test = "satorra.bentler", statistic = 1.8,
            df = 1, p_value = 0.18, scaling_factor = 1.2, shift_parameter = NA_real_)
    )
    om <- clustinvar:::.configural_omnibus(make_obj(rt, base_df))
    expect_equal(om$statistic, 1.8)
    expect_equal(om$df, 1)
    expect_equal(om$p_value, pchisq(1.8, 1, lower.tail = FALSE))

    duplicated <- make_obj(rt, base_df)[c(1L, 1L, 2L), , drop = FALSE]
    om_dup <- clustinvar:::.configural_omnibus(duplicated)
    expect_identical(om_dup$status, "unavailable")
    expect_match(om_dup$reason, "unique and non-missing")

    missing_id <- make_obj(rt, base_df)
    missing_id$cluster[1L] <- NA_character_
    om_missing <- clustinvar:::.configural_omnibus(missing_id)
    expect_identical(om_missing$status, "unavailable")
    expect_match(om_missing$reason, "unique and non-missing")

    inadmissible_df <- base_df
    inadmissible_df$admissible[2L] <- FALSE
    om_inadmissible <- clustinvar:::.configural_omnibus(
        make_obj(rt, inadmissible_df))
    expect_identical(om_inadmissible$status, "unavailable")
    expect_match(om_inadmissible$reason, "inadmissible")

    malformed <- rt
    malformed$c2$statistic <- -20
    om_negative <- clustinvar:::.configural_omnibus(make_obj(malformed, base_df))
    expect_identical(om_negative$status, "unavailable")
    expect_match(om_negative$reason, "invalid robust statistic")
    malformed$c2$statistic <- character()
    om_empty <- clustinvar:::.configural_omnibus(make_obj(malformed, base_df))
    expect_identical(om_empty$status, "unavailable")
    expect_match(om_empty$reason, "Invalid robust statistic")
    malformed$c2 <- "not a robust-test record"
    om_bad_record <- clustinvar:::.configural_omnibus(make_obj(malformed, base_df))
    expect_identical(om_bad_record$status, "unavailable")
    expect_match(om_bad_record$reason, "does not match verified provenance")

    all_sat <- rt
    all_sat$c2$statistic <- NA_real_
    all_sat$c2$df <- 0
    all_sat$c2$scaling_factor <- NA_real_
    om_sat <- clustinvar:::.configural_omnibus(make_obj(all_sat, base_df))
    expect_equal(om_sat$statistic, 0)
    expect_equal(om_sat$df, 0)
    expect_true(is.na(om_sat$p_value))
    expect_identical(om_sat$status, "not_testable")

    nonzero <- rt
    nonzero$c1$statistic <- 0.5
    nonzero$c1$df <- 0
    om_bad <- clustinvar:::.configural_omnibus(make_obj(nonzero, base_df))
    expect_identical(om_bad$status, "unavailable")
    expect_match(om_bad$reason, "Saturated")
})

test_that("MLMVS reports fractional corrected df", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLMVS", return_lavaan = FALSE)
    expect_false(all(cfg$configural$df.scaled == round(cfg$configural$df.scaled)))
    expect_equal(cfg$configural_test$df, sum(cfg$configural$df.scaled),
        tolerance = 1e-10)
})

test_that("robust Wishart configural matches direct lavaan", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLR", likelihood = "wishart", return_lavaan = FALSE)
    expect_identical(attr(cfg$configural, "likelihood"), "wishart")
    for (id in unique(dat$cluster)) {
        ref <- lavaan::cfa(model, data = dat[dat$cluster == id, ],
            estimator = "MLR", likelihood = "wishart", meanstructure = TRUE,
            warn = FALSE)
        info <- lavaan::lavInspect(ref, "test")[["yuan.bentler.mplus"]]
        i <- match(id, cfg$configural$cluster)
        expect_equal(cfg$configural$chisq.scaled[i],
            unname(as.numeric(info$stat)), tolerance = 1e-8)
        expect_equal(cfg$configural$df.scaled[i],
            unname(as.numeric(info$df)), tolerance = 1e-8)
    }
})

test_that("MD df formulas follow (P-1)(J-1) and 2(P-1)(J-1)", {
    dat <- robust_invariance_data(seed = 5, n_j = c(80, 90))[, c("cluster", "y1", "y2", "y3")]
    model <- "f =~ y1 + y2 + y3"
    cfg <- robust_configural_fixture("MLM", data = dat, model = model)$configural
    met <- cluster_metric(cfg, marker = "y1", method = "md")
    sca <- cluster_scalar(cfg, marker = "y1", method = "md")
    expect_identical(met$md$df, (3L - 1L) * (2L - 1L))
    expect_identical(sca$md$df, 2L * (3L - 1L) * (2L - 1L))
})

test_that("reused robust MD matches direct metric MD", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- robust_configural_fixture("MLM")
    direct <- cluster_metric(cfg$configural, marker = "y1", method = "md")
    out <- cluster_invariance(cfg$configural, cluster.equal = "loadings",
        marker = "y1", method = "md")
    expect_equal(out$result$md$Q, direct$md$Q, tolerance = 1e-10)
    expect_equal(out$result$common$md, direct$common$md, tolerance = 1e-10)
    # Keep one raw wrapper dispatch check per level; Wald oracles above
    # deliberately use the retained configural fit instead of refitting.
    raw_metric <- cluster_invariance(dat, cluster = "cluster", model = model,
        cluster.equal = "loadings", marker = "y1", method = "md", estimator = "MLM",
        swain_correction = TRUE)
    expect_equal(raw_metric$result$md$Q, direct$md$Q, tolerance = 1e-10)
    expect_true(all(is.finite(raw_metric$configural$chisq.scaled.swain)))
    expect_identical(raw_metric$configural_test, cfg$configural_test)
    raw_scalar <- cluster_invariance(dat, cluster = "cluster", model = model,
        cluster.equal = c("loadings", "intercepts"), marker = "y1",
        method = "md", estimator = "MLM", swain_correction = TRUE)
    direct_scalar <- cluster_scalar(cfg$configural, marker = "y1", method = "md")
    expect_equal(raw_scalar$result$md$Q, direct_scalar$md$Q, tolerance = 1e-10)
})

test_that("robust MD requires retained lavaan fits", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLM", return_lavaan = FALSE)
    expect_error(
        cluster_invariance(cfg$configural, cluster.equal = "loadings",
            marker = "y1", method = "md"),
        "retained"
    )
})

test_that("retained robust settings can be verified or rejected", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLM", return_lavaan = TRUE)
    expect_s3_class(
        cluster_invariance(cfg$configural, estimator = "MLM", likelihood = "normal"),
        "cluster_invariance"
    )
    expect_error(cluster_invariance(cfg$configural, estimator = "MLR"), "not 'MLR'")
    expect_error(
        cluster_invariance(cfg$configural, clusters = c("c1", "c2"),
            likelihood = "wishart"),
        "not 'wishart'"
    )
    expect_error(
        cluster_invariance(cfg$configural, swain_correction = TRUE),
        "do not contain.*chisq.scaled.swain"
    )
})

test_that("reused robust Swain omission matches explicit FALSE", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- robust_configural_fixture("MLM")$configural
    fresh_false <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLM", swain_correction = FALSE)$configural
    expect_identical(names(fresh_false), names(cfg))
    expect_identical(lapply(names(cfg), function(nm) fresh_false[[nm]]),
        lapply(names(cfg), function(nm) cfg[[nm]]))
    expect_false(attr(fresh_false, "swain_correction"))
    metric_default <- cluster_invariance(cfg, cluster.equal = "loadings",
        marker = "y1", method = "md")
    metric_false <- cluster_invariance(cfg, cluster.equal = "loadings",
        marker = "y1", method = "md", swain_correction = FALSE)
    scalar_default <- cluster_invariance(cfg,
        cluster.equal = c("loadings", "intercepts"), marker = "y1",
        method = "md")
    scalar_false <- cluster_invariance(cfg,
        cluster.equal = c("loadings", "intercepts"), marker = "y1",
        method = "md", swain_correction = FALSE)
    expect_equal(metric_false$configural, metric_default$configural)
    expect_equal(metric_false$configural_test, metric_default$configural_test)
    expect_equal(metric_false$result$md, metric_default$result$md)
    expect_equal(scalar_false$configural, scalar_default$configural)
    expect_equal(scalar_false$configural_test, scalar_default$configural_test)
    expect_equal(scalar_false$result$md, scalar_default$result$md)
    expect_error(
        cluster_invariance(cfg, cluster.equal = "loadings", marker = "y1",
            method = "md", swain_correction = TRUE),
        "do not contain.*chisq.scaled.swain"
    )
})

test_that("direct normal-likelihood robust scalar profile is rejected", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLM", return_lavaan = TRUE)
    expect_error(
        cluster_scalar(cfg$configural, marker = "y1", method = "profile"),
        "method = \"md\""
    )
})

test_that("mixed model-based and robust covariance is rejected", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg_ml <- cluster_fit(dat, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "ML",
        likelihood = "wishart", meanstructure = TRUE, se = "standard",
        information = "expected", store.vcov = TRUE, return_lavaan = TRUE,
        swain_correction = FALSE, adjust = NULL)
    cfg_robust <- cluster_fit(dat, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "MLM",
        likelihood = "normal", meanstructure = TRUE, se = "robust.sem",
        information = "expected", store.vcov = TRUE, return_lavaan = TRUE,
        swain_correction = FALSE, adjust = NULL)
    fits <- attr(cfg_robust, "lavaan_fits")
    fits[[2]] <- attr(cfg_ml, "lavaan_fits")[[2]]
    attr(cfg_robust, "lavaan_fits") <- fits
    expect_error(
        cluster_metric(cfg_robust, marker = "y1", method = "md"),
        "mix model-based and robust"
    )
})

test_that("robust MD rejects selected inadmissible rows even with valid lavaan fits", {
    dat <- robust_invariance_data()
    cfg <- cluster_invariance(dat, cluster = "cluster", model = "f =~ y1 + y2 + y3 + y4",
        estimator = "MLR", return_lavaan = TRUE)$configural
    expect_true(all(cfg$admissible))
    cfg$admissible[2] <- FALSE
    expect_error(cluster_metric(cfg, marker = "y1", method = "md"), "c2.*not a converged admissible")
    expect_error(cluster_scalar(cfg, marker = "y1"), "c2.*not a converged admissible")
    cfg$admissible[2] <- NA
    expect_error(cluster_metric(cfg, marker = "y1", method = "md"), "c2.*not a converged admissible")
    expect_s3_class(cluster_scalar(cfg, marker = "y1", method = "md", clusters = c("c3", "c1")),
        "cluster_scalar")
})

test_that("robust MD rejects mixed robust conventions in the selected fits", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_invariance(dat, cluster = "cluster", model = model,
        estimator = "MLM", return_lavaan = TRUE)$configural
    for (other in list(c("MLR", "normal"), c("MLM", "wishart"))) {
        replacement <- cluster_invariance(dat, cluster = "cluster", model = model,
            estimator = other[1], likelihood = other[2], return_lavaan = TRUE)$configural
        fits <- attr(cfg, "lavaan_fits")
        fits[["c2"]] <- attr(replacement, "lavaan_fits")[["c2"]]
        attr(cfg, "lavaan_fits") <- fits
        expect_error(cluster_metric(cfg, marker = "y1", method = "md"), "different robust estimator")
        expect_error(cluster_scalar(cfg, marker = "y1"), "different robust estimator")
    }
    expect_s3_class(cluster_metric(cfg, marker = "y1", method = "md", clusters = c("c1", "c3")),
        "cluster_metric")
})

test_that("robust MD rejects wrong covariance settings", {
    dat <- robust_invariance_data()
    model <- "f =~ y1 + y2 + y3 + y4"
    cfg <- cluster_fit(dat, cluster = "cluster", model = model,
        constraint = "none", warn = FALSE, estimator = "MLM",
        likelihood = "normal", meanstructure = TRUE, se = "standard",
        information = "expected", store.vcov = TRUE, return_lavaan = TRUE,
        swain_correction = FALSE, adjust = NULL)
    expect_error(
        cluster_metric(cfg, marker = "y1", method = "md"),
        "robust MD requires"
    )
})

test_that("actual observed standardization overrides apparently safe metadata", {
    dat <- robust_invariance_data(n_j = c(400, 450, 500))
    # Deliberately vary residual variances across indicators and clusters.
    set.seed(71)
    for (j in 1:3) {
        ii <- dat$cluster == paste0("c", j)
        dat$y2[ii] <- dat$y2[ii] + rnorm(sum(ii), sd = j)
    }
    cfg <- cluster_invariance(dat, cluster = "cluster",
        model = "f =~ y1 + y2 + y3 + y4", estimator = "MLR",
        return_lavaan = TRUE)$configural
    scaled <- lapply(split(dat, dat$cluster), function(d) lavaan::cfa(
        "f =~ y1 + y2 + y3 + y4", data = d, estimator = "MLR",
        meanstructure = TRUE, std.ov = TRUE, warn = FALSE))
    expect_true(all(vapply(scaled, function(f) lavaan::lavInspect(f, "options")$std.ov, logical(1))))
    raw <- attr(cfg, "lavaan_fits")
    raw_ratios <- vapply(raw, function(f) {
        pt <- lavaan::parTable(f); ll <- pt$est[pt$op == "=~"]; ll[2] / ll[1]
    }, numeric(1))
    scaled_ratios <- vapply(scaled, function(f) {
        pt <- lavaan::parTable(f); ll <- pt$est[pt$op == "=~"]; ll[2] / ll[1]
    }, numeric(1))
    expect_gt(max(abs(raw_ratios - scaled_ratios)), 0.1)
    attr(cfg, "lavaan_fits") <- scaled
    expect_error(cluster_metric(cfg, marker = "y1", method = "md"), "std.ov")
    expect_error(cluster_scalar(cfg, marker = "y1", method = "md"), "std.ov")
    om <- cluster_invariance(cfg)$configural_test
    expect_identical(om$status, "unavailable")
    expect_match(om$reason, "std.ov")
    # Explicit reuse controls must also use actual fits, not stale metadata.
    prov <- attr(cfg, "provenance")
    prov <- lapply(prov, function(p) { p$estimator <- "MLM"; p })
    attr(cfg, "provenance") <- prov
    expect_error(cluster_invariance(cfg, estimator = "MLM"), "not 'MLM'")
})

test_that("MLMV preserves nonzero shifts with and without retained fits", {
    cfg <- cluster_invariance(robust_invariance_data(), cluster = "cluster",
        model = "f =~ y1 + y2 + y3 + y4", estimator = "MLMV",
        return_lavaan = TRUE)$configural
    rt <- attr(cfg, "robust_test")
    expect_true(any(vapply(rt, function(z) abs(z$shift_parameter) > 1e-6, logical(1))))
    for (i in seq_along(rt)) {
        expect_equal(rt[[i]]$statistic,
            cfg$chisq[i] / rt[[i]]$scaling_factor + rt[[i]]$shift_parameter,
            tolerance = 1e-8)
    }
    retained <- clustinvar:::.configural_omnibus(cfg)
    shifts <- vapply(rt, `[[`, numeric(1), "shift_parameter")
    attr(cfg, "lavaan_fits") <- NULL
    expect_equal(clustinvar:::.configural_omnibus(cfg), retained)
    rt[[1]]$shift_parameter <- NA_real_
    attr(cfg, "robust_test") <- rt
    expect_match(clustinvar:::.configural_omnibus(cfg)$reason, "shift metadata")
    attr(cfg, "robust_test") <- NULL
    expect_identical(clustinvar:::.configural_omnibus(cfg)$status, "unavailable")
    cfg$chisq.shift.parameter <- shifts
    expect_equal(clustinvar:::.configural_omnibus(cfg), retained)
    cfg$chisq.shift.parameter <- NULL
    expect_identical(clustinvar:::.configural_omnibus(cfg)$status, "unavailable")
})

test_that("legacy robust metadata must verify structural provenance", {
    cfg <- cluster_invariance(robust_invariance_data(), cluster = "cluster",
        model = "f =~ y1 + y2 + y3 + y4", estimator = "MLM", return_lavaan = FALSE)$configural
    prov <- attr(cfg, "provenance")
    prov <- lapply(prov, function(p) { p$single.level <- NULL; p })
    attr(cfg, "provenance") <- prov
    expect_identical(clustinvar:::.configural_omnibus(cfg)$status, "unavailable")
})

test_that("MD covariance guard rejects malformed free-index contracts", {
    pt <- data.frame(free = c(0L, 1L, 2L))
    check <- clustinvar:::.md_validate_vcov
    expect_invisible(check(diag(2), pt, "c1"))
    expect_error(check(diag(3), pt, "c1"), "dimensions")
    expect_error(check(matrix(c(1, 0, 0.2, 1), 2), pt, "c1"), "symmetry")
    expect_error(check(diag(c(1, NA)), pt, "c1"), "finiteness")
    named <- diag(2)
    dimnames(named) <- list(c("b", "a"), c("b", "a"))
    expect_error(check(named, pt, "c1", c("a", "b")), "alignment")
    pt$free[3] <- 3L
    expect_error(check(diag(2), pt, "c1"), "alignment")
})

test_that("free-marker scalar covariance agrees with a numerical Jacobian", {
    dat <- robust_invariance_data(n_j = c(300, 350, 400))
    cfg <- cluster_invariance(dat, cluster = "cluster",
        model = "f =~ y1 + y2 + y3 + y4", estimator = "MLR",
        return_lavaan = TRUE)$configural
    fits <- lapply(split(dat, dat$cluster), function(d) lavaan::cfa(
        "f =~ y1 + y2 + y3 + y4", data = d, estimator = "MLR",
        meanstructure = TRUE, std.lv = TRUE, warn = FALSE))
    attr(cfg, "lavaan_fits") <- fits
    ans <- cluster_scalar(cfg, marker = "y1", method = "md")
    for (id in names(fits)) {
        f <- fits[[id]]; pt <- lavaan::parTable(f)
        rows <- c(which(pt$op == "=~"), which(pt$op == "~1" & pt$lhs %in% paste0("y", 1:4)))
        free <- pt$free[rows]
        expect_true(all(free > 0))
        a <- pt$est[rows]
        transform <- function(a) c(a[2:4] / a[1], a[6:8] - a[2:4] / a[1] * a[5])
        h <- 1e-5
        jac <- vapply(seq_along(a), function(k) {
            plus <- minus <- a; plus[k] <- plus[k] + h; minus[k] <- minus[k] - h
            (transform(plus) - transform(minus)) / (2 * h)
        }, numeric(6))
        v <- lavaan::lavInspect(f, "vcov")[free, free]
        expect_equal(unname(ans$diagnostics$loading_summaries[[id]]$covariance),
            unname(jac %*% v %*% t(jac)), tolerance = 1e-7)
    }
})

test_that("all robust aliases retain the verified likelihood conventions", {
    dat <- robust_invariance_data(n_j = c(250, 300, 350))
    for (est in c("MLM", "MLR", "MLMV", "MLMVS")) {
        for (lik in c("normal", "wishart")) {
            cfg <- cluster_invariance(dat, cluster = "cluster",
                model = "f =~ y1 + y2 + y3 + y4", estimator = est,
                likelihood = lik, return_lavaan = TRUE)
            expect_identical(cfg$configural_test$status, "ok")
            ref <- lavaan::cfa("f =~ y1 + y2 + y3 + y4",
                data = dat[dat$cluster == "c1", ], estimator = est,
                likelihood = lik, meanstructure = TRUE, warn = FALSE)
            test <- lavaan::lavInspect(ref, "test")[[robust_family(est)]]
            expect_equal(cfg$configural$chisq.scaled[1], as.numeric(test$stat), tolerance = 1e-8)
            expect_equal(cfg$configural$df.scaled[1], unname(test$df), tolerance = 1e-8)
            expect_s3_class(cluster_scalar(cfg$configural, marker = "y1", method = "md"), "cluster_scalar")
        }
    }
})

test_that("a real all-saturated robust cohort is not testable", {
    dat <- robust_invariance_data(n_j = c(250, 300, 350))
    cfg <- cluster_invariance(dat, cluster = "cluster",
        model = "f =~ y1 + y2 + y3", estimator = "MLM", swain_correction = TRUE)
    expect_identical(cfg$configural_test$status, "not_testable")
    expect_equal(cfg$configural_test$statistic, 0)
    expect_equal(cfg$configural_test$df, 0)
    expect_true(is.na(cfg$configural_test$p_value))
    expect_true(all(is.na(cfg$configural$chisq.scaled.swain)))
    expect_null(attr(cfg$configural, "swain_saturated"))
    expect_output(print(cfg), "not_testable")
})
