# Yuan, Yang & Jiang (2017), Table 7, e20. The coefficients and predictors
# follow row 20 of the authors' Holz26 R program. t1/t2 are the first two
# trace moments; rank is the positive spectral rank, not the model df.
# For continuous data at full residual rank it equals the authors' min(N - 1, df).
.yuan2017_e20 <- function(n, p, df, rank, t1, t2, m_skew, m_kurt,
                          base_statistic, eigenvalues = NULL, n_minus = TRUE) {
    if (!isTRUE(all(is.finite(c(n, p, df, rank, t1, t2, m_skew, m_kurt,
                              base_statistic))) &&
                n > p && p > 0 && 0 < rank && rank <= min(df, n - 1) &&
                t1 > 0 && t2 > 0 && m_skew >= 0 && m_kurt > 0 &&
                base_statistic >= 0)) {
        stop("invalid e20 inputs", call. = FALSE)
    }
    scale <- t1 / df
    a <- t2 / t1
    b <- t1 / a
    if (is.null(eigenvalues)) {
        mean_tau <- t1 / rank
        cv2 <- (a / mean_tau) - 1
        sd_tau <- mean_tau * sqrt(max(cv2, 0))
    } else {
        if (length(eigenvalues) != rank || any(!is.finite(eigenvalues)) ||
            any(eigenvalues <= 0)) {
            stop("invalid e20 spectrum", call. = FALSE)
        }
        # Use the measured eigenvalues directly. Recovering the variance from
        # t1 and t2 subtracts nearly equal quantities when they are tight.
        mean_tau <- mean(eigenvalues)
        sd_tau <- sqrt(mean((eigenvalues - mean_tau)^2))
        cv2 <- (sd_tau / mean_tau)^2
    }
    dispersion_tol <- sqrt(.Machine$double.eps) * max(1, mean_tau)
    if (!isTRUE(rank > 1 && is.finite(sd_tau) && sd_tau > dispersion_tol)) {
        stop("e20 requires positive dispersion of the residual eigenvalues", call. = FALSE)
    }
    ln <- log(n)
    root_df <- sqrt(df)
    scale2 <- scale^2
    log_mean <- log(mean_tau)
    log_sd <- log(sd_tau)
    log_a <- log(a)
    log_kurt <- log(m_kurt)
    predictors <- c(
        cv2 * root_df, scale2 * cv2, p / ln, b * log_a / n,
        cv2 * log_mean, cv2 * log_sd, p * cv2, root_df * log_mean / ln,
        scale2 * sqrt(t2), scale2, p * log_kurt / ln, scale2 * sqrt(t1) / ln,
        cv2 * log_a, a * cv2 / ln, cv2 * log(b),
        sqrt(t1) * sqrt((df - rank) / n) / ln, sqrt(t2) * sqrt(m_skew) / ln,
        sqrt(m_skew / n) * log_sd / ln, cv2^1.75 / n, cv2 * log_kurt
    )
    coefficients <- c(
        -.22297, -.82001, 3.9420, -5.1596, -7.6501, 10.430, .12235,
        -.77909, -.0027278, 4.6620, 1.9422, -.41264, -3.2537, .015129,
        -.44602, .25936, .042594, 17.687, -17.344, -1.8341
    )
    dot <- sum(predictors * coefficients)
    # The paper's final formula is (N - dot) times the rescaled discrepancy.
    # Wishart SB uses N - 1; do not multiply it by (1 - dot / N).
    factor <- (n - dot) / (n - as.integer(n_minus))
    statistic <- factor * base_statistic
    if (!isTRUE(is.finite(factor) && factor > 0 && is.finite(statistic))) {
        stop("invalid e20 factor or corrected statistic", call. = FALSE)
    }
    list(statistic = statistic, p_value = stats::pchisq(statistic, df, lower.tail = FALSE),
         factor = factor, dot = dot)
}

# Table 2(a), interpolating bounds between the simulated indicator counts.
.yuan2017_extrapolation <- function(n, p) {
    sizes <- c(6, 8, 12, 16, seq.int(20, 80, by = 4))
    # Use the most permissive minimum across factor counts, so some
    # small-N cells for specific factor counts are not flagged.
    lower <- c(30, 30, 30, 30, 40, 40, 50, 50, 60, 70, 80, 80, 80, 80,
               100, 100, 120, 130, 130, 130)
    upper <- c(500, 500, 500, 500, 800, 1200, 1200, 1200, 1600, 1600, 2000,
               2500, 2500, 2500, 3000, 3000, 3000, 3500, 3500, 4000)
    lo <- stats::approx(sizes, lower, xout = p, rule = 2)$y
    hi <- stats::approx(sizes, upper, xout = p, rule = 2)$y
    if (p < min(sizes) || p > max(sizes) || n < lo || n > hi) {
        "Yuan 2017 extrapolation: p or retained N is outside the Table 2 calibration ranges"
    } else ""
}

# Mardia's relative predictors use S with divisor N. Given sample-whitened
# cases, distances are squared row norms and the cross-distances are inner
# products. Batch the latter to avoid keeping an N by N matrix for large N.
.yuan2017_mardia <- function(x) {
    n <- nrow(x)
    p <- as.double(ncol(x))
    block <- max(1L, floor(1e6 / n))
    cubes <- 0
    for (start in seq.int(1L, n, by = block)) {
        rows <- seq.int(start, min(n, start + block - 1L))
        cubes <- cubes + sum(tcrossprod(x[rows, , drop = FALSE], x)^3)
    }
    # The sum is a squared third-moment tensor norm, and can only be
    # negative from cancellation when the third moments vanish.
    c(skew = max(cubes, 0) / (n * p * (p + 1) * (p + 2)),
      kurt = mean(rowSums(x^2)^2) / (p * (p + 2)))
}

# Compute the nonzero spectrum of U Gamma without forming either matrix.
# Whitening by the model covariance and dividing the diagonal moments by
# sqrt(2) represents the expected ML metric 0.5 D'(Sigma^-1 %x% Sigma^-1)D.
# Orthonormal residual coordinates remove the model covariance tangent. The
# squared singular values of centered case products then give the spectrum.
.yuan2017_spectrum <- function(x, delta, sigma, lower, n, df, mean_structure = FALSE) {
    tangent <- if (mean_structure) "mean-covariance tangent" else "covariance tangent"
    whiten <- backsolve(chol(sigma), diag(ncol(x)))
    z <- x %*% whiten
    pairs <- which(lower, arr.ind = TRUE)
    weight <- ifelse(pairs[, 1L] == pairs[, 2L], sqrt(0.5), 1)
    products <- z[, pairs[, 1L], drop = FALSE] * z[, pairs[, 2L], drop = FALSE]
    products <- sweep(products, 2L, colMeans(products), "-")
    products <- t(products) * (weight / sqrt(n))
    # Stack linear and quadratic case contributions *before* projection and
    # SVD so the empirical mean/covariance cross-block is retained.
    if (mean_structure) products <- rbind(t(z) / sqrt(n), products)
    if (ncol(delta)) {
        means <- if (mean_structure) seq_len(ncol(x)) else integer()
        cov_rows <- setdiff(seq_len(nrow(delta)), means)
        d <- matrix(0, ncol(x), ncol(x))
        for (j in seq_len(ncol(delta))) {
            d[lower] <- delta[cov_rows, j]
            d[!lower] <- t(d)[!lower]
            delta[cov_rows, j] <- (crossprod(whiten, d %*% whiten))[lower] * weight
            if (mean_structure) delta[means, j] <- crossprod(whiten, delta[means, j])
        }
        col_scale <- apply(abs(delta), 2L, max)
        if (any(!is.finite(col_scale) | col_scale <= 0)) {
            stop(tangent, " is singular or nonfinite", call. = FALSE)
        }
        basis <- qr(sweep(delta, 2L, col_scale, "/"), tol = sqrt(.Machine$double.eps))
        if (nrow(delta) - basis$rank != df) {
            stop(tangent, " does not yield the reported degrees of freedom",
                 call. = FALSE)
        }
        if (basis$rank) {
            products <- qr.qty(basis, products)[-seq_len(basis$rank), , drop = FALSE]
        }
    } else if (nrow(delta) != df) {
        stop(tangent, " does not yield the reported degrees of freedom",
             call. = FALSE)
    }
    d <- svd(products, nu = 0L, nv = 0L)$d
    # Apply a roundoff tolerance on singular values, not on the squared
    # spectrum. The centered products have rank at most N - 1.
    cutoff <- max(dim(products)) * .Machine$double.eps * d[1L]
    positive <- d[d > cutoff]^2
    list(rank = length(positive), t1 = sum(positive), t2 = sum(positive^2),
         eigenvalues = positive)
}

# The caller verifies independent configural provenance; the fit alone
# cannot reveal whether the cluster model reused reference estimates.
.yuan2017_fit_info <- function(fit, admissible, fiml_sb = FALSE, sb = NULL,
                               mardia = NULL) {
    if (fiml_sb) return(.yuan2017_fiml_fit_info(fit, admissible, sb))
    unavailable <- function(e) list(issue = conditionMessage(e))
    fail <- function(reason) stop(reason, call. = FALSE)
    close <- function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-7))
    tryCatch({
        if (!isTRUE(admissible) || !inherits(fit, "lavaan") ||
            !isTRUE(lavaan::lavInspect(fit, "converged"))) {
            fail("requires a converged, structurally admissible fit")
        }
        opts <- lavaan::lavInspect(fit, "options")
        # Match the structured expected MLM and empirical Gamma conventions
        # used by the package's MLM profile verifier.
        required <- list(estimator = "ML", estimator.orig = "MLM", likelihood = "wishart",
            missing = "listwise", conditional.x = FALSE, categorical = FALSE,
            std.ov = FALSE, mimic = "lavaan", ridge = FALSE, gamma.n.minus.one = FALSE,
            gamma.unbiased = FALSE, gamma.vcov.mplus = FALSE, gamma.wls.mplus = FALSE,
            information = rep("expected", 2L), h1.information = rep("structured", 2L),
            information.expected.mplus = FALSE, standard.test = "standard",
            scaled.test = "standard", group.w.free = FALSE, correlation = FALSE)
        mismatch <- names(required)[!vapply(names(required), function(key) {
            identical(opts[[key]], required[[key]])
        }, logical(1))]
        if (!"satorra.bentler" %in% opts$test) mismatch <- c(mismatch, "test")
        if (isTRUE(opts$ridge.x)) mismatch <- c(mismatch, "ridge.x")
        if (length(mismatch)) {
            fail(paste0("requires structured expected-information listwise Wishart MLM ",
                        "with Satorra-Bentler scaling (", paste(mismatch, collapse = ", "), ")"))
        }
        if (lavaan::lavInspect(fit, "ngroups") != 1L ||
            lavaan::lavInspect(fit, "nlevels") != 1L || length(fit@Data@cluster) ||
            .lavaan_has_sampling_weights(fit) || length(lavaan::lavNames(fit, "ov.ord")) ||
            (isTRUE(opts$fixed.x) && length(lavaan::lavNames(fit, "ov.x")))) {
            fail("requires single-group continuous unweighted cases without fixed exogenous moments")
        }
        if (!identical(fit@SampleStats@NACOV.user, FALSE)) fail("custom NACOV is unsupported")

        pt <- lavaan::partable(fit)
        free <- pt$free > 0L
        eq <- lavaan::lavInspect(fit, "constraints")$ceq.jac
        # Shared indices or a constraint Jacobian change the tangent basis.
        # Do not interpret these as an unrestricted parameterization.
        if (!is.matrix(eq) || nrow(eq) || anyDuplicated(pt$free[free]) ||
            any(pt$op %in% c("==", "<", ">")) ||
            any(is.finite(pt$lower[free])) || any(is.finite(pt$upper[free]))) {
            fail("equality or inequality constraints and parameter bounds are unsupported")
        }

        test <- lavaan::lavInspect(fit, "test")
        sb <- test$satorra.bentler
        df <- sb$df
        if (!isTRUE(df > 0 && df == test$standard$df &&
                    identical(sb$test, "satorra.bentler") &&
                    identical(sb$scaled.test, "standard") &&
                    is.finite(sb$scaling.factor) && sb$scaling.factor > 0 &&
                    is.finite(sb$trace.UGamma) && sb$trace.UGamma > 0 &&
                    is.finite(sb$stat) && sb$stat >= 0) ||
            !close(sb$trace.UGamma, df * sb$scaling.factor) ||
            !close(sb$scaled.test.stat, test$standard$stat) ||
            !close(sb$stat, test$standard$stat / sb$scaling.factor)) {
            fail("requires a verified positive-df Satorra-Bentler statistic")
        }

        vars <- lavaan::lavNames(fit, "ov")
        p <- length(vars)
        n <- lavaan::lavInspect(fit, "nobs")
        if (!isTRUE(p > 0 && p < n)) fail("requires p < retained N")
        x <- if (identical(fit@Data@data.type, "full")) lavaan::lavInspect(fit, "data")
        if (!is.matrix(x) || nrow(x) != n || anyDuplicated(colnames(x)) ||
            !all(vars %in% colnames(x)) || any(!is.finite(x[, vars, drop = FALSE]))) {
            fail("retained complete raw cases could not be verified")
        }
        x <- x[, vars, drop = FALSE]
        center <- colMeans(x)
        sample <- lavaan::lavInspect(fit, "sampstat")
        implied <- lavaan::lavInspect(fit, "implied")
        if (!identical(dimnames(sample$cov), list(vars, vars)) ||
            !identical(dimnames(implied$cov), list(vars, vars))) {
            fail("sample or model covariance ordering could not be verified")
        }
        sd <- sqrt(diag(sample$cov))
        if (any(!is.finite(sd) | sd <= 0)) fail("invalid observed variances")
        x <- sweep(sweep(x, 2L, center, "-"), 2L, sd, "/")
        cov_scale <- function(s) sweep(s / sd, 2L, sd, "/")
        sample_cor <- crossprod(x) / (n - 1)
        if (!isTRUE(all(abs(sample_cor - cov_scale(sample$cov)) <= 1e-8))) {
            fail("retained raw cases do not reproduce the Wishart sample covariance")
        }
        means <- isTRUE(opts$meanstructure)
        if (means) {
            if (nzchar(.ordinary_swain_issue(fit, verify_covariance_rank = TRUE)) ||
                !all(vars %in% names(sample$mean)) || !all(vars %in% names(implied$mean)) ||
                !isTRUE(all(abs(center - sample$mean[vars]) <= 1e-8 * sd)) ||
                !isTRUE(all(abs(center - implied$mean[vars]) <= 1e-5 * sd))) {
                fail("observed means are not verified unrestricted at fixed covariance")
            }
        }
        lower <- lower.tri(sample_cor, diag = TRUE)
        pairs <- which(lower, arr.ind = TRUE)
        cov_labels <- paste(vars[pairs[, 2L]], vars[pairs[, 1L]], sep = "~~")
        labels <- c(if (means) paste0(vars, "~1"), cov_labels)
        delta <- lavaan::lavInspect(fit, "delta")
        if (!is.matrix(delta) || anyDuplicated(labels) ||
            !identical(rownames(delta), labels) || any(!is.finite(delta))) {
            fail("the named covariance derivative ordering could not be verified")
        }
        if (means) {
            delta <- delta[-seq_len(p), , drop = FALSE]
            # Drop exactly empty directions. The remaining covariance
            # columns may still be dependent; QR verifies their span.
            delta <- delta[, colSums(delta != 0) > 0, drop = FALSE]
        } else if (nrow(delta) - ncol(delta) != df) {
            fail("the unconstrained covariance tangent does not match the reported df")
        }
        delta <- delta / sd[pairs[, 1L]] / sd[pairs[, 2L]]
        spectrum <- .yuan2017_spectrum(x, delta, cov_scale(implied$cov), lower, n, df)
        if (!isTRUE(spectrum$rank > 0 && spectrum$rank <= min(df, n - 1) &&
                    is.finite(spectrum$t2) && spectrum$t2 > 0) ||
            !close(spectrum$t1, sb$trace.UGamma)) {
            fail("the empirical covariance spectrum does not reproduce the SB trace")
        }
        if (is.null(mardia)) mardia <- .yuan2017_wishart_mardia(x, sample_cor, n)
        e20 <- .yuan2017_e20(n, p, df, spectrum$rank, spectrum$t1, spectrum$t2,
                             mardia[["skew"]], mardia[["kurt"]], sb$stat,
                             eigenvalues = spectrum$eigenvalues)
        c(list(issue = "", n = n, p = p, df = df, base_statistic = sb$stat,
               scaling_factor = sb$scaling.factor,
               extrapolation = .yuan2017_extrapolation(n, p)),
          spectrum[setdiff(names(spectrum), "eigenvalues")], e20,
          list(m_skew = mardia[["skew"]], m_kurt = mardia[["kurt"]]))
    }, warning = unavailable, error = unavailable)
}

.yuan2017_wishart_mardia <- function(x, sample_cor, n) {
    sample_root <- chol(sample_cor * ((n - 1) / n))
    .yuan2017_mardia(x %*% backsolve(sample_root, diag(ncol(x))))
}

.yuan2017_fiml_fit_info <- function(fit, admissible, sb = NULL) {
    fail <- function(reason) stop(reason, call. = FALSE)
    unavailable <- function(e) list(issue = conditionMessage(e))
    tryCatch({
        if (!inherits(fit, "lavaan")) fail("requires a converged, structurally admissible fit")
        opts <- lavaan::lavInspect(fit, "options")
        vars <- lavaan::lavNames(fit, "ov")
        p <- length(vars)
        n <- lavaan::lavInspect(fit, "nobs")
        x <- if (identical(fit@Data@data.type, "full")) lavaan::lavInspect(fit, "data")
        if (!is.matrix(x) || nrow(x) != n || anyDuplicated(colnames(x)) ||
            !all(vars %in% colnames(x))) {
            fail("retained raw cases could not be verified")
        }
        x <- x[, vars, drop = FALSE]
        if (any(!is.finite(x))) fail("requires complete retained observations")
        if (!isTRUE(admissible) || !isTRUE(lavaan::lavInspect(fit, "converged"))) {
            fail("requires a converged, structurally admissible SB-FIML fit")
        }
        # .fiml_sb_trace() sets the information options for the verified trace
        # independently of those used by the underlying fit.
        if (!identical(opts$estimator.orig, "ML") || !identical(opts$missing, "ml") ||
            !identical(opts$likelihood, "normal") ||
            any(vapply(opts[c("information.expected.mplus", "categorical", "ridge",
                              "ridge.x", "correlation", "group.w.free")],
                       isTRUE, logical(1)))) {
            fail("requires normal ML FIML without unsupported option overrides")
        }
        if (!identical(fit@SampleStats@NACOV.user, FALSE)) fail("custom NACOV is unsupported")
        if (!isTRUE(p > 0 && p < n)) fail("requires p < retained N")

        # Reuse the verified fit-path record; direct internal callers may
        # supply only the lavaan object.
        if (is.null(sb)) sb <- .fiml_sb_fit(fit, swain_correction = FALSE, spectrum = TRUE)
        if (inherits(sb, "error")) fail(conditionMessage(sb))
        spectrum <- attr(sb, "spectrum", exact = TRUE)
        if (inherits(spectrum, "error")) fail(conditionMessage(spectrum))
        if (is.null(spectrum) || !isTRUE(sb$n == n && sb$df > 0 &&
            is.finite(sb$chisq.sb.fiml) && sb$chisq.sb.fiml >= 0 &&
            is.finite(sb$c.sb.fiml) && sb$c.sb.fiml > 0)) {
            fail("requires a verified positive-df SB-FIML test and residual spectrum")
        }
        if (nzchar(.ordinary_swain_issue(fit, verify_covariance_rank = TRUE))) {
            fail("observed means are not verified unrestricted at fixed covariance")
        }
        center <- colMeans(x)
        centered <- sweep(x, 2L, center, "-")
        sample_cov <- crossprod(centered) / n
        sd <- sqrt(diag(sample_cov))
        implied <- lavaan::lavInspect(fit, "implied")
        if (any(!is.finite(sd) | sd <= 0) ||
            !all(vars %in% names(implied$mean)) ||
            !isTRUE(all(abs(center - implied$mean[vars]) <= 1e-5 * sd))) {
            fail("the fitted means do not reproduce the retained sample means")
        }
        mardia <- .yuan2017_mardia(centered %*% backsolve(chol(sample_cov), diag(p)))
        # With unrestricted means, the complete-data residual metric is
        # covariance-only. Under scale equivariance, Wishart estimates Sigma
        # on the N-1 scale, so its metric differs by ((N-1)/N)^2. Calibrate
        # the predictors on that scale without changing the FIML trace.
        # The rescaled test still uses the normal-likelihood N discrepancy.
        calibration <- ((n - 1) / n)^2
        e20 <- .yuan2017_e20(n, p, sb$df, spectrum$rank,
            spectrum$t1 * calibration, spectrum$t2 * calibration^2,
            mardia[["skew"]], mardia[["kurt"]], sb$chisq.sb.fiml / calibration,
            eigenvalues = spectrum$eigenvalues * calibration, n_minus = FALSE)
        multiplier <- e20$factor
        e20$factor <- multiplier / calibration
        c(list(issue = "", n = n, p = p, df = sb$df,
               base_statistic = sb$chisq.sb.fiml, scaling_factor = sb$c.sb.fiml,
               extrapolation = .yuan2017_extrapolation(n, p),
               spectrum_calibration = calibration, e20_multiplier = multiplier),
          spectrum[setdiff(names(spectrum), "eigenvalues")], e20,
          list(m_skew = mardia[["skew"]], m_kurt = mardia[["kurt"]]))
    }, warning = unavailable, error = unavailable)
}

.yuan2017_baseline_info <- function(fit) {
    unavailable <- function(e) list(issue = conditionMessage(e))
    tryCatch({
        vars <- lavaan::lavNames(fit, "ov")
        x <- lavaan::lavInspect(fit, "data")[, vars, drop = FALSE]
        # Use the target's retained observations in their original order.
        # Safe internal names avoid interpolating user variable names in syntax.
        baseline_data <- as.data.frame(x)
        names(baseline_data) <- indicators <- paste0("y", seq_along(vars))
        baseline <- lavaan::cfa(
            paste(indicators, "~~", indicators, collapse = "\n"),
            data = baseline_data, estimator = "MLM", likelihood = "wishart",
            test = "satorra.bentler", missing = "listwise",
            information = "expected", h1.information = "structured",
            meanstructure = isTRUE(fit@Options$meanstructure),
            se = "none", baseline = FALSE
        )
        retained <- lavaan::lavInspect(baseline, "data")
        if (!identical(colnames(retained), indicators) ||
            !isTRUE(all.equal(unname(as.matrix(retained)), unname(as.matrix(x)),
                              tolerance = 0, check.attributes = FALSE))) {
            stop("the baseline did not retain the same cases as the target", call. = FALSE)
        }
        record <- .yuan2017_fit_info(baseline, lavaan::lavInspect(baseline, "post.check"))
        if (!nzchar(record$issue) &&
            !isTRUE(record$df == length(vars) * (length(vars) - 1) / 2)) {
            stop("the baseline df does not match an independence model", call. = FALSE)
        }
        record
    }, warning = unavailable, error = unavailable)
}

.yuan2017_rmsea <- function(excess, df, n) {
    sqrt(max(0, excess / (df * (n - 1))))
}

.yuan2017_excess <- function(record, robust = FALSE) {
    scale <- if (robust) record$scaling_factor else 1
    scale * record$statistic - record$df * scale
}

.yuan2017_cfi <- function(target, baseline) {
    denominator <- max(target, baseline, 0)
    if (denominator == 0) 1 else 1 - max(target, 0) / denominator
}

.yuan2017_cluster_info <- function(fit, admissible, requested_indices,
                                   fiml_sb = FALSE, sb = NULL) {
    record <- if (fiml_sb) .yuan2017_fit_info(fit, admissible, fiml_sb = TRUE, sb = sb) else
        .yuan2017_fit_info(fit, admissible)
    if (nzchar(record$issue) || !length(requested_indices)) return(record)

    if ("rmsea.scaled.yuan2017" %in% requested_indices) {
        record$rmsea_scaled <- .yuan2017_rmsea(.yuan2017_excess(record), record$df, record$n)
    }
    if ("rmsea.robust.yuan2017" %in% requested_indices) {
        record$rmsea_robust <- .yuan2017_rmsea(.yuan2017_excess(record, TRUE), record$df, record$n)
    }
    if (!any(requested_indices %in% names(.yuan2017_cfi_columns))) return(record)

    baseline <- record$baseline <- .yuan2017_baseline_info(fit)
    if (nzchar(baseline$issue)) return(record)
    if ("cfi.scaled.yuan2017" %in% requested_indices) {
        record$cfi_scaled <- .yuan2017_cfi(.yuan2017_excess(record), .yuan2017_excess(baseline))
    }
    if ("cfi.robust.yuan2017" %in% requested_indices) {
        record$cfi_robust <- .yuan2017_cfi(.yuan2017_excess(record, TRUE),
                                         .yuan2017_excess(baseline, TRUE))
    }
    record
}

# Verify keyed per-cluster Yuan 2017 records before pooling the corrected
# statistic. Only records whose extracted test matches the retained columns are
# eligible to contribute. Every selected row is returned as reportable so
# unavailable corrections are included in the omission report even when the base
# statistic is also unavailable.
.verify_yuan2017_pool <- function(results, pool_col, df_col, scaling) {
    records <- attr(results, "yuan2017_records", exact = TRUE)
    if (!inherits(results, "cluster_fit") || !is.list(records)) {
        stop("Yuan2017 pooling requires verified cluster_fit results.",
             call. = FALSE)
    }
    n_constrained <- attr(results, "n_constrained", exact = TRUE)
    if (!identical(attr(results, "constraint", exact = TRUE), "none") ||
        !is.numeric(n_constrained) || is.complex(n_constrained) ||
        !is.null(dim(n_constrained)) || length(n_constrained) != 1L ||
        !is.finite(n_constrained) || n_constrained != 0) {
        stop("Yuan2017 pooling requires independent configural fits ",
             "(constraint = 'none', n_constrained = 0).", call. = FALSE)
    }
    fiml <- identical(pool_col, "chisq.sb.fiml.yuan2017")
    raw_col <- if (fiml) "chisq.sb.fiml" else "chisq.scaled"
    scale_col <- if (fiml) "c.sb.fiml" else "chisq.scaling.factor"
    factor_col <- if (fiml) "c.sb.fiml.yuan2017" else "c.yuan2017"
    needed <- c(pool_col, df_col, "n_j", raw_col, scale_col, factor_col)
    if (!all(needed %in% names(results))) {
        stop("Yuan2017 pooling requires verified cluster_fit results with ",
             paste(needed, collapse = ", "), ".", call. = FALSE)
    }
    numeric_ok <- vapply(needed, function(field) {
        value <- results[[field]]
        is.numeric(value) && !is.complex(value) && is.null(dim(value))
    }, logical(1))
    admissible_ok <- !("admissible" %in% names(results)) ||
        (is.logical(results$admissible) && is.null(dim(results$admissible)))
    if (!all(numeric_ok) || !admissible_ok) {
        stop("Yuan2017 pooling requires numeric per-cluster statistics, df, and ",
             "sample sizes and logical admissibility.", call. = FALSE)
    }
    likelihood <- attr(results, "likelihood", exact = TRUE)
    expected_likelihood <- if (fiml) "normal" else "wishart"
    if (!is.character(likelihood) || length(likelihood) != 1L || is.na(likelihood) ||
        !identical(tolower(likelihood), expected_likelihood)) {
        stop("Yuan2017 pooling requires likelihood metadata consistent with the ",
             "selected e20 family.", call. = FALSE)
    }
    ids <- .pool_cluster_ids(results)
    if (is.null(ids) || length(ids) != nrow(results) || anyNA(ids) ||
        any(!nzchar(ids)) || anyDuplicated(ids) ||
        length(records) != length(ids) ||
        (length(ids) && (anyDuplicated(names(records)) ||
                         !setequal(names(records), ids)))) {
        stop("Yuan2017 contributors must have unique IDs and match their verified ",
             "statistics, df, and sample sizes.", call. = FALSE)
    }
    close <- function(x, y) {
        isTRUE(all.equal(as.double(x), as.double(y), tolerance = 1e-8,
                         check.attributes = FALSE))
    }
    scalar <- function(x, positive = FALSE, nonnegative = FALSE) {
        is.numeric(x) && !is.complex(x) && is.null(dim(x)) &&
            length(x) == 1L && is.finite(x) &&
            (!positive || x > 0) && (!nonnegative || x >= 0)
    }
    ok <- vapply(seq_along(ids), function(i) {
        row <- records[[ids[i]]]
        if (!is.list(row) || !is.character(row$issue) ||
            length(row$issue) != 1L || is.na(row$issue)) {
            return(FALSE)
        }
        if (nzchar(row$issue)) {
            return(is.na(results[[pool_col]][i]) &&
                   is.na(results[[factor_col]][i]))
        }
        if (!scalar(row$n, positive = TRUE) ||
            !scalar(row$p, positive = TRUE) ||
            !scalar(row$df, positive = TRUE) ||
            !scalar(row$base_statistic, nonnegative = TRUE) ||
            !scalar(row$scaling_factor, positive = TRUE) ||
            !scalar(row$statistic, nonnegative = TRUE) ||
            !scalar(row$factor, positive = TRUE) ||
            !scalar(row$p_value, nonnegative = TRUE) ||
            !is.character(row$extrapolation) || length(row$extrapolation) != 1L ||
            is.na(row$extrapolation)) {
            return(FALSE)
        }
        is_fiml <- "spectrum_calibration" %in% names(row)
        is_fiml == fiml &&
            (!("admissible" %in% names(results)) || isTRUE(results$admissible[i])) &&
            isTRUE(row$n == results$n_j[i]) &&
            isTRUE(row$df == results[[df_col]][i]) &&
            isTRUE(row$n == trunc(row$n)) &&
            isTRUE(row$p == trunc(row$p)) &&
            isTRUE(row$df == trunc(row$df)) &&
            close(row$base_statistic, results[[raw_col]][i]) &&
            close(row$scaling_factor, results[[scale_col]][i]) &&
            close(row$statistic, results[[pool_col]][i]) &&
            close(row$factor, results[[factor_col]][i]) &&
            close(row$statistic, row$factor * row$base_statistic) &&
            close(row$p_value, stats::pchisq(row$statistic, row$df,
                                              lower.tail = FALSE)) &&
            identical(row$extrapolation, .yuan2017_extrapolation(row$n, row$p))
    }, logical(1))
    if (!all(ok)) {
        stop("Yuan2017 contributors must have unique IDs and match their verified ",
             "statistics, df, and sample sizes.", call. = FALSE)
    }
    contributing <- vapply(seq_along(ids), function(i) {
        row <- records[[ids[i]]]
        is.list(row) && is.character(row$issue) && length(row$issue) == 1L &&
            !is.na(row$issue) && !nzchar(row$issue)
    }, logical(1))
    provenance <- attr(results, "provenance", exact = TRUE)
    if (is.list(provenance) && any(contributing)) {
        provenance_names <- names(provenance)
        get_provenance <- function(i) {
            if (!is.null(provenance_names)) {
                if (anyDuplicated(provenance_names)) return(NULL)
                j <- match(ids[i], provenance_names)
                if (is.na(j)) return(NULL)
                provenance[[j]]
            } else if (length(provenance) == nrow(results)) {
                provenance[[i]]
            } else {
                NULL
            }
        }
        known <- function(value) {
            is.character(value) && length(value) == 1L && !is.na(value) &&
                nzchar(value)
        }
        expected_estimator <- if (fiml) "ML" else "MLM"
        expected_likelihood <- if (fiml) "normal" else "wishart"
        expected_missing <- if (fiml) "ml" else "listwise"
        expected_parts <- if (fiml) "fiml.sb" else c("standard", "satorra.bentler")
        contradictory <- function(p) {
            if (!is.list(p)) return(FALSE)
            if ("estimator" %in% names(p) && known(p$estimator) &&
                !identical(p$estimator, expected_estimator)) return(TRUE)
            if ("estimator.effective" %in% names(p) &&
                known(p$estimator.effective) &&
                !identical(p$estimator.effective, "ML")) return(TRUE)
            if ("likelihood" %in% names(p) && known(p$likelihood) &&
                !identical(tolower(p$likelihood), expected_likelihood)) return(TRUE)
            if ("missing" %in% names(p) && known(p$missing) &&
                !identical(tolower(p$missing), expected_missing)) return(TRUE)
            if ("categorical" %in% names(p) && known(p$categorical) &&
                !identical(toupper(p$categorical), "FALSE")) return(TRUE)
            if (any(c("test", "standard.test", "scaled.test") %in% names(p))) {
                parts <- tryCatch(.provenance_test_parts(p), error = function(e) NULL)
                if (!is.null(parts) && length(parts) &&
                    all(vapply(parts, known, logical(1))) &&
                    !identical(as.character(parts), expected_parts)) return(TRUE)
            }
            FALSE
        }
        bad_provenance <- vapply(which(contributing), function(i) {
            p <- get_provenance(i)
            !is.null(p) && contradictory(p)
        }, logical(1))
        if (any(bad_provenance)) {
            stop("Yuan2017 contributors must have provenance consistent with ",
                 "the selected e20 family.", call. = FALSE)
        }
    }
    rep(TRUE, nrow(results))
}
