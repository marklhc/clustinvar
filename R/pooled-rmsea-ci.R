# Approximate noncentral-chi-square confidence interval for pooled RMSEA.
# Supported only for configural, unscaled, complete continuous ML fits.
.pooled_rmsea_ci <- function(chisq, df, n, n_clusters, conf_level = 0.90) {
    unavailable <- function(reason) {
        list(lower = NA_real_, upper = NA_real_, reason = reason)
    }
    scalar_ok <- function(x) is.numeric(x) && length(x) == 1L &&
        is.finite(x) && !is.complex(x)
    if (!scalar_ok(conf_level) || conf_level <= 0 || conf_level >= 1) {
        stop("`conf_level` must be a finite number strictly between 0 and 1.",
             call. = FALSE)
    }
    if (!scalar_ok(chisq) || chisq < 0 || !scalar_ok(df) || df <= 0 ||
        !scalar_ok(n) || n <= 0 || !scalar_ok(n_clusters) ||
        n_clusters <= 0 || n_clusters != floor(n_clusters)) {
        return(unavailable("Pooled RMSEA CI requires finite nonnegative chi-square, positive df and effective N, and positive integer cluster count."))
    }
    if (chisq == 0) {
        return(unavailable("Noncentrality inversion is not identified at an exactly zero pooled chi-square."))
    }

    alpha_tail <- (1 - conf_level) / 2
    invert <- function(target) {
        cdf <- function(lambda) stats::pchisq(chisq, df = df, ncp = lambda)
        at_zero <- tryCatch(cdf(0), warning = function(w) NA_real_,
                            error = function(e) NA_real_)
        if (!is.finite(at_zero)) return(list(ok = FALSE, reason = "Noncentral chi-square CDF failed at zero."))
        if (at_zero <= target) return(list(ok = TRUE, lambda = 0))

        hi <- 1
        at_hi <- NA_real_
        for (i in seq_len(40L)) {
            at_hi <- tryCatch(cdf(hi), warning = function(w) NA_real_,
                              error = function(e) NA_real_)
            if (!is.finite(at_hi)) return(list(ok = FALSE, reason = "Noncentral chi-square CDF failed while bracketing the interval."))
            if (at_hi <= target) break
            if (hi >= 1e6) return(list(ok = FALSE, reason = "Noncentrality root was not bracketed below 1e6."))
            hi <- min(2 * hi, 1e6)
        }
        if (at_hi > target) return(list(ok = FALSE, reason = "Noncentrality root was not bracketed."))
        root <- tryCatch(
            stats::uniroot(function(lambda) cdf(lambda) - target,
                           interval = c(0, hi), tol = 1e-10,
                           maxiter = 200L, check.conv = TRUE)$root,
            error = function(e) e,
            warning = function(w) structure(list(message = conditionMessage(w)),
                                            class = c("error", "condition"))
        )
        if (inherits(root, "error")) return(list(ok = FALSE, reason = conditionMessage(root)))
        check <- tryCatch(cdf(root), warning = function(w) NA_real_,
                          error = function(e) NA_real_)
        if (!is.finite(check) || abs(check - target) > 1e-7) {
            return(list(ok = FALSE, reason = "Noncentrality root failed its CDF residual check."))
        }
        list(ok = TRUE, lambda = root)
    }

    lower <- invert(1 - alpha_tail)
    upper <- invert(alpha_tail)
    if (!lower$ok || !upper$ok) {
        return(unavailable(paste("Pooled RMSEA CI numerical inversion failed:",
                                 if (!lower$ok) lower$reason else upper$reason)))
    }
    scale <- n_clusters / (df * n)
    list(lower = sqrt(scale * lower$lambda),
         upper = sqrt(scale * upper$lambda), reason = "")
}

.pooled_rmsea_ci_eligibility <- function(results, rows, pool_col, use_swain) {
    unavailable <- function(reason) list(eligible = FALSE, reason = reason)
    if (!inherits(results, "cluster_fit")) {
        return(unavailable("RMSEA CI requires cluster_fit provenance metadata."))
    }
    if (!identical(pool_col, "chisq") || isTRUE(use_swain)) {
        return(unavailable("RMSEA CI is supported only for unscaled, uncorrected chi-square pooling (chisq with use_swain = FALSE)."))
    }
    n_constrained <- attr(results, "n_constrained")
    if (!identical(attr(results, "constraint"), "none") ||
        !is.numeric(n_constrained) || length(n_constrained) != 1L ||
        !is.finite(n_constrained) || n_constrained != 0) {
        return(unavailable("RMSEA CI requires a configural fit with n_constrained = 0."))
    }
    ids <- if ("cluster" %in% names(results)) as.character(results$cluster[rows]) else character()
    if (!length(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
        return(unavailable("RMSEA CI requires unique known cluster IDs."))
    }
    provenance <- attr(results, "provenance")
    if (!is.list(provenance) || is.null(names(provenance)) ||
        anyDuplicated(names(provenance)) || !all(ids %in% names(provenance))) {
        return(unavailable("RMSEA CI requires complete per-cluster fitting provenance."))
    }
    selected <- provenance[match(ids, names(provenance))]
    fields <- c("estimator", "estimator.effective", "test", "likelihood",
                "missing", "categorical")
    ok <- vapply(selected, function(p) {
        test_names <- if (is.list(p) && is.character(p$test) &&
                          length(p$test) == 1L && !is.na(p$test)) {
            trimws(strsplit(p$test, ",", fixed = TRUE)[[1L]])
        } else {
            character()
        }
        is.list(p) && all(fields %in% names(p)) &&
            all(vapply(fields, function(field) {
                value <- p[[field]]
                is.character(value) && length(value) == 1L &&
                    !is.na(value) && nzchar(value)
            }, logical(1))) &&
            identical(p$estimator, "ML") &&
            identical(p$estimator.effective, "ML") &&
            "standard" %in% test_names &&
            all(test_names %in% c("standard", "browne.residual.nt.model")) &&
            p$likelihood %in% c("wishart", "normal") &&
            identical(p$missing, "listwise") &&
            identical(p$categorical, "FALSE")
    }, logical(1))
    if (!all(ok)) {
        return(unavailable("RMSEA CI requires homogeneous complete, continuous, standard ML fits."))
    }
    likelihood <- attr(results, "likelihood")
    if (!is.character(likelihood) || length(likelihood) != 1L ||
        is.na(likelihood) || !identical(tolower(likelihood), selected[[1L]]$likelihood)) {
        return(unavailable("RMSEA CI requires likelihood metadata consistent with the included fits."))
    }
    signatures <- vapply(selected, function(p) paste(unlist(p[fields]), collapse = "|"), character(1))
    if (length(unique(signatures)) != 1L) {
        return(unavailable("RMSEA CI requires homogeneous fitting provenance across included clusters."))
    }
    list(eligible = TRUE, reason = "")
}
