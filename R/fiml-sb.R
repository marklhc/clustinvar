#' SB-type mean correction for a single FIML fit
#'
#' Computes the mean-scaled statistic of Savalei and Rosseel (2022,
#' Equations 30, 35-37, and 39) with expected information evaluated at the structured
#' model for the projection matrix `U`, and a sandwich covariance `Omega`
#' evaluated at the saturated model. The sandwich uses expected information
#' and the outer product of casewise scores. The statistic is `T / c`, where
#' `T` is the standard ML statistic and `c = trace(U %*% Omega) / df`.
#' This extends the complete-data Satorra-Bentler mean correction; it does
#' not request lavaan's `test = "satorra.bentler"`, which uses listwise
#' deletion when asked to handle incomplete data.
#'
#' @param fit A converged, single-group, single-level lavaan fit to raw,
#'   continuous, unweighted observations, with `missing = "ml"` (or `"fiml"`),
#'   normal ML likelihood, a saturated H1 model, and a mean structure.
#'   Use `test = "standard"`; the function does not use any stored scaled
#'   statistic. Clustered fits, exogenous covariates, standardization of
#'   observed variables, bounds, and equality/inequality constraints are
#'   unsupported. The model must have positive degrees of freedom and an
#'   unforced, stationary H0 solution. For partially observed data, the
#'   saturated H1 EM step is rerun to verify the stored moments. H1
#'   estimation warnings, including exhaustion of the EM iteration limit,
#'   invalidate the result even if they were suppressed during fitting.
#' @param swain_correction Logical; multiply the mean-scaled statistic by
#'   the package's Swain factor based on the retained sample size `N`.
#'   Applied only when all model degrees of freedom come from covariance
#'   restrictions; otherwise the Swain outputs are `NA` and the SB outputs
#'   are unchanged.
#'   This is an empirical extension of a correction for normal-theory
#'   covariance models, not a general finite-sample calibration. Wishart
#'   likelihood (`N - 1`) is not supported for this FIML diagnostic.
#'
#' @return A one-row data frame with the retained sample size (`n`), model
#'   `df`, unscaled `chisq.raw`, `trace.u.omega`, `c.sb.fiml`, `chisq.sb.fiml`,
#'   and `pvalue.sb.fiml`. If requested, adds `c.swain`, `chisq.sb.fiml.swain`,
#'   and `pvalue.sb.fiml.swain` (`NA` if the Swain factor is unavailable).
#'   The p-values use an approximate chi-square reference. The output is not
#'   a [cluster_fit()] object or an input to [pool_cluster_chisq()]. To
#'   calculate and pool this diagnostic across clusters, use
#'   `cluster_fit(..., test = "fiml.sb")`.
#' @details Table 6 of Savalei and Rosseel (2022) places the expected-information
#'   matrices used here in the complete-data or missing-completely-at-random
#'   case, not general missing at random. Treat this variant as a sensitivity
#'   analysis outside those conditions. This diagnostic does not
#'   adjust for serial dependence, compare nested fits, or provide an omnibus
#'   invariance test. It relies on private information-matrix interfaces in
#'   lavaan (tested with 0.7-3 and 0.7-4). The expected internal signatures are
#'   verified before computation; if they change, the function stops with
#'   guidance instead of returning a number. Refit objects saved with any other
#'   version using the installed version before calling this function.
#'   The complete-data Yuan 2017 extension is available separately through
#'   [cluster_fit()]; this function does not return the e20 correction.
#' @references Savalei, V., & Rosseel, Y. (2022). Computational options for
#'   standard errors and test statistics with incomplete normal and nonnormal
#'   data in SEM. *Structural Equation Modeling*, 29(2), 163-181.
#'   \doi{10.1080/10705511.2021.1877548}
#' @export
fiml_sb <- function(fit, swain_correction = TRUE) {
    .fiml_sb_fit(fit, swain_correction)
}

.fiml_sb_fit <- function(fit, swain_correction = TRUE, spectrum = FALSE) {
    if (!inherits(fit, "lavaan")) {
        stop("`fit` must be a fitted lavaan object.", call. = FALSE)
    }
    .validate_logical_flag(swain_correction, "swain_correction")
    internals <- .fiml_sb_internals()
    if (!identical(package_version(fit@version), utils::packageVersion("lavaan"))) {
        stop("Refit with the installed lavaan version before using `fiml_sb()`.",
             call. = FALSE)
    }
    opts <- lavaan::lavInspect(fit, "options")
    if (!identical(opts$missing, "ml") || !identical(opts$likelihood, "normal") ||
        !identical(opts$estimator, "ML")) {
        stop("Refit using ML, `missing = \"ml\"` and `likelihood = \"normal\"`.",
             call. = FALSE)
    }
    data <- fit@Data
    if (!isTRUE(opts$do.fit) || !lavaan::lavInspect(fit, "converged") ||
        !isTRUE(opts$h1) || length(fit@h1$implied) == 0L ||
        data@ngroups != 1L || data@nlevels != 1L || length(data@cluster) ||
        length(data@ordered) || .lavaan_has_sampling_weights(fit) ||
        isTRUE(opts$conditional.x) || length(lavaan::lavNames(fit, type = "ov.x")) ||
        isTRUE(opts$std.ov) || !isTRUE(opts$meanstructure)) {
        stop(paste(
            "Use a converged, single-group, single-level FIML fit to raw",
            "continuous, unweighted observations, with a mean structure and saturated H1;",
            "clustered observations, exogenous covariates and std.ov are unsupported."
        ), call. = FALSE)
    }
    pt <- lavaan::parTable(fit)
    free <- pt$free > 0L
    if (any(pt$op %in% c("==", ">", "<")) ||
        anyDuplicated(pt$free[free]) ||
        any(is.finite(pt$lower[free])) || any(is.finite(pt$upper[free])) ||
        (length(opts$bounds) && !identical(opts$bounds, "none")) ||
        any(lengths(opts$optim.bounds) > 0L)) {
        stop("Equality/inequality-constrained or bounded fits are unsupported.",
             call. = FALSE)
    }
    .fiml_sb_check_optimum(fit, opts, sum(free), internals)
    standard <- lavaan::lavInspect(fit, "test")[["standard"]]
    df <- standard$df
    raw <- standard$stat
    if (length(df) != 1L || !is.finite(df) || df <= 0 ||
        length(raw) != 1L || !is.finite(raw) || raw < 0) {
        stop("A finite, nonnegative standard ML statistic with positive df is required.",
             call. = FALSE)
    }
    p <- length(lavaan::lavNames(fit, type = "ov"))
    delta <- internals$delta(lavmodel = fit@Model)[[1L]]
    if (!is.matrix(delta) || nrow(delta) != p + p * (p + 1) / 2 ||
        ncol(delta) != sum(free) || any(!is.finite(delta))) {
        stop("Unexpected lavaan moment Jacobian; refit with a compatible lavaan version.",
             call. = FALSE)
    }
    components <- tryCatch(.fiml_sb_trace(fit, opts, internals, delta, spectrum),
                           error = function(e) {
        stop("Cannot compute the FIML SB-type correction: ", conditionMessage(e),
             call. = FALSE)
    })
    trace <- components$trace
    scale <- trace / df
    if (!is.finite(scale) || scale <= 0 || !is.finite(raw / scale)) {
        stop("The FIML SB-type scaling factor does not yield a finite statistic.",
             call. = FALSE)
    }
    n <- lavaan::lavInspect(fit, "nobs")
    result <- data.frame(n = n, df = df, chisq.raw = raw, trace.u.omega = trace,
                         c.sb.fiml = scale, chisq.sb.fiml = raw / scale,
                         pvalue.sb.fiml = stats::pchisq(raw / scale, df, lower.tail = FALSE))
    if (swain_correction) {
        # Delta is ordered as observed means followed by covariance moments.
        # Compare the covariance-only df with total df; counting free
        # intercepts would miss restrictions involving latent means.
        cov_delta <- delta[-seq_len(p), , drop = FALSE]
        cov_rank <- if (ncol(cov_delta)) qr(cov_delta)$rank else 0L
        cov_df <- nrow(cov_delta) - cov_rank
        result$c.swain <- if (cov_df == df) {
            .swain_correction_factor(df, n, p, n_minus = FALSE)
        } else NA_real_
        result$chisq.sb.fiml.swain <- result$chisq.sb.fiml * result$c.swain
        result$pvalue.sb.fiml.swain <- stats::pchisq(result$chisq.sb.fiml.swain, df,
                                                     lower.tail = FALSE)
    }
    if (spectrum) attr(result, "spectrum") <- components$spectrum
    result
}

# Keep the private lavaan interface in one place, so a changed/missing
# interface does not alter any of clustinvar's ordinary fit paths. `functions`
# is an internal testing seam for the interface guard.
.fiml_sb_internals <- function(version = utils::packageVersion("lavaan"),
                               functions = NULL) {
    if (version < "0.7-3") {
        stop("The FIML SB-type correction needs lavaan >= 0.7-3. Update lavaan and refit.",
             call. = FALSE)
    }
    required <- c("lav_model_h1_info", "lav_model_h1_info_firstorder", "lav_model_delta",
                  "lav_samp_mi_aux_moments", "lav_warn")
    if (is.null(functions)) {
        ns <- asNamespace("lavaan")
        functions <- lapply(required, get0, envir = ns, inherits = FALSE,
                            mode = "function")
    }
    args <- list("lavobject", "lavobject", "lavmodel",
                 c("y", "aux", "mp", "yp", "nobs", "max_iter", "tol",
                   "non_pd_action", "non_pd_tol", "acceleration"), "x")
    compatible <- mapply(function(f, a) is.function(f) && all(a %in% names(formals(f))),
                         functions, args)
    if (!all(compatible)) {
        stop("Incompatible lavaan information-matrix interface. Use lavaan 0.7-3 or 0.7-4 and refit.",
             call. = FALSE)
    }
    stats::setNames(functions, c("info", "firstorder", "delta", "h1_em", "warn"))
}

.fiml_sb_check_optimum <- function(fit, opts, n_free, internal) {
    opt <- fit@optim
    if (isTRUE(opts$optim.force.converged) || any(nzchar(opt$warn.txt))) {
        stop("H0 convergence was forced or the optimizer reported a problem. Refit H0.",
             call. = FALSE)
    }
    if (n_free > 0L) {
        gradient <- opt$dx
        if (!length(gradient)) gradient <- lavaan::lavInspect(fit, "gradient")
        if (length(gradient) != n_free || any(!is.finite(gradient)) ||
            any(abs(gradient) > min(opts$optim.dx.tol, 1e-3))) {
            stop("H0 has no verified near-zero gradient. Refit H0 with gradient checks enabled.",
                 call. = FALSE)
        }
    }
    .verify_fiml_h1(fit, opts, internal)
}

.verify_fiml_h1 <- function(fit, opts, internal = NULL) {
    data <- fit@Data
    if (!anyNA(data@X[[1L]])) return(invisible(NULL))
    if (is.null(internal)) internal <- .fiml_sb_internals()

    # lavaan 0.7-3 stores the H1 moments, but discards the EM convergence
    # flag. Replay the same H1 step and treat its warnings as failures.
    em <- opts$em.h1.args
    previous <- internal$warn()
    on.exit(internal$warn(previous))
    internal$warn(TRUE)
    fail <- function(e) {
        stop("Cannot verify saturated H1 estimation: ", conditionMessage(e),
             ". Refit without H1 estimation warnings (see `em.h1.args`).",
             call. = FALSE)
    }
    verified <- tryCatch(internal$h1_em(
        y = data@X[[1L]], aux = data@aux[[1L]], mp = data@Mp[[1L]],
        yp = fit@SampleStats@missing[[1L]], nobs = data@nobs[[1L]],
        max_iter = em$max_iter, tol = em$tol, non_pd_action = "warn",
        non_pd_tol = em$non_pd_tol, acceleration = em$acceleration
    ), warning = identity, error = identity)
    if (inherits(verified, "condition")) fail(verified)
    h1 <- fit@h1$implied
    same <- function(x, y) isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = 1e-8))
    if (!same(h1$cov[[1L]], verified$sigma) || !same(h1$mean[[1L]], verified$mu)) {
        stop("Stored saturated H1 moments could not be reproduced. Refit with current lavaan.",
             call. = FALSE)
    }
    invisible(NULL)
}

.fiml_sb_trace <- function(fit, opts, internal, delta, spectrum = FALSE) {
    # Savalei & Rosseel (2022), Eqs. 30, 35-37, and 39: expected/structured W
    # defines U; saturated expected information and casewise scores
    # define the bread and meat of Omega, respectively.
    # lav_model_h1_unpack() takes options from lavobject, so pass a local
    # copy with the desired options rather than supplying lavoptions too.
    opts$information <- rep("expected", 2L)
    opts$h1.information <- rep("structured", 2L)
    fit@Options <- opts
    w <- internal$info(lavobject = fit)[[1L]]

    opts$h1.information <- rep("unstructured", 2L)
    fit@Options <- opts
    a <- internal$info(lavobject = fit)[[1L]]
    b <- internal$firstorder(lavobject = fit)[[1L]]
    a_inv <- chol2inv(chol(a))
    omega <- a_inv %*% b %*% a_inv

    wd <- w %*% delta
    u <- w
    if (ncol(delta)) {
        u <- w - wd %*% chol2inv(chol(crossprod(delta, wd))) %*% t(wd)
    }
    trace <- sum(u * t(omega))
    # The spectrum is optional: a failed spectral verification must not
    # invalidate the existing mean-scaled statistic.
    residual <- if (spectrum) tryCatch(
        .fiml_sb_spectrum(w, delta, omega, trace), error = identity
    )
    list(trace = trace, spectrum = residual)
}

.fiml_sb_spectrum <- function(w, delta, omega, trace) {
    # If R'R = W, U = R' Q_res Q_res' R. The nonzero spectrum of
    # U Omega is that of Q_res' R Omega R' Q_res (symmetric PSD).
    r <- chol(w)
    tangent <- r %*% delta
    if (ncol(tangent)) {
        col_scale <- apply(abs(tangent), 2L, max)
        if (any(!is.finite(col_scale) | col_scale <= 0)) stop("FIML tangent is rank deficient")
        basis <- qr(sweep(tangent, 2L, col_scale, "/"))
        if (basis$rank != ncol(tangent)) stop("FIML tangent is rank deficient")
        coord <- crossprod(qr.Q(basis, complete = TRUE)[,
                           -seq_len(basis$rank), drop = FALSE], r)
    } else {
        coord <- r
    }
    sandwich <- tcrossprod(coord %*% omega, coord)
    values <- eigen((sandwich + t(sandwich)) / 2, symmetric = TRUE,
                    only.values = TRUE)$values
    cutoff <- length(values) * .Machine$double.eps * max(abs(values))
    positive <- values[values > cutoff]
    if (any(values < -10 * cutoff) ||
        !isTRUE(all.equal(sum(positive), trace, tolerance = 1e-8))) {
        stop("the FIML residual spectrum does not reproduce the SB trace")
    }
    list(rank = length(positive), t1 = sum(positive), t2 = sum(positive^2),
         eigenvalues = positive)
}

.requests_fiml_sb <- function(args) {
    tests <- unlist(args[names(args) %in% "test"], use.names = FALSE)
    "fiml.sb" %in% tolower(tests)
}

# Resolve explicit options before any reference or local lavaan call.
.fiml_sb_options <- function(dots, constraint, other = list()) {
    if (identical(constraint, "all")) {
        stop('`test = "fiml.sb"` requires refitting each cluster; `constraint = "all"` is unsupported.',
             call. = FALSE)
    }
    required <- list(test = "standard", estimator = "ML", missing = "ml",
                     likelihood = "normal", meanstructure = TRUE, h1 = TRUE)
    allowed <- list(estimator = "ml", missing = c("ml", "fiml", "direct"), likelihood = "normal",
                    meanstructure = TRUE, h1 = TRUE)
    if (sum(names(dots) %in% "test") > 1L || sum(names(other) %in% "test") > 1L) {
        stop("Conflicting explicit options: supply `test` only once for SB-FIML.",
             call. = FALSE)
    }
    dot_test <- dots[["test"]]
    other_test <- other[["test"]]
    is_test <- function(value, choice) is.character(value) && length(value) == 1L &&
        is.null(dim(value)) && !is.na(value) && tolower(value) == choice
    selects_in_dots <- is_test(dot_test, "fiml.sb") &&
        (is.null(other_test) || is_test(other_test, "standard"))
    selects_in_other <- !"test" %in% names(dots) && is_test(other_test, "fiml.sb")
    if (!selects_in_dots && !selects_in_other) {
        stop('SB-FIML has conflicting or duplicated explicit `test` options. ',
             'Select `test = "fiml.sb"` once; only `fit_function_args` may also ',
             'specify the internal `test = "standard"` when `...` selects SB-FIML.',
             call. = FALSE)
    }
    dots[["test"]] <- required[["test"]]
    for (nm in names(allowed)) {
        for (source in list(dots, other)) {
            if (sum(names(source) %in% nm) > 1L) {
                stop("Conflicting explicit options: supply `", nm, "` only once for SB-FIML.",
                     call. = FALSE)
            }
            value <- source[[nm]]
            if (is.null(value)) next
            if (is.character(allowed[[nm]]) && is.character(value)) value <- tolower(value)
            if (length(value) != 1L ||
                !any(vapply(as.list(allowed[[nm]]), identical, logical(1), value))) {
                stop('`test = "fiml.sb"` requires `', nm, " = ",
                     deparse(required[[nm]]),
                     "` (conflicting explicit option).", call. = FALSE)
            }
        }
        dots[[nm]] <- required[[nm]]
    }
    utils::modifyList(other, dots, keep.null = TRUE)
}

.fiml_sb_columns <- function(swain = TRUE) {
    c("chisq.sb.fiml", "pvalue.sb.fiml", "c.sb.fiml", "rmsea.sb.fiml",
      if (isTRUE(swain)) c("chisq.sb.fiml.swain", "pvalue.sb.fiml.swain",
                           "c.swain", "rmsea.sb.fiml.swain"))
}

.has_fiml_sb <- function(x) {
    identical(attr(x, "chisq_family")$family, "fiml.sb") ||
        any(vapply(attr(x, "provenance"), function(p) {
            is.list(p) && identical(p$test, "fiml.sb")
        }, logical(1))) ||
        (is.data.frame(x) && any(vapply(x[.is_sb_chisq_col(names(x))], function(column) {
            is.numeric(column) && any(is.finite(column))
        }, logical(1))))
}

.is_sb_chisq_col <- function(x) {
    x %in% c("chisq.sb.fiml", "chisq.sb.fiml.swain", "chisq.sb.fiml.yuan2005",
             "chisq.sb.fiml.yuan2015", "chisq.sb.fiml.yuan2017")
}

.reject_fiml_sb_inference <- function(x) {
    if (.has_fiml_sb(x)) {
        stop("SB-FIML is a per-cluster fit correction, not supported for nested LRTs or distributed invariance estimation.",
             call. = FALSE)
    }
}
