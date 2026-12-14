.cluster_fit_moments <- function(moments, model, sample.cov.rescale = FALSE,
                                 fit_measures = NULL, swain_correction = TRUE,
                                 adjust = "BH", return_lavaan = TRUE,
                                 call = match.call(), ..., yuan2005_requested = FALSE,
                                 yuan2015_requested = FALSE) {
    if (!is.list(moments) || !length(moments) || is.null(names(moments)) ||
        anyNA(names(moments)) || any(!nzchar(names(moments))) || anyDuplicated(names(moments))) {
        stop("Moment input must be a non-empty named list of uniquely named clusters.", call. = FALSE)
    }
    if (!is.character(model) || length(model) != 1L || is.na(model) || !nzchar(model)) {
        stop("`model` must be a single lavaan CFA model string.", call. = FALSE)
    }
    dots <- .normalize_lavaan_args(list(...), lavaan::cfa)
    .reject_unsupported_lavaan_scope(dots, model)
    .reject_cluster_weights(dots)
    reserved <- c("model", "data", "sample.cov", "sample.mean", "sample.nobs",
                  "sample.cov.rescale",
                  "estimator", "likelihood", "meanstructure", "se", "information",
                  "store.vcov", "test", "nacov", "missing", "sampling.weights",
                  "group", "cluster", "constraints")
    if (length(dots) && (is.null(names(dots)) || anyNA(names(dots)) ||
                         any(!nzchar(names(dots))) || anyDuplicated(names(dots)) ||
                         any(.lavaan_arg_key(names(dots)) %in% reserved))) {
        stop("Additional arguments cannot override package-level controls or moment/ML settings.", call. = FALSE)
    }
    if (!is.logical(sample.cov.rescale) || length(sample.cov.rescale) != 1L || is.na(sample.cov.rescale)) {
        stop("`sample.cov.rescale` must be TRUE or FALSE.", call. = FALSE)
    }
    .validate_logical_flag(swain_correction, "swain_correction")
    if (!is.logical(return_lavaan) || length(return_lavaan) != 1L || is.na(return_lavaan)) {
        stop("`return_lavaan` must be TRUE or FALSE.", call. = FALSE)
    }
    has_mean <- vapply(moments, function(z) is.list(z) && !is.null(z$mean), logical(1))
    if (any(has_mean) && !all(has_mean)) stop("Provide means for all clusters or none.", call. = FALSE)

    if (is.character(fit_measures) && anyDuplicated(fit_measures)) {
        stop("`fit_measures` must be NULL or a character vector of unique fit measures.", call. = FALSE)
    }
    request <- .prepare_fit_measure_request(fit_measures, yuan2005_requested = yuan2005_requested,
                                            yuan2015_requested = yuan2015_requested)
    requested_measures <- request$measures
    if (is.null(requested_measures)) requested_measures <- c("chisq", "df", "pvalue", "rmsea")
    fit_measures <- unique(c("chisq", "df", "pvalue", requested_measures))
    fit_measures <- .inject_dependent_fit_measures(fit_measures, is_scaled = FALSE)
    needs_baseline <- .needs_baseline_measures(fit_measures)
    if (needs_baseline && identical(dots$baseline, FALSE)) {
        stop("Baseline-relative fit measures (cfi, tli, ...) require baseline fitting; remove `baseline = FALSE`.", call. = FALSE)
    }
    fit_measures <- .inject_baseline_measures(fit_measures, is_scaled = FALSE)
    if (needs_baseline && is.null(dots$baseline)) dots$baseline <- TRUE

    modeled_observed <- NULL
    fits <- lapply(names(moments), function(id) {
        z <- moments[[id]]
        if (!is.list(z) || !is.matrix(z$covariance) || !is.numeric(z$covariance) ||
            nrow(z$covariance) != ncol(z$covariance) || nrow(z$covariance) < 2L ||
            is.null(rownames(z$covariance)) || !identical(rownames(z$covariance), colnames(z$covariance)) ||
            anyNA(rownames(z$covariance)) || any(!nzchar(rownames(z$covariance))) ||
            anyDuplicated(rownames(z$covariance)) || any(!is.finite(z$covariance)) ||
            !isSymmetric(z$covariance) || inherits(try(chol(z$covariance), silent = TRUE), "try-error")) {
            stop("Cluster '", id, "' needs a finite positive-definite named covariance matrix.", call. = FALSE)
        }
        if (!is.numeric(z$n) || length(z$n) != 1L || !is.finite(z$n) || z$n <= 1 || z$n != floor(z$n)) {
            stop("Cluster '", id, "' needs an integer sample size greater than one.", call. = FALSE)
        }
        if (all(has_mean) && (!is.numeric(z$mean) || is.null(names(z$mean)) ||
            anyDuplicated(names(z$mean)) || !setequal(names(z$mean), rownames(z$covariance)) ||
            any(!is.finite(z$mean)))) {
            stop("Cluster '", id, "' needs a finite named mean for each variable.", call. = FALSE)
        }
        args <- c(list(model = model, sample.cov = z$covariance,
            sample.nobs = z$n, sample.cov.rescale = sample.cov.rescale,
            estimator = "ML", likelihood = "wishart", meanstructure = all(has_mean),
            test = "standard", se = "standard", information = "expected",
            store.vcov = TRUE), dots)
        if (all(has_mean)) args$sample.mean <- z$mean[rownames(z$covariance)]
        fit <- tryCatch(do.call(lavaan::cfa, args), error = function(e) e)
        if (inherits(fit, "error")) stop("Cluster '", id, "' fit failed: ", conditionMessage(fit), call. = FALSE)
        if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
            stop("Cluster '", id, "' fit did not converge.", call. = FALSE)
        }
        observed <- lavaan::lavNames(fit, type = "ov")
        if (z$n <= length(observed)) {
            stop("Cluster '", id, "' needs a sample size larger than the number of modeled observed variables (",
                 length(observed), ").", call. = FALSE)
        }
        if (is.null(modeled_observed)) modeled_observed <<- observed else
            if (!setequal(modeled_observed, observed)) stop("The fitted observed-variable set differs across covariance inputs.", call. = FALSE)
        fit
    })
    names(fits) <- names(moments)
    P <- length(modeled_observed)
    rows <- lapply(names(fits), function(id) {
        fit <- fits[[id]]
        measures <- tryCatch(suppressWarnings(.extract_lavaan_fit_measures(fit, fit_measures)),
                             error = identity)
        if (inherits(measures, "error")) {
            measures <- do.call(c, lapply(fit_measures, function(measure) {
                value <- tryCatch(suppressWarnings(.extract_lavaan_fit_measures(fit, measure)),
                                  error = function(e) NULL)
                if (is.numeric(value)) value
            }))
        }
        measure_values <- .normalize_fit_measures(measures, fit_measures)
        post_check <- tryCatch(suppressWarnings(lavaan::lavInspect(fit, "post.check")),
                               error = function(e) FALSE)
        chisq <- unname(measure_values["chisq"])
        df <- unname(measure_values["df"])
        pvalue <- unname(measure_values["pvalue"])
        core_finite <- is.finite(chisq) && is.finite(df)
        pvalue_available <- is.finite(pvalue) || (is.finite(df) && df == 0 && is.na(pvalue))
        underidentified <- .negative_standard_df_note(fit)
        admissible <- is.null(underidentified) && isTRUE(post_check) && core_finite &&
            pvalue_available
        note <- if (!is.null(underidentified)) underidentified else
            if (!isTRUE(post_check)) "lavaan post-check failed." else
            if (!core_finite || !pvalue_available) "Core fit statistics are unavailable." else ""
        c(list(cluster = id, n_j = moments[[id]]$n), as.list(measure_values),
          list(note = .append_fit_note(note, .fit_measure_note(measures, fit_measures)),
               admissible = admissible, admissibility_note = note))
    })
    result <- .assemble_cluster_results(rows, fit_measures)
    chisq_family <- list(chisq = "chisq", df = "df", pvalue = "pvalue", rmsea = "rmsea")
    swain_enabled <- isTRUE(swain_correction)
    provenance <- stats::setNames(lapply(fits, .fit_provenance,
        lav_opts = NULL, is_wishart = TRUE), names(fits))
    result <- .post_process_cluster_results(result, swain_enabled,
        chisq_family = chisq_family, P = P, adjust = adjust, n_minus = TRUE,
        swain_issue = if (swain_enabled) vapply(fits, .ordinary_swain_issue,
            character(1), verify_zero_df = TRUE),
        configural_provenance = provenance,
        yuan2005_info = if (yuan2005_requested) Map(function(fit, prov, row) {
            .yuan2005_fit_info(fit, prov, is_wishart = TRUE, verify_zero_df = TRUE,
                           fm = unlist(row[intersect(names(row),
                               c("baseline.chisq", "baseline.df"))]))
        }, fits, provenance, rows),
        yuan2005_indices = intersect(request$yuan2005, .yuan2005_index_names),
        yuan2015_info = if (yuan2015_requested) Map(function(fit, prov, row, z) {
            .yuan2015_fit_info(fit, prov, row$admissible, sample.cov = z$covariance,
                               input_n = z$n)
        }, fits, provenance, rows, moments))
    .report_unavailable_swain_measures(result, request$swain)
    .report_unavailable_yuan2005_measures(result, request$yuan2005)
    .report_unavailable_yuan2015_measures(result, request$yuan2015)
    new_cluster_fit(result, constraint = "none", fit_measures = fit_measures,
        is_scaled = FALSE, chisq_family = chisq_family,
        swain_correction = swain_enabled, adjust = adjust, P = P,
        lavaan_fits = if (isTRUE(return_lavaan)) fits else NULL,
        call = call, likelihood = "wishart", provenance = provenance)
}
