#' Invariance analysis across separate cluster fits
#'
#' Fits measurement-invariance models separately within each cluster, as an
#' alternative to joint multigroup lavaan estimation. The configural model
#' estimates the same structure independently in each cluster; metric and
#' scalar models additionally estimate a cluster-common loading pattern and,
#' for scalar, common intercept contrasts using the distributed estimators of
#' [cluster_metric()] and [cluster_scalar()].
#'
#' @param data A data frame containing the observed variables and cluster IDs;
#'   an existing configural [cluster_fit()] object (`constraint = "none"`, with
#'   lavaan fits retained via `return_lavaan = TRUE` when `cluster.equal`
#'   requests metric or scalar models; `cluster`, `model`, and the moment
#'   arguments must then be `NULL`); or `NULL` when supplying the
#'   covariance-moment arguments (leave `cluster` unspecified and supply
#'   `model`).
#' @param cluster Name of the column in `data` identifying cluster membership,
#'   or a vector (or factor) matching the rows of `data`.
#' @param model Lavaan model syntax string. The configural stage fits the model
#'   as supplied; metric and scalar models additionally require a
#'   single-factor CFA.
#' @param cluster.equal Character vector selecting the invariance level:
#'   `character(0)` or `"none"` (configural), `"loadings"` (metric), or
#'   `c("loadings", "intercepts")` (scalar). Names follow lavaan's
#'   `group.equal` vocabulary but are interpreted by this package, because
#'   passing them to single-cluster fits cannot impose equality across
#'   clusters. Additional `group.equal` values such as `"residuals"` are not
#'   yet supported and are rejected with an error.
#' @param marker For metric and scalar models, the observed indicator that
#'   normalizes the common loading (and intercept) pattern.
#' @param method For metric and scalar models, `"profile"` (default) or `"md"`;
#'   see [cluster_metric()].
#' @param clusters Optional character or numeric vector of cluster IDs to
#'   select. Selection is applied to the configural result after the
#'   per-cluster fits, so it shapes everything returned, including the
#'   configural table. Unknown IDs error, and at least two selected clusters
#'   are required; see [cluster_metric()].
#' @param max_steps For metric and scalar profile models, maximum scoring
#'   updates; see [cluster_scalar()].
#' @param control For metric and scalar profile models, named profile-control
#'   list; see [cluster_metric()].
#' @param return_lavaan Logical. Retain the per-cluster configural lavaan fits
#'   (required for metric and scalar models) and, for profile fits, the final
#'   conditional fits.
#' @param sample.cov,sample.mean,sample.nobs Covariance-moment input in
#'   lavaan's style; see [cluster_fit()]. A named covariance matrix or list of
#'   matrices per cluster, optional means (required for scalar models), and
#'   `sample.nobs` (required with `sample.cov`): a named numeric vector of one
#'   sample size per covariance matrix.
#' @param sample.cov.rescale Logical passed with lavaan-style moment input;
#'   see [cluster_fit()].
#' @param swain_correction,adjust Applied to the configural-stage results; for
#'   moment input they are passed to [cluster_fit()].
#' @param ... Additional arguments reserved for future invariance levels.
#'
#' @details
#' Raw-data input fits the model separately within each cluster (Wishart
#' likelihood, ordinary ML, expected information) with a mean structure so the
#' same fits support metric and scalar models; no pooled reference model is
#' estimated, and at least two clusters are required in every input mode.
#' Covariance-moment input uses the [cluster_fit()] moment interface: supply
#' `sample.cov` (unbiased covariance matrices), optionally `sample.mean`, and
#' the required `sample.nobs` as named entries per cluster. Means are required
#' for scalar models. A previously returned `configural` result from
#' [cluster_invariance()] (or a compatible configural [cluster_fit()] object)
#' may be passed as `data` to avoid refitting the configural stage.
#'
#' Metric and scalar estimation uses the distributed estimators documented in
#' [cluster_metric()] and [cluster_scalar()]: MD combines cluster estimates
#' with their delta-method covariances (Wald-type equality test), and profile
#' refits each cluster conditionally at common coordinates. LR tests compare
#' the constrained model with the configural model, not metric versus scalar.
#'
#' @return A list of class `cluster_invariance` with elements `level` (the
#'   requested model: `"configural"`, `"metric"`, or `"scalar"`), `method`,
#'   `configural` (the configural [cluster_fit()] object), and, for metric and
#'   scalar models, `result` (a `cluster_metric` or `cluster_scalar` object).
#'   Print methods summarize both stages; `summary()` returns the object
#'   unchanged.
#'
#' @examples
#' \dontrun{
#' cfg <- cluster_invariance(dat, cluster = "country", model = model)
#' metric <- cluster_invariance(cfg$configural,
#'   cluster.equal = "loadings", marker = "item1")
#' scalar <- cluster_invariance(dat, cluster = "country", model = model,
#'   cluster.equal = c("loadings", "intercepts"), marker = "item1")
#' # Covariance-moment input
#' moment_fit <- cluster_invariance(model = model,
#'   sample.cov = covariances, sample.mean = means, sample.nobs = sizes,
#'   cluster.equal = "loadings", marker = "item1")
#' }
#' @export
cluster_invariance <- function(data = NULL, cluster = NULL, model = NULL,
                               cluster.equal = "none", marker = NULL,
                               method = c("profile", "md"), clusters = NULL,
                               max_steps = 10L, control = list(),
                               return_lavaan = TRUE,
                               sample.cov = NULL, sample.mean = NULL,
                               sample.nobs = NULL,
                               sample.cov.rescale = FALSE,
                               swain_correction = TRUE, adjust = "BH", ...) {
    call <- match.call()
    method <- match.arg(method)
    dots <- list(...)
    if (length(dots)) {
        stop("Unknown arguments: ", paste(names(dots), collapse = ", "),
             ". Additional invariance levels are not yet supported.", call. = FALSE)
    }

    # Resolve the invariance level from cluster.equal.
    if (is.null(cluster.equal)) cluster.equal <- "none"
    if (!is.character(cluster.equal)) {
        stop("`cluster.equal` must be a character vector.", call. = FALSE)
    }
    cluster.equal <- if (length(cluster.equal) == 1L && cluster.equal == "none") character(0) else cluster.equal
    if (!length(cluster.equal)) {
        level <- "configural"
    } else if (length(cluster.equal) == 1L && identical(cluster.equal, "loadings")) {
        level <- "metric"
    } else if (length(cluster.equal) == 2L && identical(sort(cluster.equal),
            c("intercepts", "loadings"))) {
        level <- "scalar"
    } else {
        stop("`cluster.equal` must be \"none\"/character(0) (configural), \"loadings\" (metric), or c(\"loadings\", \"intercepts\") (scalar).", call. = FALSE)
    }

    configural <- if (inherits(data, "cluster_fit")) {
        if (!is.null(cluster) || !is.null(model) || !is.null(sample.cov) ||
            !is.null(sample.mean) || !is.null(sample.nobs)) {
            stop("When `data` is a cluster_fit object, moment and raw-data inputs must be NULL.", call. = FALSE)
        }
        if (!identical(attr(data, "constraint"), "none")) {
            stop("`data` must contain independent configural fits (`constraint = \"none\"`).", call. = FALSE)
        }
        if (level != "configural" && is.null(attr(data, "lavaan_fits"))) {
            stop("Configural fits must be retained for metric and scalar models: refit with `return_lavaan = TRUE`.", call. = FALSE)
        }
        data
    } else if (!is.null(sample.cov)) {
        if (!is.null(data) || !is.null(cluster)) {
            stop("Supply either `data`/`cluster`/`model` or moment arguments, not both.", call. = FALSE)
        }
        if (is.null(model)) {
            stop("`model` is required with moment input.", call. = FALSE)
        }
        covariances <- if (is.matrix(sample.cov)) list(sample.cov) else sample.cov
        if (length(covariances) < 2L) {
            stop("At least two clusters are required.", call. = FALSE)
        }
        configural <- .cluster_invariance_configural(
            moments = list(sample.cov = sample.cov, sample.mean = sample.mean,
                sample.nobs = sample.nobs),
            model = model, sample.cov.rescale = sample.cov.rescale,
            return_lavaan = return_lavaan, swain_correction = swain_correction,
            adjust = adjust, call = call)
        if (level != "configural" && is.null(attr(configural, "lavaan_fits"))) {
            stop("Configural fits must be retained for metric and scalar models: use `return_lavaan = TRUE`.", call. = FALSE)
        }
        configural
    } else if (is.null(data)) {
        stop("Supply `data` with `cluster` and `model`, moment arguments (`sample.cov`, `sample.mean`, `sample.nobs`), or a configural cluster_fit object.", call. = FALSE)
    } else {
        if (!is.null(sample.mean) || !is.null(sample.nobs)) {
            stop("Supply either `data`/`cluster`/`model` or moment arguments, not both.", call. = FALSE)
        }
        .cluster_invariance_configural(data = data, cluster = cluster,
            model = model, return_lavaan = return_lavaan,
            swain_correction = swain_correction, adjust = adjust, call = call)
    }

    if (!is.null(clusters)) {
        # Apply selection once, before the configural early return, so
        # configural results honor it and unselected clusters cannot fail
        # downstream metric/scalar estimation.
        configural <- .select_cluster_rows(configural, clusters)
        if (nrow(configural) < 2L) {
            stop("At least two selected clusters are required.", call. = FALSE)
        }
    }

    if (level == "configural") {
        result <- list(call = call, level = level, method = method,
            configural = configural, result = NULL)
        class(result) <- "cluster_invariance"
        return(result)
    }

    if (is.null(marker) || length(marker) != 1L || !is.character(marker) || is.na(marker) || !nzchar(marker)) {
        stop("`marker` is required for metric and scalar models.", call. = FALSE)
    }
    result <- if (level == "metric") {
        cluster_metric(configural, marker = marker, method = method,
            max_steps = max_steps, control = control,
            return_lavaan = return_lavaan && method == "profile")
    } else {
        cluster_scalar(configural, marker = marker, method = method,
            max_steps = max_steps, control = control,
            return_lavaan = return_lavaan && method == "profile")
    }
    out <- list(call = call, level = level, method = method,
        configural = configural, result = result)
    class(out) <- "cluster_invariance"
    out
}

#' Print a cluster_invariance object
#'
#' Prints a header (invariance level, estimation method, number of clusters),
#' the configural-stage `cluster_fit` table, and, for metric and scalar
#' models, the `cluster_metric`/`cluster_scalar` summary.
#'
#' @param x A `cluster_invariance` object from [cluster_invariance()].
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.cluster_invariance <- function(x, ...) {
    cat("<cluster_invariance>", x$level, "model")
    if (x$level != "configural") cat(";", x$method, "method")
    cat("; ", length(x$configural$cluster), "clusters\n", sep = "")
    print(x$configural)
    if (!is.null(x$result)) print(x$result)
    invisible(x)
}

#' Summarize a cluster_invariance object
#'
#' @param object A `cluster_invariance` object from [cluster_invariance()].
#' @param ... Unused.
#' @return The object, unchanged. The detailed content is accessible through
#'   its elements (`configural`, `result`).
#' @export
summary.cluster_invariance <- function(object, ...) object

# Direct configural fitting for cluster_invariance(): fits the supplied model
# syntax separately in each cluster without a pooled reference fit. Raw-data
# input always uses a mean structure so results can be reused for scalar
# analysis; covariance-moment input requires means only for scalar.
.cluster_invariance_configural <- function(data = NULL, cluster = NULL,
                                            model = NULL, moments = NULL,
                                            sample.cov.rescale = FALSE,
                                            return_lavaan = TRUE,
                                            swain_correction = TRUE,
                                            adjust = "BH",
                                            fit_measures = NULL,
                                            call = match.call()) {
    if (is.null(moments)) {
        if (is.null(data) || is.null(cluster) || is.null(model)) {
            stop("Provide either `data` with `cluster` and `model`, or moment arguments.", call. = FALSE)
        }
        if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
        if (is.character(cluster) && length(cluster) == 1L) {
            if (!(cluster %in% names(data))) {
                stop("cluster '", cluster, "' not found as column in data.", call. = FALSE)
            }
            cluster_vec <- data[[cluster]]
        } else if (is.vector(cluster) || is.factor(cluster)) {
            if (length(cluster) != nrow(data)) {
                stop("cluster vector length (", length(cluster),
                     ") does not match rows of data (", nrow(data), ").", call. = FALSE)
            }
            cluster_vec <- cluster
        } else {
            stop("`cluster` must be a column name or a vector matching the rows of data.", call. = FALSE)
        }
        if (!is.character(model) || length(model) != 1L || is.na(model) || !nzchar(model)) {
            stop("`model` must be a single lavaan model syntax string.", call. = FALSE)
        }
        if (anyNA(cluster_vec)) {
            warning("Rows with missing cluster IDs are excluded.", call. = FALSE)
            keep <- !is.na(cluster_vec)
            data <- data[keep, , drop = FALSE]
            cluster_vec <- cluster_vec[keep]
        }
        if (nrow(data) == 0L) stop("No observations with non-missing cluster IDs.", call. = FALSE)

        unique_clusters <- sort(unique(as.character(cluster_vec)))
        if (length(unique_clusters) < 2L) {
            stop("At least two clusters are required.", call. = FALSE)
        }
        fits <- vector("list", length(unique_clusters))
        names(fits) <- unique_clusters
        rows <- vector("list", length(unique_clusters))
        for (id in unique_clusters) {
            data_j <- data[as.character(cluster_vec) == id, , drop = FALSE]
            fit <- tryCatch(
                do.call(lavaan::cfa, list(model = model, data = data_j,
                    meanstructure = TRUE, estimator = "ML", likelihood = "wishart",
                    test = "standard", se = "standard", information = "expected",
                    store.vcov = TRUE, warn = FALSE)),
                error = function(e) e)
            if (inherits(fit, "error")) {
                stop("Cluster '", id, "' fit failed: ", conditionMessage(fit), call. = FALSE)
            }
            fits[[id]] <- fit
            n_j <- lavaan::lavInspect(fit, "nobs")
            n_j <- if (length(n_j)) as.numeric(n_j)[1L] else nrow(data_j)
            fm <- tryCatch(suppressWarnings(lavaan::fitMeasures(fit,
                c("chisq", "df", "pvalue", "rmsea"))), error = function(e) NULL)
            post_check <- tryCatch(suppressWarnings(lavaan::lavInspect(fit, "post.check")),
                error = function(e) FALSE)
            converged <- isTRUE(lavaan::lavInspect(fit, "converged"))
            chisq <- unname(as.numeric(fm["chisq"] %||% NA_real_))
            df <- unname(as.numeric(fm["df"] %||% NA_real_))
            pvalue <- unname(as.numeric(fm["pvalue"] %||% NA_real_))
            rmsea <- unname(as.numeric(fm["rmsea"] %||% NA_real_))
            core_finite <- is.finite(chisq) && is.finite(df)
            pvalue_available <- is.finite(pvalue) || (is.finite(df) && df == 0 && is.na(pvalue))
            admissible <- converged && isTRUE(post_check) && core_finite && pvalue_available
            note <- if (!converged) "Did not converge." else
                if (!isTRUE(post_check)) "lavaan post-check failed." else
                if (!core_finite || !pvalue_available) "Core fit statistics are unavailable." else ""
            rows[[id]] <- list(cluster = id, n_j = n_j, chisq = chisq, df = df,
                pvalue = pvalue, rmsea = rmsea, note = note,
                admissible = admissible, admissibility_note =
                    if (admissible) "" else note)
        }
        result <- as.data.frame(do.call(rbind, lapply(rows, function(row) {
            as.data.frame(row, stringsAsFactors = FALSE, check.names = FALSE)
        })), stringsAsFactors = FALSE, check.names = FALSE)
        P <- length(lavaan::lavNames(fits[[1]], type = "ov"))
    } else {
        if (!is.null(data) || !is.null(cluster)) {
            stop("Supply either `data`/`cluster`/`model` or moment arguments, not both.", call. = FALSE)
        }
        # Reuse cluster_fit()'s moment pipeline (validation, per-cluster ML
        # fits, admissibility, and fit-measure assembly); it fixes Wishart,
        # ordinary ML, and expected information, matching the raw-data path.
        return(cluster_fit.default(model = model,
            sample.cov = moments$sample.cov, sample.mean = moments$sample.mean,
            sample.nobs = moments$sample.nobs,
            sample.cov.rescale = sample.cov.rescale, constraint = "none",
            fit_measures = fit_measures, swain_correction = swain_correction,
            adjust = adjust, return_lavaan = return_lavaan))
    }

    chisq_family <- list(chisq = "chisq", df = "df", pvalue = "pvalue", rmsea = "rmsea")
    result <- .post_process_cluster_results(result, swain_correction,
        chisq_family = chisq_family, P = P, adjust = adjust, n_minus = TRUE)
    provenance <- stats::setNames(lapply(fits, function(f) {
        opts <- lavaan::lavInspect(f, "options")
        list(estimator = opts$estimator.orig %||% opts$estimator,
             estimator.effective = opts$estimator,
             test = paste(opts$test, collapse = " "),
             likelihood = opts$likelihood %||% "normal",
             missing = opts$missing %||% NA_character_,
             categorical = FALSE)
    }), names(fits))
    new_cluster_fit(result, constraint = "none",
        fit_measures = c("chisq", "df", "pvalue", "rmsea"),
        is_scaled = FALSE, chisq_family = chisq_family,
        swain_correction = isTRUE(swain_correction), adjust = adjust, P = P,
        lavaan_fits = if (isTRUE(return_lavaan)) fits else NULL,
        call = call, likelihood = "wishart", provenance = provenance)
}
