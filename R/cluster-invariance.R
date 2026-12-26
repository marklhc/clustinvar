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
#'   lavaan fits retained via `return_lavaan = TRUE` when `cluster_equal`
#'   requests metric or scalar models; `cluster`, `model`, and the moment
#'   arguments must then be `NULL`); or `NULL` when supplying the
#'   covariance-moment arguments (leave `cluster` unspecified and supply
#'   `model`).
#' @param cluster Name of the column in `data` identifying cluster membership,
#'   or a vector matching the rows of `data`. The column or vector must be
#'   one-dimensional and atomic (factors are supported). Distinct non-missing
#'   IDs must have distinct, non-empty character keys; whitespace is not trimmed.
#' @param model Lavaan model syntax string. The configural stage fits the model
#'   as supplied; metric and scalar models additionally require a
#'   single-factor CFA. The lavaan model and data restrictions described in
#'   [cluster_fit()] also apply here; in particular, reshape long repeated-measures
#'   data to wide format before fitting an ordinary repeated-measures CFA.
#' @param cluster_equal Character vector selecting the invariance level:
#'   `character(0)` or `"none"` (configural), `"loadings"` (metric), or
#'   `c("loadings", "intercepts")` (scalar). Names follow lavaan's
#'   `group.equal` vocabulary but are interpreted by this package, because
#'   passing them to single-cluster fits cannot impose equality across
#'   clusters. Additional `group.equal` values such as `"residuals"` are not
#'   yet supported and are rejected with an error.
#' @param cluster.equal Legacy alias for `cluster_equal`. Do not
#'   supply both names, even if their values agree.
#' @param cluster_partial Optional loading exceptions for a metric model,
#'   e.g., `"f =~ y4"`. The same exceptions apply to every selected cluster;
#'   see [cluster_metric()] for validation and method support. Nonempty
#'   exceptions are not supported for configural or scalar models. For MLM
#'   Wishart profiles, the scaled test compares configural against partial
#'   metric; robust partial-to-full comparisons and `anova()` are unsupported.
#' @param marker For metric and scalar models, the observed indicator that
#'   normalizes the common loading (and intercept) pattern. `NULL` lets a
#'   metric profile choose an internal marker; scalar models and metric MD
#'   require an explicit marker. See [cluster_metric()].
#' @param method For metric and scalar models, `"profile"` (default) or `"md"`;
#'   see [cluster_metric()].
#' @param clusters Optional character or numeric vector of cluster IDs to
#'   select. With raw data or covariance moments, only selected clusters
#'   are fitted and p-value adjustment uses that cohort. With an existing
#'   `cluster_fit`, selection subsets the stored results without refitting or
#'   recomputing their adjustments. Unknown IDs error, and at least two
#'   selected clusters are required; see [cluster_metric()].
#' @param max_steps For metric and scalar profile models, maximum scoring
#'   updates; see [cluster_scalar()].
#' @param control For metric and scalar profile models, named profile-control
#'   list; see [cluster_metric()]. `retry_markers` applies only to metric profiles.
#' @param return_lavaan Logical. Retain the per-cluster configural lavaan fits
#'   and, for profile fits, the final conditional fits. Metric and scalar
#'   models need the configural fits for estimation. For fresh raw input
#'   with `profile_e20 = TRUE`, `FALSE` keeps those fits only during estimation
#'   and does not return them.
#' @param sample.cov,sample.mean,sample.nobs Covariance-moment input in
#'   lavaan's style; see [cluster_fit()]. A named covariance matrix or list of
#'   matrices per cluster, optional means (required for scalar models), and
#'   `sample.nobs` (required with `sample.cov`): a numeric vector with one
#'   sample size per covariance matrix, aligned by name when named and by
#'   position otherwise.
#' @param sample.cov.rescale Logical passed with lavaan-style moment input;
#'   see [cluster_fit()].
#' @param std.lv Configural identification for fresh raw-data or covariance-moment
#'   input. `TRUE` requests lavaan's fixed-factor scaling separately in each
#'   cluster; `NULL` (default) or `FALSE` uses lavaan's default identification.
#'   Omit this option with stored fits; their identification is reused as is.
#'   This does not change the parameterization of metric or scalar results.
#'   For a metric profile releasing the default first indicator, use
#'   `std.lv = TRUE` with a model that leaves all loadings free.
#' @param swain_correction,adjust Applied to the configural-stage results; for
#'   moment input they are passed to [cluster_fit()]. Swain is on by default
#'   for fresh ordinary-ML fits and off by default for fresh robust fits.
#'   Set `swain_correction = TRUE` to add per-cluster sensitivity diagnostics
#'   for a fresh robust fit. A reused `cluster_fit` table is not replaced or
#'   readjusted: existing Swain columns are preserved even with `FALSE`, and
#'   explicit `TRUE` requires a stored `chisq.scaled.swain` column for robust fits.
#' @param estimator Optional estimator for raw-data configural fits. `NULL`
#'   (ordinary ML) preserves the current behavior. Supported robust aliases are
#'   `"MLM"`, `"MLR"`, `"MLMV"`, and `"MLMVS"`. Robust fitting requires raw
#'   continuous data with listwise handling; covariance-moment input rejects robust
#'   estimators. With a stored `cluster_fit` object, explicit settings are checked
#'   against the selected stored fits and never cause a refit.
#' @param likelihood Optional likelihood for raw-data configural fits. `NULL`
#'   resolves to `"wishart"` for ordinary ML and `"normal"` for robust aliases.
#'   Ordinary `estimator = "ML"` requires `likelihood = "wishart"`.
#'   For metric or scalar models fitted from raw data, robust
#'   `method = "profile"` requires `estimator = "MLM"` and explicit
#'   `likelihood = "wishart"`. Robust `method = "md"` supports the robust
#'   aliases listed under `estimator`.
#' @param small_sample_correction Configural-stage correction: `"swain"`,
#'   `"none"`, `"yuan"` (alias for `"yuan2015"`), `"yuan2015"` (Yuan, Tian, and
#'   Yanagihara, 2015), `"yuan2005"` (legacy Yuan 2005 correction), or
#'   `"yuan2017"` (Yuan, Yang, and Jiang, 2017). If omitted,
#'   the legacy `swain_correction` behavior applies. If both are supplied,
#'   `swain_correction` must be `TRUE` for `"swain"` and `FALSE` otherwise.
#'   For stored input, omission or `"none"` preserves the results as stored;
#'   a Yuan selector requires stored columns and records for that version
#'   without refitting or readjusting. Explicit `"swain"` follows the legacy
#'   `TRUE` behavior. Yuan corrections affect configural fit statistics only.
#' @param fit_measures Optional character vector of additional local lavaan fit
#'   measures for `$configural`, such as `srmr`, `cfi`, or `tli`. The default
#'   columns are kept. Baseline-relative requests also store the required
#'   independence-model statistics. For fresh fits, scaled and robust measures
#'   (such as `rmsea.robust` and `cfi.robust`) require a robust estimator and
#'   raw data; moment input supports ordinary ML only. With
#'   `small_sample_correction = "yuan2017"`, you can also request
#'   `rmsea.scaled.yuan2017`, `rmsea.robust.yuan2017`,
#'   `cfi.scaled.yuan2017`, or `cfi.robust.yuan2017`. Names are matched
#'   case-insensitively, duplicates are ignored, and names that R would rewrite
#'   when creating columns are rejected. Measures omitted by lavaan are
#'   stored as `NA` and noted per cluster; a named `NA` returned by lavaan
#'   does not itself add an omission note. For stored input, any requested
#'   columns must already be present, even if their values are `NA`. No
#'   models are refitted or missing pooling components restored.
#' @param metric_rmsea_swain Logical. Request the experimental Swain-adjusted
#'   absolute robust metric RMSEA for a verified MLM Wishart metric profile.
#'   Default `FALSE`; independent of the configural `swain_correction` setting.
#'   See [cluster_metric()] for eligibility and the point estimate's limits.
#' @param scalar_rmsea_swain Logical. Request the experimental Swain
#'   sensitivity estimate of absolute robust scalar RMSEA for a verified
#'   MLM Wishart scalar profile. Default `FALSE`, independent of
#'   `swain_correction` and `metric_rmsea_swain`. See [cluster_scalar()] for
#'   eligibility and the limits of this extrapolation to mean restrictions.
#' @inheritParams cluster_metric
#' @param ... Reserved; additional arguments are not accepted. Use
#'   `cluster_equal`, not lavaan's `group.equal`, to select the invariance level.
#'
#' @details
#' Raw-data input fits the model separately within each cluster (Wishart
#' likelihood and ordinary ML by default, expected information) with a mean
#' structure so the same fits support metric and scalar models; no pooled
#' reference model is estimated, and at least two clusters are required in every
#' input mode.
#' Covariance-moment input uses the [cluster_fit()] moment interface: supply
#' `sample.cov` (unbiased covariance matrices), optionally `sample.mean`, and
#' the required `sample.nobs`, with one entry per cluster. Means are required
#' for scalar models. A previously returned `configural` result from
#' [cluster_invariance()] (or a compatible configural [cluster_fit()] object)
#' may be passed as `data` to avoid refitting the configural stage.
#'
#' For robust estimators (`estimator` in `"MLM"`, `"MLR"`, `"MLMV"`,
#' `"MLMVS"`), the configural result stores lavaan's raw and corrected
#' statistics and an exploratory `configural_test`: the sum of the independent
#' per-cluster corrected statistics and their reported degrees of freedom,
#' evaluated against a chi-square reference distribution. This is not a joint
#' multigroup test and not a substitute for the pooled statistics in
#' [pool_cluster_chisq()]. It is reported only when all selected cluster IDs are
#' unique and non-missing, every configural fit is admissible, and each fit has
#' verified continuous, listwise robust-ML provenance. Invalid or unsupported
#' clusters make the omnibus unavailable; they are not silently dropped.
#' MLM/Satorra-Bentler and MLR/Yuan-Bentler-Mplus are mean-matched only;
#' chi-square tails can be miscalibrated even asymptotically. MLMV scaled/shifted
#' and MLMVS fractional-df tests are first-two-moment approximations under the
#' supported lavaan convention, not calibrated p-values. Shifts and fractional
#' degrees of freedom are preserved. An all-saturated cohort has status
#' `"not_testable"`, statistic and df zero, and `NA` p-value. Missing structural
#' provenance in legacy no-fit objects makes this inference unavailable; MLMV
#' additionally requires verifiable corrected-statistic and shift metadata or a
#' retained fit. Raw/scaled columns alone without the shift are insufficient.
#' Fresh raw MLMVS fits also store the unrounded test components
#' used by [pool_cluster_chisq()] with `pooling = "satterthwaite"`, even when
#' `return_lavaan = FALSE`. That separate procedure requires verified complete
#' input for all selected clusters, not just a listwise fit.
#'
#' Local Swain diagnostics in `$configural` use the same calculation as
#' [cluster_fit()]. They require a verified covariance-only test: with a mean
#' structure, all observed means must vary freely at fixed covariance. The raw
#' and scaled statistics each use their own reported df; `c.swain` records the
#' active family's factor. For MLMV the factor multiplies the already shifted
#' statistic; for MLMVS it uses the fractional reference df. These are
#' unvalidated heuristic extensions, not calibrated robust p-values. Unavailable
#' corrections leave base statistics and admissibility unchanged. Adjustment
#' (BH by default) is applied separately to each p-value column, including
#' the `.swain` columns.
#'
#' Swain does not change `configural_test`, the MD statistic, profile LR tests,
#' or `anova()`. If you separately pass `$configural` to [pool_cluster_chisq()]
#' or [filter_clusters()] with fit thresholds, their usual column-selection
#' rules apply. Use `use_swain = FALSE` to pool the base statistics where
#' eligible; legacy scaled pooling still excludes MLMV and MLMVS.
#'
#' `"yuan"` and `"yuan2015"` add the `.yuan2015` correction family to
#' `$configural`, including RMSEA. Otherwise eligible structurally inadmissible
#' fits receive these diagnostics with an extrapolation note: the calibration
#' study excluded such fits. This does not waive the admissibility requirement
#' for the metric or scalar comparison. Scaled corrections are heuristic and
#' leave the robust omnibus unchanged.
#' `"yuan2005"` adds the legacy `.yuan2005` columns, including `rmsea.yuan2005`.
#' Fresh fits use the corresponding [cluster_fit()] eligibility rules for
#' ordinary listwise Wishart ML or covariance moments. Ineligible rows keep
#' their base statistics and admissibility. Both corrections require ordinary
#' ML for moment inputs; fresh robust raw-data fits can select Yuan 2015 but
#' not Yuan 2005. Reusing stored correction diagnostics does not enable fresh
#' FIML fitting.
#'
#' These corrections affect only `$configural`. To pool corrected fit, pass
#' `fit$configural` to [pool_cluster_chisq()] with `use_swain = FALSE` and
#' `chisq_col = "chisq.yuan2015"` (or `"chisq.scaled.yuan2015"` where supported)
#' or, for Yuan 2005, `"chisq.yuan2005"`.
#'
#' `"yuan2017"` adds the local `e20` Satorra–Bentler correction to `$configural`.
#' For fresh fits, explicitly specify `estimator = "MLM"` and
#' `likelihood = "wishart"`. The same eligibility rules and columns as in
#' [cluster_fit()] apply, including the optional local RMSEA and CFI
#' sensitivity indices requested through `fit_measures`.
#' The configural omnibus uses the base statistics;
#' the correction does not enter metric or scalar tests.
#'
#' For pooled fit indices, first request the necessary local measures here,
#' then pass `$configural` to [filter_clusters()] to select the clusters to
#' include. Pass the filtered result to [pool_cluster_chisq()] and specify
#' the pooled indices with `fit_indices`. For example, request `srmr` locally
#' for pooled `srmr.rms`. The stored measures and their components can be used
#' for pooling even with `return_lavaan = FALSE`.
#'
#' Inference assumes independent clusters, regular locally identified models
#' with interior parameters, and common observed units and origins. Retained
#' `std.ov = TRUE` is unsupported: cluster-specific standardization/centering
#' can alter loading ratios and intercept contrasts. Robust inference requires
#' effective ML, continuous outcomes, unweighted single-group
#' single-level fits without inequalities or parameter bounds. A successful
#' `post.check` is not proof of regular identification or interiority. Listwise
#' inference targets the complete-case population; missingness and selection of
#' clusters (especially by fit) can change the target and invalidate nominal
#' reference probabilities. It is not an automatic full-population inference.
#' Metric and scalar models support robust estimators with `method = "md"`.
#' For metric and scalar models, `method = "profile"` also supports continuous,
#' listwise, unweighted MLM with Wishart likelihood. It uses the same
#' model-based profile optimizer as ordinary ML and, when verified, adds a
#' joint Satorra-Bentler (2001) difference test against configural under
#' `result$profile$likelihood_ratio_scaled`. Both profiles compute the
#' joint traces from the retained cases and distributed fits, without a
#' multigroup refit. Scalar profiles also compare against an internally
#' fitted distributed metric endpoint in
#' `result$profile$likelihood_ratio_scaled_vs_metric`. If robust scalar MD
#' covariance is unavailable, the scalar MLM profile can use a covariance-free
#' start without reporting an MD test. The MLM profile method
#' provides absolute robust RMSEA and robust RMSEA-D point estimates in
#' `result$profile$fit_indices`. These results are distinct from the
#' exploratory `configural_test`; `swain_correction` does not affect the
#' joint test, the fit indices, or the unscaled profile LR. See
#' [cluster_metric()] and [cluster_scalar()] for eligibility and
#' unavailable-test diagnostics.
#' With `metric_rmsea_swain = TRUE` for metric profiles or
#' `scalar_rmsea_swain = TRUE` for scalar profiles, the separate experimental
#' estimate and its availability are reported in `result$profile$fit_indices$swain`.
#' For metric or scalar `method = "profile"`, request `cfi_robust = TRUE`
#' for robust absolute CFI or `cfi_robust_swain = TRUE` for both ordinary and
#' experimental Swain CFI. The results and availability diagnostics are in
#' `result$profile$fit_indices$cfi` and `result$profile$fit_indices$cfi_swain`,
#' respectively. Both use the same analytic independence baseline on the
#' selected complete cases. These requests do not enable either RMSEA
#' sensitivity estimate or the configural Swain correction.
#' `profile_e20 = TRUE` adds same-cohort endpoint and nominal comparison
#' diagnostics to `result$profile$fit_indices$e20` and
#' `result$profile$e20_comparisons`, respectively. For a metric or scalar
#' profile, the `e20` entry also gives absolute `rmsea_robust` and, when
#' `cfi_robust = TRUE` is forwarded, absolute `cfi_robust` when available.
#' These descriptive indices have separate `e20$rmsea` and optional `e20$cfi`
#' availability diagnostics; a baseline failure affects only CFI.
#' See [cluster_metric()] and [cluster_scalar()]; scalar e20 indices remain
#' experimental for mean restrictions. The `small_sample_correction = "yuan2017"` setting
#' controls the configural stage only and is not required for these diagnostics.
#'
#' Robust MD uses the complete delta-method covariance from
#' lavaan's robust parameter covariance and reports an asymptotic Wald-type
#' equality test. It does not apply configural scaling factors, shifts, Swain, or
#' multiple-testing corrections to Q.
#' Robust MD accepts listwise fits or eligible retained normal-likelihood MLR
#' FIML fits (see [cluster_metric()] for settings). Supply the latter as
#' `cluster_fit` input; the raw-data interface still uses listwise handling.
#' For retained FIML fits, `configural_test` remains unavailable separately
#' from the metric or scalar Wald result.
#'
#' Metric and scalar estimation uses the distributed estimators documented in
#' [cluster_metric()] and [cluster_scalar()]: MD combines cluster estimates
#' with their delta-method covariances (Wald-type equality test), and profile
#' refits each cluster conditionally at common coordinates. Each profile's
#' stored LR test compares it with the configural model. Use
#' [anova.cluster_invariance()] to compare nested models, including metric
#' versus scalar.
#'
#' @return A list of class `cluster_invariance` with elements `call` (the
#'   matched call), `level` (the requested model: `"configural"`, `"metric"`,
#'   or `"scalar"`), `method`, `configural` (the configural [cluster_fit()]
#'   object), `configural_test` (the exploratory robust configural test or
#'   its unavailability diagnostics; `NULL` for ordinary ML), and `result`
#'   (a `cluster_metric` or `cluster_scalar` object, or `NULL` for configural
#'   models). Print methods summarize both stages; `summary()` returns the
#'   object unchanged.
#'
#' @examples
#' \dontrun{
#' cfg <- cluster_invariance(dat, cluster = "country", model = model)
#' metric <- cluster_invariance(cfg$configural,
#'   cluster_equal = "loadings", marker = "item1")
#' scalar <- cluster_invariance(dat, cluster = "country", model = model,
#'   cluster_equal = c("loadings", "intercepts"), marker = "item1")
#' anova(metric, scalar)
#' anova(cfg, metric, scalar)
#' # Covariance-moment input
#' moment_fit <- cluster_invariance(model = model,
#'   sample.cov = covariances, sample.mean = means, sample.nobs = sizes,
#'   cluster_equal = "loadings", marker = "item1")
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
                               swain_correction = TRUE, adjust = "BH", ...,
                               estimator = NULL, likelihood = NULL,
                               small_sample_correction = "swain",
                               metric_rmsea_swain = FALSE, scalar_rmsea_swain = FALSE,
                               cfi_robust = FALSE, cfi_robust_swain = FALSE,
                               fit_measures = NULL, profile_e20 = FALSE,
                               cluster_partial = NULL, cluster_equal = "none",
                               std.lv = NULL) {
    call <- match.call(expand.dots = FALSE)
    legacy_equal <- !missing(cluster.equal)
    if (legacy_equal && !missing(cluster_equal)) {
        stop("Supply only `cluster_equal` or its legacy alias `cluster.equal`, not both.",
             call. = FALSE)
    }
    if (legacy_equal) cluster_equal <- cluster.equal
    equal_arg <- if (legacy_equal) "`cluster.equal`" else "`cluster_equal`"
    cluster_partial <- .normalize_cluster_partial(cluster_partial)
    .reject_invariance_wrapper(data, "`data`", require_fits = FALSE)
    dots <- call[["..."]]
    if (length(dots)) {
        labels <- names(dots) %||% rep("", length(dots))
        unnamed <- which(!nzchar(labels))
        quoted <- nzchar(labels)
        group_equal <- any(.lavaan_arg_key(labels) == "group.equal")
        labels[quoted] <- paste0("`", labels[quoted], "`")
        labels[unnamed] <- paste0("unnamed `...` argument ", unnamed)
        stop("Unknown arguments: ", paste(labels, collapse = ", "),
             ".", if (group_equal) " Use `cluster_equal` instead of `group.equal`.",
             call. = FALSE)
    }
    method <- match.arg(method)
    estimator_supplied <- !missing(estimator)
    likelihood_supplied <- !missing(likelihood)
    .reject_fiml_sb_inference(data)
    .validate_logical_flag(return_lavaan, "return_lavaan")
    if (!is.null(std.lv)) {
        .validate_logical_flag(std.lv, "std.lv")
        if (inherits(data, "cluster_fit")) {
            stop("Omit `std.lv` with stored configural fits; their identification is reused.",
                 call. = FALSE)
        }
    }
    legacy_supplied <- !missing(swain_correction)
    selector_supplied <- !missing(small_sample_correction)
    correction <- .resolve_small_sample_correction(small_sample_correction,
        swain_correction, legacy_supplied, selector_supplied)
    swain_requested <- (legacy_supplied || selector_supplied) && correction == "swain"
    yuan2005_requested <- correction == "yuan2005"
    yuan2015_requested <- correction == "yuan2015"
    yuan2017_requested <- correction == "yuan2017"
    if (is.character(fit_measures) && "srmr.rms" %in% tolower(fit_measures)) {
        stop("`srmr.rms` is a pooled index. Request `srmr` in `fit_measures` ",
             "and `fit_indices = \"srmr.rms\"` in `pool_cluster_chisq()`.", call. = FALSE)
    }
    fit_request <- .prepare_fit_measure_request(fit_measures, yuan2017_requested = yuan2017_requested)
    yuan2017_indices <- fit_request$yuan2017_indices %||% character()
    local_measures <- fit_request$measures %||% character()
    # Result assembly uses data.frame name repair. Do not allow a request to
    # acquire a different name there (e.g., "chisq-swain" -> "chisq.swain").
    malformed <- local_measures[make.names(local_measures) != local_measures]
    if (length(malformed)) {
        stop("Invalid `fit_measures` names (would be changed when creating result columns): ",
             paste(shQuote(malformed), collapse = ", "), ".", call. = FALSE)
    }
    unsupported <- setdiff(tolower(fit_measures %||% character()),
                           c(local_measures, yuan2017_indices))
    unsupported <- c(unsupported, grep(
        "\\.sb\\.fiml(\\.|$)|\\.(adj|multigroup)$|^yuan(2005|2015|2017)_info$",
        local_measures, value = TRUE))
    if (length(unsupported)) {
        stop("`fit_measures` in `cluster_invariance()` accepts local lavaan measures ",
             "and the supported Yuan 2017 fit indices. Unsupported measure(s): ",
             paste(unsupported, collapse = ", "), ".", call. = FALSE)
    }
    .validate_logical_flag(sample.cov.rescale, "sample.cov.rescale")
    for (arg in c("metric_rmsea_swain", "scalar_rmsea_swain")) {
        .validate_logical_flag(get(arg, inherits = FALSE), arg)
    }
    .validate_adjust(adjust)

    # Resolve the invariance level after handling the exact legacy alias.
    if (is.null(cluster_equal)) cluster_equal <- "none"
    if (!is.character(cluster_equal) || anyNA(cluster_equal)) {
        stop(equal_arg, " must be a character vector without missing values.", call. = FALSE)
    }
    if (length(cluster_equal) == 1L && cluster_equal == "none") cluster_equal <- character()
    if (!length(cluster_equal)) {
        level <- "configural"
    } else if (length(cluster_equal) == 1L && identical(cluster_equal, "loadings")) {
        level <- "metric"
    } else if (length(cluster_equal) == 2L && identical(sort(cluster_equal),
            c("intercepts", "loadings"))) {
        level <- "scalar"
    } else {
        stop(equal_arg, " must be \"none\"/character(0) (configural), \"loadings\" (metric), or c(\"loadings\", \"intercepts\") (scalar).", call. = FALSE)
    }
    if (length(cluster_partial) && level != "metric") {
        stop('`cluster_partial` requires `cluster_equal = "loadings"`; ',
             "partial scalar models are unsupported.", call. = FALSE)
    }

    if (metric_rmsea_swain && (level != "metric" || method != "profile")) {
        stop("`metric_rmsea_swain = TRUE` requires a metric model with `method = \"profile\"`.",
             call. = FALSE)
    }
    if (scalar_rmsea_swain && (level != "scalar" || method != "profile")) {
        stop("`scalar_rmsea_swain = TRUE` requires a scalar model with `method = \"profile\"`.",
             call. = FALSE)
    }
    .profile_validate_cfi(cfi_robust, cfi_robust_swain, method, level)
    .profile_validate_e20(profile_e20, method, level)
    auto_metric <- level == "metric" && method == "profile" && is.null(marker)
    if (level != "configural" && !auto_metric &&
        (!is.character(marker) || length(marker) != 1L || is.na(marker) || !nzchar(marker))) {
        stop("Supply an observed-indicator `marker` for scalar models and metric MD; ",
             "metric profiles also accept `marker = NULL`.", call. = FALSE)
    }
    transient_configural <- profile_e20 && !inherits(data, "cluster_fit") &&
        is.null(sample.cov) && !return_lavaan
    if (level != "configural" && !inherits(data, "cluster_fit") && !return_lavaan &&
        !transient_configural) {
        stop("Configural fits must be retained for metric and scalar models: use `return_lavaan = TRUE`.", call. = FALSE)
    }

    configural <- if (inherits(data, "cluster_fit")) {
        if (!is.null(cluster) || !is.null(model) || !is.null(sample.cov) ||
            !is.null(sample.mean) || !is.null(sample.nobs)) {
            stop("When `data` is a cluster_fit object, moment and raw-data inputs must be NULL.", call. = FALSE)
        }
        if (!identical(attr(data, "constraint"), "none")) {
            stop("`data` must contain independent configural fits (`constraint = \"none\"`).", call. = FALSE)
        }
        if (level != "configural" && is.null(attr(data, "lavaan_fits", exact = TRUE))) {
            stop("Configural fits must be retained for metric and scalar models: refit with `return_lavaan = TRUE`.", call. = FALSE)
        }
        selected <- .select_cluster_rows(data, clusters)
        .check_invariance_cluster_count(nrow(selected), clusters)
        missing_measures <- setdiff(local_measures, names(selected))
        if (length(missing_measures)) {
            stop("Stored configural fits do not contain the requested fit measures: ",
                 paste(missing_measures, collapse = ", "),
                 ". Refit with these measures in `fit_measures`.", call. = FALSE)
        }
        selected
    } else if (!is.null(sample.cov)) {
        if (!is.null(data) || !is.null(cluster)) {
            stop("Supply either `data`/`cluster`/`model` or moment arguments, not both.", call. = FALSE)
        }
        if (is.null(model)) {
            stop("`model` is required with moment input.", call. = FALSE)
        }
        if (yuan2017_requested) .reject_yuan2017_moments()
        .resolve_invariance_estimator(
            estimator = estimator, likelihood = likelihood, moments = TRUE
        )
        .check_invariance_ml_measures(local_measures, moments = TRUE)
        moments <- .align_cluster_moments(sample.cov, sample.mean, sample.nobs)
        moments <- moments[.cluster_selection(names(moments), clusters)]
        .check_invariance_cluster_count(length(moments), clusters)
        if (level == "scalar" &&
            !all(vapply(moments, function(z) !is.null(z$mean), logical(1)))) {
            stop("`sample.mean` is required for every selected cluster in scalar models with moment input.", call. = FALSE)
        }
        .cluster_fit_moments(moments, model = model,
            fit_measures = if (length(local_measures))
                unique(c(.default_fit_measures(FALSE), local_measures)),
            sample.cov.rescale = sample.cov.rescale, swain_correction = correction == "swain",
            adjust = adjust, return_lavaan = return_lavaan, call = call, std.lv = isTRUE(std.lv),
             yuan2005_requested = yuan2005_requested, yuan2015_requested = yuan2015_requested)
    } else if (is.null(data)) {
        stop("Supply `data` with `cluster` and `model`, moment arguments (`sample.cov`, `sample.mean`, `sample.nobs`), or a configural cluster_fit object.", call. = FALSE)
    } else {
        if (!is.null(sample.mean) || !is.null(sample.nobs)) {
            stop("Supply either `data`/`cluster`/`model` or moment arguments, not both.", call. = FALSE)
        }
        resolved <- .resolve_invariance_estimator(
            estimator = estimator, likelihood = likelihood, moments = FALSE
        )
        if (!resolved$robust) .check_invariance_ml_measures(local_measures)
        if (resolved$robust && yuan2005_requested) {
            stop('`small_sample_correction = "', correction, '"` requires ordinary ML; ',
                 "scaled lavaan tests are not supported.", call. = FALSE)
        }
        mlm_wishart <- identical(resolved$estimator, "MLM") &&
            identical(resolved$likelihood, "wishart")
        if (yuan2017_requested && !mlm_wishart) {
            stop('`small_sample_correction = "yuan2017"` requires `estimator = "MLM"` ',
                 'and `likelihood = "wishart"`.', call. = FALSE)
        }
        if (resolved$robust && level != "configural" && method == "profile" &&
            !mlm_wishart) {
            stop(
                "Robust estimators are supported only with `method = \"md\"`; ",
                "the only robust profiles supported use MLM with Wishart likelihood.",
                call. = FALSE
            )
        }
        .cluster_invariance_configural(data = data, cluster = cluster,
            model = model, clusters = clusters, return_lavaan = return_lavaan || transient_configural,
            swain_correction = if (resolved$robust) swain_requested else correction == "swain",
            resolved = resolved, std.lv = isTRUE(std.lv),
            adjust = adjust, call = call, yuan2005_requested = yuan2005_requested,
            yuan2015_requested = yuan2015_requested, yuan2017_requested = yuan2017_requested,
            yuan2017_indices = yuan2017_indices, local_measures = local_measures)
    }

    if (inherits(data, "cluster_fit") && (estimator_supplied || likelihood_supplied)) {
        .check_invariance_reuse_settings(
            configural,
            estimator = if (estimator_supplied) estimator else NULL,
            likelihood = if (likelihood_supplied) likelihood else NULL
        )
    }
    if (inherits(data, "cluster_fit") && swain_requested &&
        isTRUE(attr(configural, "is_scaled")) &&
        !"chisq.scaled.swain" %in% names(configural)) {
        stop(
            "Stored robust configural fits do not contain `chisq.scaled.swain`. ",
            "Omit the correction settings to reuse them as stored, or regenerate the ",
            "configural input with `swain_correction = TRUE`.",
            call. = FALSE
        )
    }
    if (inherits(data, "cluster_fit") && yuan2005_requested) {
        .check_invariance_reuse_yuan2005(configural)
    }
    if (inherits(data, "cluster_fit") && yuan2015_requested) {
        .check_invariance_reuse_yuan2015(configural)
    }
    if (inherits(data, "cluster_fit") && yuan2017_requested) {
        .check_invariance_reuse_yuan2017(configural, yuan2017_indices)
    }

    configural_test <- .configural_omnibus(configural)

    if (level == "configural") {
        result <- list(call = call, level = level, method = method,
            configural = configural, result = NULL,
            configural_test = configural_test)
        class(result) <- "cluster_invariance"
        return(result)
    }

    result <- if (level == "metric") {
        cluster_metric(configural, marker = marker, method = method,
            max_steps = max_steps, control = control,
            return_lavaan = return_lavaan && method == "profile",
            metric_rmsea_swain = metric_rmsea_swain,
            cfi_robust = cfi_robust, cfi_robust_swain = cfi_robust_swain, profile_e20 = profile_e20,
            cluster_partial = cluster_partial)
    } else {
        cluster_scalar(configural, marker = marker, method = method,
            max_steps = max_steps, control = control,
            return_lavaan = return_lavaan && method == "profile",
            scalar_rmsea_swain = scalar_rmsea_swain,
            cfi_robust = cfi_robust, cfi_robust_swain = cfi_robust_swain, profile_e20 = profile_e20)
    }
    if (transient_configural) attr(configural, "lavaan_fits") <- NULL
    out <- list(call = call, level = level, method = method,
        configural = configural, result = result,
        configural_test = configural_test)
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
    level <- if (length(x$result[["cluster_partial"]])) "partial metric" else x$level
    cat("<cluster_invariance>", level, "model")
    if (x$level != "configural") cat(";", x$method, "method")
    cat("; ", nrow(x$configural), "clusters\n", sep = "")
    print(x$configural)
    if (!is.null(x$configural_test)) {
        ct <- x$configural_test
        cat("Exploratory configural robust sum:", ct$test_family, "\n")
        if (identical(ct$status, "ok")) {
            cat("  Sum of independent corrected tests: chisq =",
                format(ct$statistic), "on", format(ct$df), "df; approximate reference p =",
                format.pval(ct$p_value), "\n")
            cat("  Family-specific moment approximation; not a calibrated p-value.\n")
        } else {
            cat(" ", ct$status, ":", ct$reason, "\n")
        }
    }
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

#' Compare nested cluster invariance models
#'
#' @param object The least restricted [cluster_invariance()] result.
#' @param ... One or two more `cluster_invariance` results, in order of
#'   increasing restriction: configural, partial metric, full metric, scalar.
#'   Levels may be skipped. Two metric models must have strictly nested sets
#'   of shared loadings; comparisons involving partial metric require the
#'   same normalization marker at constrained endpoints.
#'
#' @details All endpoints must have retained, admissible ordinary ML
#'   Wishart configural fits for the same cluster IDs, supported single-factor
#'   model and mean structure. Within each cluster, the modeled values of the
#'   retained complete cases must match for raw inputs, or the effective
#'   covariance, means (if used) and sample size must match for moment inputs.
#'   Raw and moment inputs cannot be mixed. Cluster and observation order do
#'   not matter. Constrained endpoints must be regular, admissible,
#'   score-converged `method = "profile"` fits with verified LR tests. Their
#'   final common and nuisance score decrements must satisfy the default
#'   profile tolerances, even if looser controls were used for fitting.
#'   MD, robust ML, and unrestricted sensitivity profiles are not supported.
#'   Conditional fits need not be retained for
#'   profiles that recorded final-fit interiority. Different normalization
#'   markers are allowed for full metric/scalar fits if both loading patterns can be expressed
#'   stably using either marker.
#'
#'   The test subtracts consecutive unrounded global discrepancies and
#'   degrees of freedom, counting common parameters just once. In particular,
#'   metric versus scalar tests the additional intercept restrictions, not
#'   the scalar model against the configural model. It does not compare
#'   conditional lavaan fits as joint models or use Swain or Yuan corrections or
#'   adjusted p-values. The chi-square reference is asymptotic and assumes
#'   independent clusters and regular, locally identified interior solutions.
#'
#' @return An `anova` data frame with one row per model, global `Df` and
#'   `Chisq`, and the sequential `Chisq diff`, `Df diff`, and `Pr(>Chisq)`.
#'   Difference columns are `NA` for the first model.
#' @exportS3Method stats::anova
anova.cluster_invariance <- function(object, ...) {
    models <- c(list(object), list(...))
    if (length(models) < 2L || length(models) > 3L ||
        !all(vapply(models, inherits, logical(1), "cluster_invariance"))) {
        stop("Supply two or three `cluster_invariance` results.", call. = FALSE)
    }
    levels <- vapply(models, function(x) x$level %||% "", character(1))
    ranks <- match(levels, c("configural", "metric", "scalar"))
    if (anyNA(ranks) || any(diff(ranks) < 0L) ||
        anyDuplicated(levels[levels != "metric"])) {
        stop("Supply nested models in increasing restriction: configural, partial metric, metric, scalar.",
             call. = FALSE)
    }
    ids <- lapply(models, function(x) .pool_cluster_ids(x$configural))
    if (any(vapply(ids, function(z) {
        length(z) < 2L || anyNA(z) || any(!nzchar(trimws(z))) || anyDuplicated(z) > 0L
    }, logical(1))) || !all(vapply(ids, setequal, logical(1), ids[[1L]]))) {
        stop("Models must have the same cohort of unique cluster IDs.", call. = FALSE)
    }
    ids <- ids[[1L]]
    # A configural fit has no profile marker: use the next model's marker to
    # validate its supported base model without needing an MD covariance.
    endpoints <- lapply(seq_along(models), function(i) {
        marker <- if (levels[i] == "configural") models[[i + 1L]]$result$marker else
            models[[i]]$result$marker
        .invariance_anova_endpoint(models[[i]], ids, marker)
    })
    labels <- vapply(models, function(x) {
        exceptions <- x$result[["cluster_partial"]]
        if (!length(exceptions)) return(x$level)
        paste0("partial metric (", paste(sort(exceptions), collapse = ", "), ")")
    }, character(1))
    tab <- data.frame(
        Df = vapply(endpoints, `[[`, numeric(1), "df"),
        Chisq = vapply(endpoints, `[[`, numeric(1), "chisq"),
        "Chisq diff" = NA_real_, "Df diff" = NA_real_, "Pr(>Chisq)" = NA_real_,
        check.names = FALSE, row.names = make.unique(labels)
    )
    for (i in seq.int(2L, length(models))) {
        less <- endpoints[[i - 1L]]
        more <- endpoints[[i]]
        .invariance_anova_compatible(less, more, ids)
        df <- more$df - less$df
        if (df <= 0) stop("Nested models must have increasing degrees of freedom.", call. = FALSE)
        checked <- .profile_lr_test(more$chisq, less$chisq, df, less$error_scale)
        if (is.null(checked$test)) stop(checked$note, call. = FALSE)
        tab[i, 3:5] <- checked$test[c("statistic", "df", "p_value")]
    }
    structure(tab, class = c("anova", "data.frame"),
              heading = "Cluster invariance likelihood-ratio tests (ML Wishart)\n")
}

.invariance_anova_endpoint <- function(x, ids, marker) {
    marker <- unname(marker)
    cfg <- x$configural
    r <- x$result
    p <- r$profile
    lr <- p[["likelihood_ratio"]]
    fail_profile <- function() {
        stop("The ", x$level, " endpoint requires a regular, admissible, ",
             "score-converged ML Wishart profile with a verified likelihood-ratio test.",
             call. = FALSE)
    }
    constrained <- x$level != "configural"
    if (constrained && (!identical(x$method, "profile") ||
        !inherits(r, paste0("cluster_", x$level)) || !identical(r$method, "profile"))) {
        stop("Constrained endpoints require `method = \"profile\"`; MD is not supported.",
             call. = FALSE)
    }
    if (constrained && (!identical(p$status, "score_converged") ||
        !isTRUE(p$admissible) || is.null(lr) ||
        (x$level == "metric" && !identical(p$admissibility, "require")) ||
        !setequal(r$cluster, ids))) fail_profile()
    if (constrained) {
        tolerances <- .metric_control(list())
        if (!isTRUE(p$score_decrement >= 0 && p$score_decrement <= tolerances$score_tolerance &&
            p$max_nuisance_decrement >= 0 &&
            p$max_nuisance_decrement <= tolerances$nuisance_tolerance)) {
            stop("The ", x$level, " endpoint does not satisfy the default profile ",
                 "score and nuisance tolerances required for ANOVA.", call. = FALSE)
        }
    }

    if (!inherits(cfg, "cluster_fit") || !identical(attr(cfg, "constraint"), "none") ||
        !is.null(x$configural_test) || isTRUE(attr(cfg, "is_scaled"))) {
        stop("ANOVA requires independent ordinary ML Wishart configural fits.", call. = FALSE)
    }
    fits <- .stored_cluster_lavaan_fits(cfg)
    if (!all(ids %in% names(fits))) {
        stop("ANOVA needs retained configural lavaan fits for every cluster; ",
             "use `return_lavaan = TRUE` for the configural stage.", call. = FALSE)
    }
    if (!is.character(marker) || length(marker) != 1L || is.na(marker) ||
        !all(vapply(fits[ids], function(fit) {
            inherits(fit, "lavaan") && marker %in% lavaan::lavNames(fit, "ov")
        }, logical(1)))) {
        stop("The endpoints do not have compatible indicators and marker.", call. = FALSE)
    }
    exceptions <- .normalize_cluster_partial(r[["cluster_partial"]])
    if (length(exceptions) && !identical(x$level, "metric")) fail_profile()
    summaries <- .metric_collect(cfg, marker, profile = TRUE,
                                 cluster_partial = exceptions)$summaries[ids]
    dfs <- vapply(ids, function(id) {
        fit <- fits[[id]]
        z <- summaries[[id]]
        npar <- length(lavaan::coef(fit))
        st <- lavaan::lavInspect(fit, "test")[["standard"]]
        nvar <- length(z$indicators)
        expected_df <- nvar * (nvar + 1) / 2 + nvar * z$mean_structure - npar
        if (!isTRUE(st$df == expected_df) || !.profile_fit_interior(fit) ||
            !.invariance_anova_information(lavaan::lavInspect(fit, "information.expected"),
                                          npar)) {
            stop("Cannot verify a regular, interior configural endpoint for cluster '",
                 id, "'.", call. = FALSE)
        }
        expected_df
    }, numeric(1))
    baseline <- sum(vapply(summaries, `[[`, numeric(1), "configural_chisq"))
    error_scale <- sum(vapply(summaries, function(z) z$moments$n - 1, numeric(1)))
    endpoint <- list(chisq = baseline, df = sum(dfs), summaries = summaries,
                     fits = fits[ids], error_scale = error_scale)
    if (!constrained) return(endpoint)

    interior <- p[["interior"]]
    if (is.null(interior)) {
        # Older profiles are verifiable if they retained their conditional fits.
        interior <- all(ids %in% names(r$lavaan_fits)) &&
            all(vapply(r$lavaan_fits[ids], .profile_fit_interior, logical(1)))
    }
    local <- summaries[[1L]]$partial_items %||% character()
    shared_items <- setdiff(r$indicators, c(marker, local))
    ncommon <- length(shared_items)
    if (x$level == "scalar") ncommon <- 2L * ncommon
    pattern <- r$common$final
    if (!isTRUE(interior) || !identical(unname(r$indicators[1L]), marker) ||
        !setequal(r$indicators, summaries[[1L]]$indicators) ||
        length(pattern) != ncommon ||
        (length(local) && !identical(names(pattern), shared_items)) ||
        any(!is.finite(pattern)) ||
        !.invariance_anova_information(p$expected_profile_information, ncommon) ||
        !isTRUE(lr$df == ncommon * (length(ids) - 1L)) ||
        !isTRUE(all.equal(p$configural_chisq, baseline, tolerance = 1e-12)) ||
        !isTRUE(is.finite(p$final_chisq))) fail_profile()
    checked <- .profile_lr_test(p$final_chisq, baseline, lr$df, error_scale)
    if (is.null(checked$test) ||
        !isTRUE(all.equal(checked$test$statistic, lr$statistic, tolerance = 1e-12))) {
        fail_profile()
    }
    original <- r$diagnostics$loading_summaries
    if (!all(vapply(ids, function(id) {
        .invariance_anova_spec(summaries[[id]], original[[id]])
    }, logical(1)))) fail_profile()

    endpoint$chisq <- p$final_chisq
    # Both profile optimizers already verify this difference against the
    # conditional free counts plus the common parameters, counted once.
    endpoint$df <- endpoint$df + lr$df
    endpoint$marker <- marker
    endpoint$loading <- stats::setNames(c(1, pattern[seq_along(shared_items)]),
                                        c(marker, shared_items))
    endpoint$local <- local
    endpoint$level <- x$level
    endpoint
}

.invariance_anova_information <- function(mat, npar) {
    is.matrix(mat) && npar > 0L && all(dim(mat) == npar) &&
        all(is.finite(mat)) && !inherits(try(chol(mat), silent = TRUE), "try-error")
}

.invariance_anova_spec <- function(a, b) {
    if (is.null(b) || !identical(a$factor, b$factor) ||
        !setequal(a$indicators, b$indicators) ||
        !identical(a$residual_pairs, b$residual_pairs) ||
        !identical(a$mean_structure, b$mean_structure)) return(FALSE)
    vars <- a$indicators
    same_moments <- isTRUE(a$moments$n == b$moments$n) &&
        isTRUE(all.equal(a$moments$covariance,
            b$moments$covariance[vars, vars, drop = FALSE], tolerance = 1e-12)) &&
        isTRUE(all.equal(a$moments$mean, b$moments$mean[vars], tolerance = 1e-12))
    if (!same_moments) return(FALSE)
    # Check the unrounded configural endpoints as well as inputs, to catch
    # separate configural fits that landed at different objective values.
    lo <- min(a$configural_chisq, b$configural_chisq)
    hi <- max(a$configural_chisq, b$configural_chisq)
    !is.null(.profile_lr_test(lo, hi, 1, a$moments$n - 1)$test)
}

.invariance_anova_compatible <- function(less, more, ids) {
    for (id in ids) {
        a <- less$summaries[[id]]
        b <- more$summaries[[id]]
        fit_a <- less$fits[[id]]
        fit_b <- more$fits[[id]]
        type <- fit_a@Data@data.type
        if (!.invariance_anova_spec(a, b) || !type %in% c("full", "moment") ||
            !identical(type, fit_b@Data@data.type)) {
            stop("Incompatible configural baselines for cluster '", id,
                 "': model, mean structure, or data/sample moments differ.", call. = FALSE)
        }
        if (type == "full" && !identical(fit_a, fit_b)) {
            vars <- a$indicators
            values <- function(fit) {
                m <- lavaan::lavInspect(fit, "data")[, vars, drop = FALSE]
                if (nrow(m) != a$moments$n || any(!is.finite(m))) return(NULL)
                # Compare exact values, allowing different observation order.
                idx <- do.call(order, c(unname(as.list(as.data.frame(m))), method = "radix"))
                unname(m[idx, , drop = FALSE])
            }
            u <- values(fit_a)
            v <- values(fit_b)
            if (is.null(u) || is.null(v) || !identical(u, v)) {
                stop("Configural fits use different observations for cluster '", id, "'.",
                     call. = FALSE)
            }
        }
    }
    if (!is.null(less$marker) && (length(less$local) || length(more$local))) {
        if (!identical(less$marker, more$marker)) {
            stop("Partial metric comparisons require the same normalization marker.",
                 call. = FALSE)
        }
    }
    if (identical(less$level, "metric") && identical(more$level, "metric") &&
        (length(more$local) >= length(less$local) || !all(more$local %in% less$local))) {
        stop("Metric endpoints must have strictly nested sets of shared loadings ",
             "in increasing restriction.", call. = FALSE)
    }
    if (!is.null(less$marker) && !identical(less$marker, more$marker)) {
        # Reparameterization is harmless only where both marker charts are
        # valid at the fitted models.
        if (is.null(.metric_ratios(less$loading, more$marker)) ||
            is.null(.metric_ratios(more$loading, less$marker))) {
            stop("The fitted models do not have compatible normalization markers.",
                 call. = FALSE)
        }
    }
}

.check_invariance_cluster_count <- function(n, clusters) {
    if (n < 2L) {
        stop(if (is.null(clusters)) "At least two clusters are required." else
            "At least two selected clusters are required.", call. = FALSE)
    }
}

.reject_invariance_wrapper <- function(x, arg, require_fits = TRUE) {
    if (inherits(x, "cluster_invariance")) {
        stop(arg, " is a whole `cluster_invariance` result. Pass its `$configural` component instead.",
             if (require_fits) " If the configural fits were not retained, refit with `return_lavaan = TRUE`.",
             call. = FALSE)
    }
}

.check_invariance_ml_measures <- function(measures, moments = FALSE) {
    robust <- grep("(^|\\.)(scaled|robust|scaling\\.factor|shift\\.parameter)(\\.|$)",
                   measures, value = TRUE)
    if (length(robust)) {
        stop("Robust or scaled `fit_measures` require a robust estimator",
             if (moments) " and raw data; moment input supports ordinary ML only",
             ": ", paste(robust, collapse = ", "), ".", call. = FALSE)
    }
}

# Direct raw-data configural fitting, without a pooled reference. Use a mean
# structure so these fits can also be reused for scalar analysis.
.cluster_invariance_configural <- function(data, cluster, model, clusters,
                                            resolved,
                                            return_lavaan = TRUE,
                                            swain_correction = TRUE,
                                            adjust = "BH",
                                            call = match.call(),
                                            yuan2005_requested = FALSE,
                                            yuan2015_requested = FALSE,
                                            yuan2017_requested = FALSE,
                                            yuan2017_indices = character(),
                                            local_measures = character(),
                                            std.lv = FALSE) {
    is_robust <- resolved$robust

    if (is.null(data) || is.null(cluster) || is.null(model)) {
        stop("Provide either `data` with `cluster` and `model`, or moment arguments.", call. = FALSE)
    }
    if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
    cluster_vec <- .raw_cluster_ids(data, cluster)$ids
    if (!is.character(model) || length(model) != 1L || is.na(model) || !nzchar(model)) {
        stop("`model` must be a single lavaan model syntax string.", call. = FALSE)
    }
    .reject_unsupported_lavaan_scope(model = model)
    if (anyNA(cluster_vec)) {
        warning("Rows with missing cluster IDs are excluded.", call. = FALSE)
        keep <- !is.na(cluster_vec)
        data <- data[keep, , drop = FALSE]
        cluster_vec <- cluster_vec[keep]
    }
    if (nrow(data) == 0L) stop("No observations with non-missing cluster IDs.", call. = FALSE)

    cluster_vec <- as.character(cluster_vec)
    ids <- sort(unique(cluster_vec))
    ids <- ids[.cluster_selection(ids, clusters)]
    .check_invariance_cluster_count(length(ids), clusters)
    grouped_rows <- split(seq_len(nrow(data)), factor(cluster_vec, levels = ids))

    measures <- c("chisq", "df", "pvalue", "rmsea")
    chisq_family <- as.list(stats::setNames(measures, measures))
    if (is_robust) {
        scaled_measures <- paste0(measures, ".scaled")
        chisq_family <- as.list(stats::setNames(scaled_measures, measures))
        measures <- c(measures, scaled_measures, "chisq.scaling.factor")
    }
    core_measures <- measures
    measures <- unique(c(core_measures, local_measures))
    measures <- .inject_dependent_fit_measures(measures, is_scaled = is_robust)
    measures <- .inject_baseline_measures(measures, is_scaled = is_robust)
    extra_measures <- setdiff(measures, core_measures)
    needs_baseline <- .needs_baseline_measures(measures)
    swain_enabled <- swain_correction
    keep_components <- identical(resolved$estimator, "MLMVS")
    cluster_list <- function() stats::setNames(vector("list", length(ids)), ids)
    fits <- if (return_lavaan) cluster_list() else NULL
    robust_tests <- if (is_robust) cluster_list() else NULL
    test_components <- if (keep_components) cluster_list() else NULL
    provenance <- rows <- cluster_list()
    is_wishart <- identical(resolved$likelihood, "wishart")
    P <- NULL

    for (i in seq_along(ids)) {
        id <- ids[i]
        data_j <- data[grouped_rows[[i]], , drop = FALSE]
        fit_args <- list(
            model = model, data = data_j,
            meanstructure = TRUE, std.lv = std.lv,
            estimator = resolved$estimator,
            likelihood = resolved$likelihood,
            store.vcov = TRUE,
            warn = FALSE
        )
        if (!is_robust) {
            fit_args$test <- "standard"
            fit_args$se <- "standard"
            fit_args$information <- "expected"
        }
        if (needs_baseline) fit_args$baseline <- TRUE
        fit <- tryCatch(do.call(lavaan::cfa, fit_args), error = function(e) e)
        if (inherits(fit, "error")) {
            stop("Cluster '", id, "' fit failed: ", conditionMessage(fit), call. = FALSE)
        }
        if (return_lavaan) fits[[i]] <- fit
        observed <- lavaan::lavNames(fit, type = "ov")
        if (is.null(P)) P <- length(observed)
        nobs <- lavaan::lavInspect(fit, "nobs")
        n_j <- if (length(nobs)) as.numeric(nobs)[1L] else nrow(data_j)
        extract <- function(request) {
            tryCatch(suppressWarnings(.extract_lavaan_fit_measures(fit, request)),
                     error = function(e) NULL)
        }
        extracted <- extract(measures)
        if (is.null(extracted) && length(extra_measures)) {
            # An optional failure must not drop the core test or other
            # optional indices and their pooling components.
            extracted <- do.call(c, c(list(extract(core_measures)),
                                      lapply(extra_measures, extract)))
        }
        fm <- .normalize_fit_measures(extracted, measures)
        post_check <- tryCatch(suppressWarnings(lavaan::lavInspect(fit, "post.check")),
            error = function(e) FALSE)
        converged <- isTRUE(lavaan::lavInspect(fit, "converged"))
        chisq <- unname(fm[chisq_family$chisq])
        df <- unname(fm[chisq_family$df])
        pvalue <- unname(fm[chisq_family$pvalue])
        core_finite <- is.finite(chisq) && is.finite(df)
        pvalue_available <- is.finite(pvalue) || (is.finite(df) && df == 0 && is.na(pvalue))
        underidentified <- .negative_standard_df_note(fit)
        admissible <- is.null(underidentified) && converged && isTRUE(post_check) &&
            core_finite && pvalue_available
        note <- if (!is.null(underidentified)) underidentified else
            if (!converged) "Did not converge." else
            if (!isTRUE(post_check)) "lavaan post-check failed." else
            if (!core_finite || !pvalue_available) "Core fit statistics are unavailable." else ""
        provenance[[i]] <- .fit_provenance(fit, NULL, is_wishart = is_wishart)
        rows[[i]] <- c(
            list(cluster = id, n_j = n_j),
            as.list(fm),
            list(note = .append_fit_note(note, .fit_measure_note(extracted, extra_measures)),
                 swain_issue = if (swain_enabled && converged)
                     .ordinary_swain_issue(fit, verify_zero_df = !is_robust),
                 yuan2005_info = if (yuan2005_requested && converged)
                     .yuan2005_fit_info(fit, provenance[[i]], is_wishart,
                         verify_zero_df = TRUE, fm = fm),
                 yuan2015_info = if (yuan2015_requested)
                     .yuan2015_fit_info(fit, provenance[[i]], admissible, data = data_j),
                 yuan2017_info = if (yuan2017_requested)
                     .yuan2017_cluster_info(fit, admissible, yuan2017_indices),
                 admissible = admissible,
                 admissibility_note = if (admissible) "" else note)
        )
        if (is_robust) {
            robust_tests[i] <- list(.robust_test_info(fit, resolved$estimator))
        }
        if (keep_components) {
            complete_data <- length(nobs) == 1L && isTRUE(n_j == nrow(data_j)) &&
                length(observed) > 0L && all(observed %in% names(data_j)) &&
                !anyNA(data_j[, observed, drop = FALSE])
            test_components[[i]] <- .extract_mlmvs_components(fit, complete_data)
        }
    }

    result <- .post_process_cluster_results(
        .assemble_cluster_results(rows, measures),
        swain_enabled = swain_enabled, chisq_family = chisq_family,
        P = P, adjust = adjust, n_minus = is_wishart,
        swain_issue = .collect_swain_issues(rows),
        configural_provenance = provenance,
        yuan2005_info = if (yuan2005_requested) lapply(rows, `[[`, "yuan2005_info"),
        yuan2015_info = if (yuan2015_requested) lapply(rows, `[[`, "yuan2015_info"),
        yuan2017_info = if (yuan2017_requested) lapply(rows, `[[`, "yuan2017_info"),
        yuan2017_indices = yuan2017_indices
    )
    new_cluster_fit(result, constraint = "none",
        fit_measures = measures,
        is_scaled = is_robust, chisq_family = chisq_family,
        swain_correction = swain_enabled, adjust = adjust, P = P,
        lavaan_fits = fits,
        call = call, likelihood = resolved$likelihood,
        provenance = provenance,
        robust_test = robust_tests, test_components = test_components)
}

# Build the approximate configural omnibus from a robust cluster_fit object.
# Returns NULL for ordinary ML configural fits, where pool_cluster_chisq()
# already provides the unscaled omnibus.
.configural_omnibus <- function(configural) {
    ids <- .pool_cluster_ids(configural)
    robust <- attr(configural, "robust_test")
    provenance <- attr(configural, "provenance")
    fits <- .stored_cluster_lavaan_fits(configural)

    unavailable <- function(reason, family = NA_character_) {
        list(
            statistic = NA_real_, df = NA_real_, p_value = NA_real_,
            method = "sum of independent corrected chi-square statistics",
            test_family = family, clusters = ids,
            status = "unavailable", reason = reason
        )
    }

    if (is.null(robust) && is.null(provenance) && is.null(fits)) {
        return(NULL)
    }
    if (!isTRUE(attr(configural, "is_scaled"))) {
        return(NULL)
    }
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
        return(unavailable(
            "Cluster IDs must be unique and non-missing for the configural omnibus."
        ))
    }

    infos <- lapply(seq_along(ids), function(i) {
        id <- ids[i]
        fit_entry <- if (id %in% names(fits)) fits[[id]] else NULL
        fit <- if (inherits(fit_entry, "lavaan")) fit_entry else NULL
        fit_diagnostics_ok <- if (!is.null(fit)) {
            converged <- tryCatch(lavaan::lavInspect(fit, "converged"),
                                  error = function(e) FALSE)
            post_check <- tryCatch(suppressWarnings(
                lavaan::lavInspect(fit, "post.check")), error = function(e) FALSE)
            isTRUE(converged) && isTRUE(post_check)
        } else {
            TRUE
        }
        admissibility_ok <- if ("admissible" %in% names(configural)) {
            isTRUE(configural$admissible[i])
        } else {
            !is.null(fit)
        }
        fit_ok <- fit_diagnostics_ok && admissibility_ok
        if (!fit_ok) {
            return(list(unavailable_reason = paste0(
                "Configural fit is inadmissible or its admissibility cannot be verified for cluster '",
                id, "'."), test = NA_character_))
        }
        prov <- if (!is.null(fit)) {
            opts <- lavaan::lavInspect(fit, "options")
            .fit_provenance(fit, NULL,
                is_wishart = identical(opts$likelihood, "wishart"))
        } else if (!is.null(provenance) && !is.null(names(provenance)) &&
                   id %in% names(provenance)) {
            provenance[[id]]
        } else if (!is.null(provenance) && is.null(names(provenance)) &&
                   length(provenance) == length(ids)) {
            provenance[[i]]
        } else {
            NULL
        }
        eligibility <- .validate_configural_omnibus_provenance(prov)
        if (!eligibility$eligible) {
            return(list(unavailable_reason = eligibility$reason,
                        test = eligibility$test %||% NA_character_))
        }

        info <- if (!is.null(fit)) {
            .robust_test_info(fit, eligibility$estimator)
        } else if (!is.null(robust)) {
            if (!is.null(names(robust)) && id %in% names(robust)) {
                robust[[id]]
            } else if (is.null(names(robust)) && length(robust) == length(ids)) {
                robust[[i]]
            } else {
                NULL
            }
        } else {
            .configural_info_from_row(configural, i, prov)
        }
        if (is.null(info) || !is.list(info) ||
            !identical(info$test, eligibility$test) ||
            (!is.null(info$estimator) &&
             !identical(info$estimator, eligibility$estimator))) {
            return(list(unavailable_reason = paste0(
                "Robust test information does not match verified provenance for cluster '",
                id, "'."), test = eligibility$test))
        }
        info
    })

    bad_info <- vapply(infos, function(z) !is.null(z$unavailable_reason), logical(1))
    if (any(bad_info)) {
        reasons <- vapply(seq_along(infos), function(i) {
            if (bad_info[i]) paste0(ids[i], ": ", infos[[i]]$unavailable_reason) else ""
        }, character(1))
        families <- unique(vapply(infos[bad_info], function(z) z$test %||% NA_character_,
                                  character(1)))
        families <- families[!is.na(families)]
        return(unavailable(paste(reasons[bad_info], collapse = "; "),
                           if (length(families)) paste(families, collapse = ", ") else NA_character_))
    }

    if (any(vapply(infos, is.null, logical(1)))) {
        bad <- ids[vapply(infos, is.null, logical(1))]
        return(unavailable(paste0(
            "No verifiable robust test information for cluster(s): ",
            paste(bad, collapse = ", "), "."
        )))
    }
    families <- vapply(infos, `[[`, character(1), "test")
    if (length(unique(families)) != 1L) {
        return(unavailable(
            "Selected clusters use different robust test families; the omnibus is unavailable.",
            paste(unique(families), collapse = ", ")
        ))
    }
    family <- families[1L]
    record_reason <- vapply(seq_along(infos), function(i) {
        info <- infos[[i]]
        for (field in c("statistic", "df", "scaling_factor")) {
            value <- info[[field]]
            if (!is.numeric(value) || is.complex(value) || length(value) != 1L) {
                return(paste0("Invalid robust ", field, " for cluster '", ids[i], "'."))
            }
        }
        if (!is.finite(info$df) || info$df < 0) {
            return(paste0("Missing or invalid robust degrees of freedom for cluster '",
                          ids[i], "'."))
        }
        if (!is.na(info$statistic) &&
            (!is.finite(info$statistic) || info$statistic < 0)) {
            return(paste0("Missing or invalid robust statistic for cluster '",
                          ids[i], "'."))
        }
        if (info$df > 0 &&
            (!is.finite(info$scaling_factor) || info$scaling_factor <= 0)) {
            return(paste0("Missing or invalid robust scaling factor for cluster '",
                          ids[i], "'."))
        }
        if (identical(family, "scaled.shifted") && info$df > 0 &&
            (!is.numeric(info$shift_parameter) || length(info$shift_parameter) != 1L ||
             !is.finite(info$shift_parameter))) {
            return(paste0("Missing or invalid MLMV shift metadata for cluster '", ids[i], "'."))
        }
        ""
    }, character(1))
    if (any(nzchar(record_reason))) {
        return(unavailable(paste(record_reason[nzchar(record_reason)],
                                 collapse = "; "), family))
    }
    stats <- vapply(infos, `[[`, numeric(1), "statistic")
    dfs <- vapply(infos, `[[`, numeric(1), "df")
    scaling <- vapply(infos, `[[`, numeric(1), "scaling_factor")

    if (any(!is.finite(dfs) | dfs < 0)) {
        bad <- ids[!is.finite(dfs) | dfs < 0]
        return(unavailable(paste0(
            "Missing or invalid robust degrees of freedom for cluster(s): ",
            paste(bad, collapse = ", "), "."
        ), family))
    }
    saturated <- dfs == 0
    saturated_ok <- saturated & (is.na(stats) | abs(stats) < 1e-6)
    if (any(saturated & !saturated_ok)) {
        bad <- ids[saturated & !saturated_ok]
        return(unavailable(paste0(
            "Saturated cluster(s) reported a nonzero robust statistic: ",
            paste(bad, collapse = ", "), "."
        ), family))
    }
    stats[saturated_ok] <- 0
    active <- !saturated
    if (any(active)) {
        if (any(!is.finite(stats[active]))) {
            bad <- ids[active][!is.finite(stats[active])]
            return(unavailable(paste0(
                "Missing robust test statistics for cluster(s): ",
                paste(bad, collapse = ", "), "."
            ), family))
        }
        if (any(!is.finite(scaling[active]) | scaling[active] <= 0)) {
            bad <- ids[active][!is.finite(scaling[active]) | scaling[active] <= 0]
            return(unavailable(paste0(
                "Missing or invalid robust scaling factor for cluster(s): ",
                paste(bad, collapse = ", "), "."
            ), family))
        }
    }

    total_stat <- sum(stats)
    total_df <- sum(dfs)
    list(
        statistic = total_stat,
        df = total_df,
        p_value = if (total_df > 0) {
            stats::pchisq(total_stat, total_df, lower.tail = FALSE)
        } else {
            NA_real_
        },
        method = "sum of independent corrected chi-square statistics",
        test_family = family,
        clusters = ids,
        status = if (total_df > 0) "ok" else "not_testable",
        reason = if (total_df > 0) "" else "All selected clusters are saturated (zero statistic and df)."
    )
}

.configural_info_from_row <- function(configural, i, provenance) {
    if (is.null(provenance) || length(provenance$estimator) != 1L ||
        is.na(provenance$estimator) ||
        !provenance$estimator %in% .robust_estimators) {
        return(NULL)
    }
    family <- .robust_test_family(provenance$estimator)
    if (is.null(family)) return(NULL)
    # Never infer the test family from column names alone: the stored provenance
    # must name the robust test that produced the scaled columns.
    tests <- provenance$test
    if (is.null(tests) || length(tests) != 1L || is.na(tests) ||
        !family %in% .provenance_test_parts(provenance)) {
        return(NULL)
    }
    get_col <- function(name) {
        if (name %in% names(configural)) as.numeric(configural[[name]][i]) else NA_real_
    }
    list(
        estimator = provenance$estimator,
        test = family,
        statistic = get_col("chisq.scaled"),
        df = get_col("df.scaled"),
        scaling_factor = get_col("chisq.scaling.factor"),
        shift_parameter = get_col("chisq.shift.parameter")
    )
}

.validate_configural_omnibus_provenance <- function(provenance) {
    unavailable <- function(reason, test = NA_character_) {
        list(eligible = FALSE, reason = reason, test = test)
    }
    required <- c("estimator", "estimator.effective", "test", "likelihood",
                  "missing", "categorical", "std.ov", "unweighted",
                  "single.group", "single.level", "unbounded")
    if (is.null(provenance) || !is.list(provenance) ||
        !all(required %in% names(provenance))) {
        return(unavailable("Missing fitting provenance."))
    }
    for (field in required) {
        value <- provenance[[field]]
        if (!is.character(value) || length(value) != 1L || is.na(value) ||
            !nzchar(value)) {
            return(unavailable(paste0("Unknown '", field, "' provenance.")))
        }
    }
    if (!identical(provenance$estimator.effective, "ML")) {
        return(unavailable(paste0("Effective estimator '",
            provenance$estimator.effective, "' is unsupported.")))
    }
    if (!provenance$estimator %in% .robust_estimators) {
        return(unavailable(paste0("Original estimator '", provenance$estimator,
            "' is unsupported.")))
    }
    if (!identical(provenance$categorical, "FALSE")) {
        return(unavailable("Categorical outcomes are unsupported."))
    }
    if (!identical(provenance$std.ov, "FALSE")) {
        return(unavailable("Robust configural inference requires std.ov = FALSE (common observed units and origins)."))
    }
    for (field in c("unweighted", "single.group", "single.level", "unbounded")) {
        if (!identical(provenance[[field]], "TRUE")) {
            return(unavailable(paste0("Unsupported or unverifiable structural provenance: ", field, ".")))
        }
    }
    if (!identical(provenance$missing, "listwise")) {
        return(unavailable(paste0("Missing-data handling '", provenance$missing,
            "' is unsupported.")))
    }
    if (!provenance$likelihood %in% c("normal", "wishart")) {
        return(unavailable(paste0("Likelihood '", provenance$likelihood,
            "' is unsupported.")))
    }
    expected <- .robust_test_family(provenance$estimator)
    test_parts <- .provenance_test_parts(provenance)
    test_parts <- test_parts[nzchar(test_parts)]
    nonstandard <- unique(test_parts[test_parts != "standard"])
    if (is.null(expected) || length(nonstandard) != 1L ||
        !identical(nonstandard, expected)) {
        return(unavailable("Robust test provenance does not match the estimator.",
                           if (length(nonstandard)) nonstandard[1L] else NA_character_))
    }
    list(eligible = TRUE, reason = "", estimator = provenance$estimator,
         test = expected)
}

# Verify explicit estimator/likelihood controls against the stored configural
# fits after cluster selection. Omitted controls mean "use stored settings".
.check_invariance_reuse_settings <- function(configural, estimator = NULL,
                                            likelihood = NULL) {
    if (is.null(estimator) && is.null(likelihood)) return(invisible(NULL))
    ids <- .pool_cluster_ids(configural)
    if (is.null(ids)) stop("Cannot verify stored fitting settings without cluster IDs.", call. = FALSE)
    provenance <- attr(configural, "provenance")
    fits <- .stored_cluster_lavaan_fits(configural)
    for (id in ids) {
        prov <- if (!is.null(provenance)) provenance[[id]] else NULL
        if (!is.null(fits) && inherits(fits[[id]], "lavaan")) {
            prov <- .fit_provenance(fits[[id]], NULL, is_wishart = FALSE)
        }
        if (is.null(prov) || length(prov$estimator) != 1L || is.na(prov$estimator)) {
            stop(
                "Cannot verify stored fitting settings for cluster '", id, "'. ",
                "Refit with `cluster_fit()` retaining provenance.",
                call. = FALSE
            )
        }
        if (!is.null(estimator) && !identical(estimator, prov$estimator)) {
            stop(
                "Stored configural fit for cluster '", id, "' used estimator '",
                prov$estimator, "', not '", estimator, "'. Omit `estimator` to use ",
                "the stored settings.",
                call. = FALSE
            )
        }
        if (!is.null(likelihood) && !identical(likelihood, prov$likelihood)) {
            stop(
                "Stored configural fit for cluster '", id, "' used likelihood '",
                prov$likelihood, "', not '", likelihood, "'. Omit `likelihood` to use ",
                "the stored settings.",
                call. = FALSE
            )
        }
    }
    invisible(NULL)
}

.check_invariance_reuse_yuan2005 <- function(configural, option = "small_sample_correction") {
    standalone <- identical(option, "configural_diagnostics")
    request <- if (standalone) '`configural_diagnostics = "yuan2005"`' else
        '`small_sample_correction = "yuan2005"`'
    if (isTRUE(attr(configural, "is_scaled"))) {
        stop(request, " requires ordinary ML; stored scaled lavaan tests are not supported.",
             if (standalone) " Omit `configural_diagnostics` to use supported robust MD.",
             call. = FALSE)
    }
    ids <- .pool_cluster_ids(configural)
    records <- attr(configural, "yuan2005_info", exact = TRUE)
    columns <- c("chisq.yuan2005", "df", "pvalue.yuan2005", "c.yuan2005")
    if (!isTRUE(attr(configural, "yuan2005_correction", exact = TRUE)) ||
        !all(columns %in% names(configural)) ||
        length(ids) != nrow(configural) || anyNA(ids) ||
        !is.list(records) || !all(ids %in% names(records))) {
        stop("Stored configural fits do not contain the Yuan 2005 columns and records required by ",
             request, ". ",
             if (standalone) {
                 paste0('Omit `configural_diagnostics`, or supply the stored configural output ',
                        'from `cluster_fit()` or `cluster_invariance()` with ',
                        '`small_sample_correction = "yuan2005"` and `return_lavaan = TRUE`.')
             } else {
                 "Omit the selector to reuse them as stored, or regenerate with Yuan 2005."
             },
             call. = FALSE)
    }
    invisible(NULL)
}

.check_invariance_reuse_yuan2015 <- function(configural, diagnostics = FALSE) {
    ids <- .pool_cluster_ids(configural)
    records <- attr(configural, "yuan2015_records", exact = TRUE)
    suffix <- if (isTRUE(attr(configural, "is_scaled"))) ".scaled" else ""
    columns <- c(paste0(c("chisq", "pvalue"), suffix, ".yuan2015"),
                 paste0("df", suffix), "c.yuan2015")
    if (!all(columns %in% names(configural)) ||
        length(ids) != nrow(configural) || anyNA(ids) ||
        !is.list(records) || !all(ids %in% names(records))) {
        stop("Stored configural fits do not contain Yuan 2015 columns and records. ",
             if (diagnostics) {
                 paste0('`configural_diagnostics = "yuan"` selects Yuan 2015; ',
                        'use `configural_diagnostics = "yuan2005"` for stored Yuan 2005 diagnostics. ')
             },
             "Omit the selector to reuse them as stored, or regenerate with Yuan 2015.",
             call. = FALSE)
    }
}

.check_invariance_reuse_yuan2017 <- function(configural, requested_indices = character()) {
    ids <- .pool_cluster_ids(configural)
    records <- attr(configural, "yuan2017_records", exact = TRUE)
    if (!all(c(names(.yuan2017_columns), "df.scaled") %in% names(configural)) ||
        length(ids) != nrow(configural) || anyNA(ids) ||
        !is.list(records) || !identical(ids, names(records))) {
        stop("Stored configural fits do not contain Yuan 2017 columns and records. ",
             "Omit the selector to reuse them as stored, or regenerate with Yuan 2017.",
             call. = FALSE)
    }
    missing <- setdiff(requested_indices, names(configural))
    if (length(missing)) {
        stop("Stored configural fits do not contain the requested Yuan 2017 fit indices: ",
             paste(missing, collapse = ", "), ". Refit with these indices in `fit_measures`.",
             call. = FALSE)
    }
}

.resolve_configural_diagnostics <- function(requested) {
    if (is.null(requested)) return(NULL)
    if (!is.character(requested) || length(requested) != 1L ||
        !is.null(dim(requested)) || is.na(requested) ||
        !requested %in% c("yuan", "yuan2015", "yuan2005")) {
        stop('`configural_diagnostics` must be NULL, "yuan", "yuan2015", or "yuan2005".',
             call. = FALSE)
    }
    if (requested == "yuan") "yuan2015" else requested
}

.invariance_configural_diagnostics <- function(configural, requested) {
    if (is.null(requested)) return(NULL)
    if (requested == "yuan2015") {
        .check_invariance_reuse_yuan2015(configural, diagnostics = TRUE)
    } else {
        .check_invariance_reuse_yuan2005(configural, option = "configural_diagnostics")
    }
    # The diagnostics carry the selected table and its records, not the fits
    # used for estimation (nor the final conditional profile fits).
    attr(configural, "lavaan_fits") <- NULL
    configural
}
