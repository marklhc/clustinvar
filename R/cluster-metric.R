#' Estimate common loading ratios across independent cluster fits
#'
#' Estimates a common single-factor loading pattern from independent configural
#' fits. The minimum-distance method pools loading ratios and their complete
#' delta-method covariance matrices. The profile method starts at that MD
#' estimate when available and refines it using separate conditional cluster fits. For a
#' single entry point covering the configural, metric, and scalar stages, see
#' [cluster_invariance()]; a
#' `cluster_invariance(..., cluster_equal = "none")$configural` result is a
#' valid `x`. For scalar invariance (common loadings and intercept contrasts),
#' see [cluster_scalar()].
#'
#' @param x A configural [cluster_fit()] result with stored lavaan fits.
#' @param marker Observed indicator used to normalize the loading pattern.
#'   Required for `method = "md"`. For profiles, `NULL` (default) chooses
#'   an internal marker common to all selected clusters, excluding released
#'   loadings. At least two shared indicators must remain.
#' @param cluster_partial Optional character vector of loading exceptions,
#'   such as `"f =~ y4"`. Every selected cluster estimates the listed loadings
#'   freely; only the remaining nonmarker ratios are compared and estimated
#'   in `common`. Each exception must name a free loading in every configural
#'   fit. The normalization marker cannot be released, and at least one shared
#'   nonmarker ratio must remain. `NULL` or `character(0)` fits full metric
#'   invariance. Partial metric supports ordinary and robust MD and ordinary
#'   ML or MLM Wishart profiles. `control$retry_markers`, the optional profile
#'   CFI, Swain, and e20 indices, and robust partial-to-full testing are not
#'   supported. `anova()` compares only ordinary ML profiles.
#' @param method `"md"` or `"profile"`.
#' @param clusters Optional cluster IDs to select and re-estimate the pattern.
#' @param max_steps Maximum scoring updates for the nominal profile. Zero is
#'   allowed. Verified MLM inference may separately polish its robust endpoint.
#' @param control Named profile-control list: `max_backtracks` (10),
#'   `score_tolerance` (1e-6), `objective_tolerance` (1e-7),
#'   `nuisance_tolerance` (1e-6), and `armijo` (1e-4). For metric profiles
#'   only, `retry_markers` is an ordered character vector of alternative
#'   indicator names (empty by default). Each retry uses that marker's MD
#'   pattern but refits in the requested marker's coordinates. Under
#'   `admissibility = "allow"`, a variance-only configural failure can
#'   supply a covariance-free median start for the sensitivity profile; MD
#'   inference remains unavailable.
#' @param return_lavaan Retain final conditional lavaan fits (profile method only).
#' @param admissibility Profile-only policy. `"require"` (default) requires
#'   admissible interior configural and conditional fits. `"allow"` permits
#'   nonpositive variances for an unrestricted sensitivity analysis, but
#'   does not bypass unrelated row or lavaan post-check failures.
#' @param configural_diagnostics `NULL` (default), `"yuan"` or `"yuan2015"` for
#'   Yuan, Tian, and Yanagihara (2015), or `"yuan2005"` for legacy Yuan 2005
#'   diagnostics. These selectors include the corresponding stored diagnostics for the
#'   selected clusters. Supply results from [cluster_fit()] or `$configural`
#'   from [cluster_invariance()] with the matching `small_sample_correction`
#'   and `return_lavaan = TRUE`.
#'   The diagnostics preserve stored p-values and do not affect inference.
#' @param metric_rmsea_swain Logical. Request the experimental Swain-adjusted
#'   absolute robust metric RMSEA for a verified MLM Wishart profile. Default
#'   `FALSE`. This is independent of any configural Swain correction.
#' @param cfi_robust Logical. Request absolute robust CFI for a verified MLM
#'   Wishart metric or scalar profile. Also request absolute e20 robust CFI
#'   when `profile_e20 = TRUE`. Default `FALSE`.
#' @param cfi_robust_swain Logical. Request both ordinary robust CFI and a
#'   separate experimental Swain sensitivity estimate. Default `FALSE`.
#'   Independent of the configural and absolute RMSEA Swain switches.
#' @param profile_e20 Logical. Request experimental Yuan, Yang, and Jiang
#'   (2017) e20 profile diagnostics. Default `FALSE`. Requires a metric or
#'   scalar profile; available for verified continuous, unweighted, listwise
#'   MLM Wishart fits with retained configural cases and score-converged,
#'   interior endpoints. Conditional lavaan fits need not be returned.
#' @details
#' The `"md"` method combines independent ratio estimates with their complete
#' delta-method covariance matrices. Its Q statistic is an asymptotic Wald-type
#' equality test, not a likelihood-ratio statistic. The `"profile"` method
#' starts at the MD pattern, refits each cluster independently with common
#' loadings fixed, and optionally refines the common ratios by damped
#' expected-information scoring. Finite-step profile discrepancies are
#' optimization approximations; the metric-versus-configural likelihood-ratio
#' test is included only at score convergence. Profile standard errors use the
#' inverse expected efficient information and are not robust to misspecification.
#'
#' With `marker = NULL`, the profile selects the shared indicator with the
#' largest minimum relative absolute configural loading across the selected
#' clusters (relative to each cluster's largest absolute loading; ties use
#' model order). A marker must have a numerically nonzero loading in every
#' selected cluster. The result reports the chosen indicator in `marker` and
#' sets `identification = "automatic_marker"`. `common`, profile uncertainty,
#' and any retained conditional fits are in this marker's coordinates, not
#' in a fixed-factor parameterization. For regular likelihood endpoints this
#' is equivalent to fixing the factor variance to one in a single reference
#' cluster and estimating it freely elsewhere, where the chosen loading is
#' nonzero. It does not fix the variance in every cluster. A pooled MD
#' pattern can initialize the optimizer, but no MD Wald
#' test is reported for an automatically chosen marker; that test depends on
#' the ratio coordinates. Specify `marker` explicitly to request it.
#' A loading fixed in the configural fits cannot be released. To release
#' lavaan's default first indicator, fit the configural model with free
#' loadings, e.g. using `std.lv = TRUE` in [cluster_invariance()].
#' Automatic selection uses one chart, not a search over endpoints. If
#' comparing nested partial profiles using `anova()`, supply the same
#' explicit marker in both fits if automatic selection chose different ones.
#'
#' With `profile_e20 = TRUE`, the metric correction uses a covariance residual
#' spectrum with the common loading ratios held fixed at the certified
#' n-weighted endpoint. The same-cohort configural correction is computed
#' independently of `small_sample_correction`. `profile$fit_indices$e20`
#' contains the absolute sum of corrected conditional statistics, the joint
#' and summed conditional degrees of freedom, a `per_cluster` table (including
#' df, factors, and extrapolation notes), and the corresponding `reference`
#' summary. `profile$e20_comparisons$vs_configural` reports both sums,
#' their signed difference (`statistic`), joint profile difference `df`,
#' and a nominal chi-square upper tail (`nominal_p_value`, `NA` if the
#' difference is negative). This difference is a sensitivity diagnostic,
#' not an LR test; the joint SB, LR, MD, and `anova()` results are unchanged.
#' Any unavailable correction makes the comparison unavailable. `issues`
#' identifies cluster-specific failures at their source endpoint; a
#' blocked joint computation is reported separately in `reason`. Both endpoints
#' use the same retained cases and clusters. If a retained fit disagrees with
#' the available configural sample sizes or base test statistics, e20 is
#' unavailable. To use fewer clusters, specify `clusters` and refit the
#' comparison rather than dropping any contributions.
#'
#' Absolute e20 RMSEA and CFI are descriptive sensitivity indices. Each
#' corrected conditional chi-square statistic is multiplied by its original
#' conditional SB scaling factor to return it to the raw Wishart scale. The
#' sum is reduced by the unchanged joint MLM target trace. RMSEA uses the
#' joint target df and the sum of retained cluster sizes minus one per cluster.
#' CFI compares the target excess to the unchanged, same-case independence
#' baseline excess with the usual nonnegative clipping and weak-baseline
#' rule. A baseline failure affects only CFI; a missing target correction
#' makes both e20 indices unavailable without changing the cohort. An
#' unavailable comparison reference does not suppress the absolute indices.
#' No e20 RMSEA difference, confidence intervals, or tests are added.
#'
#' Both methods require converged configural fits with stored lavaan
#' objects. Profiles require continuous ordinary ML or MLM with Wishart
#' likelihood, listwise observations, and the standard test. They require
#' finite discrepancies and positive-definite implied observed
#' covariances under either policy. Both policies reject forced configural
#' convergence and verify a near-zero configural optimizer gradient, even when
#' the MD covariance is unavailable. Conditional nuisance stationarity and
#' profile-score convergence are also required. No variance bounds are added.
#' Under `"allow"`, a failed lavaan post-check must be attributable to a
#' negative variance. The residual and latent covariance matrices must be
#' positive semidefinite after replacing only their negative diagonal
#' entries with zero for this diagnostic; the fitted estimates are unchanged.
#' Use the same explicit `clusters` for side-by-side policy
#' comparisons; neither policy silently drops clusters or replaces the
#' configural denominator.
#'
#' MD requires admissible configural fits with usable parameter covariance
#' (ordinary ML/Wishart with expected-information standard errors). If MD is
#' unavailable in a profile, the initial pattern is the componentwise median of
#' usable requested-marker configural ratios, which does not change the fitting
#' cohort. Alternative starts use the alternate marker's MD pattern when
#' available. Under `admissibility = "allow"`, a variance-only configural
#' failure withholds the MD covariance but permits a covariance-free median
#' start for the sensitivity profile; MD inference remains unavailable.
#' Alternative starts are otherwise skipped if no start is available or if their
#' requested-marker loading is numerically zero. Retries stop at the first
#' reportable LR, not the smallest statistic or p-value. They do not change the
#' requested-marker MD result. The `"md"` method also supports the continuous-data robust
#' ML aliases `"MLM"`, `"MLR"`, `"MLMV"`, and `"MLMVS"`, using the complete
#' delta-method covariance built from lavaan's robust parameter covariance. The
#' resulting Q statistic remains an asymptotic Wald/minimum-distance equality
#' test; it is not a scaled likelihood-ratio test, and no configural scaling
#' factor, shift, Swain correction, or multiple-testing adjustment is applied to
#' Q. Sampling weights, EFA, extra identification restrictions, and explicit or
#' option-based parameter bounds are not supported; bounded models are rejected
#' because conditional refits must preserve model space. All observed variables
#' must be indicators of the single factor; covariances between the factor and
#' observed variables are not supported.
#' Regular local identification, interior parameters, independent clusters, and
#' common observed units/origins are assumed; `std.ov = TRUE` is rejected.
#' Listwise handling targets complete cases. Missingness and cluster selection,
#' especially selection by fit, may alter the target and reference probabilities.
#' Robust fits must be effective ML, continuous, unweighted, single-group and
#' single-level. A successful `post.check` does not establish regularity. See
#' [cluster_invariance()] for the inference assumptions and support boundary.
#' For ordinary ML use `constraint = "none"`, `se = "standard"`,
#' `information = "expected"`, `store.vcov = TRUE`, and
#' `return_lavaan = TRUE` when creating the input. For robust MD retain the
#' estimator-specific robust standard errors and information settings (for example,
#' `se = "robust.huber.white"` and `information = "observed"` for `"MLR"`, or
#' `se = "robust.sem"` and `information = "expected"` for `"MLM"`) together
#' with `store.vcov = TRUE` and `return_lavaan = TRUE`. This method is distinct
#' from `cluster_fit(..., constraint = "loadings")`, which fixes loadings to a
#' previously fitted multilevel reference.
#'
#' Robust MD ordinarily uses listwise handling. It also accepts retained
#' continuous-indicator MLR fits using normal-likelihood FIML
#' (`missing = "ml"` or `"fiml"`), with observed-Hessian, first-order HC0
#' Huber–White covariance. For example, fit with `cluster_fit()` using
#' `constraint = "none"`, `estimator = "MLR"`, `likelihood = "normal"`,
#' `missing = "fiml"`, `meanstructure = TRUE`, `se = "robust.huber.white"`,
#' `information = "observed"`, `store.vcov = TRUE`, `return_lavaan = TRUE`,
#' and `swain_correction = FALSE`. Do not mix FIML and listwise fits among the
#' selected clusters. Other FIML estimators, missing-data modes, and the
#' separate `test = "fiml.sb"` are not supported. FIML inference assumes
#' ignorable missingness (MCAR or MAR under the modeled likelihood); robust
#' covariance does not correct bias from a misspecified likelihood or MNAR.
#' Only profile fitting uses retained sample moments.
#'
#' With MLM, available MD covariance is robust but the profile optimizer and
#' profile uncertainty remain model-based. The unscaled LR has only nominal
#' chi-square tail areas. Its estimates, nominal LR, and returned conditional
#' fits use the Wishart `n_j - 1` objective weights. The separate joint
#' Satorra-Bentler (2001) difference test does not fit a multigroup model.
#' For this test, the metric endpoint is verified or further optimized by
#' distributed profiling with `n_j` objective weights, matching lavaan's
#' multigroup optimizer. Its reported Wishart discrepancy still uses `n_j - 1`.
#' Each cluster's covariance nuisance directions are projected out before
#' combining the loading information and robust moment contributions;
#' the test is not a combination of individually scaled chi-squares.
#' It uses default structured expected information and verifies empirical
#' Gamma from the exact retained complete cases. Custom `nacov` is not
#' supported. The robust comparison is withheld for unrestricted profiles,
#' unverifiable inputs or endpoints, or invalid scaling. It is also withheld
#' when lavaan's zero-statistic override for a positive-df configural model
#' would discard a nonzero endpoint trace. Relaxing `control` does not relax
#' the robust inference checks. None of these requirements invalidate an
#' otherwise available profile estimate or nominal LR.
#'
#' For partial metric MLM, the released loadings are fitted and projected out
#' as cluster-specific nuisance directions. The scaled test compares the
#' partial model against configural invariance, with difference df `q * (J - 1)`
#' for `q` shared nonmarker ratios and `J` clusters. The n-weighted endpoint
#' can be certified even when the nominal profile did not produce an LR; in
#' that case the nominal LR stays unavailable. If the first robust attempt
#' fails, a certified distributed full-metric fit at the same marker can
#' supply an alternate start, not a comparison endpoint. No clusters are dropped.
#'
#' The same distributed endpoints and traces provide point estimates of absolute
#' robust metric RMSEA and robust RMSEA-D for adding the loading constraints.
#' For absolute fit, the estimate is
#' `sqrt(J * max(T - trace, 0) / ((N - J) * df))`, where `T` is the joint
#' unscaled metric discrepancy, `trace` is its robust trace of `U Gamma`,
#' and `df` is its model degrees of freedom. For RMSEA-D, use the metric
#' minus configural differences in `T`, `trace`, and `df`; do not subtract
#' endpoint RMSEAs. `N` counts the exact complete cases across the `J`
#' selected clusters. The Wishart normalization `N - J` agrees with lavaan's
#' absolute robust RMSEA under Wishart likelihood, but differs from the `N`
#' used for the RMSEA-D column in `lavaan::lavTestLRT()`. These
#' trace-corrected estimates are not RMSEAs obtained by treating a scaled
#' statistic as an ordinary chi-square. They have no intervals and do not
#' change any test or p-value.
#'
#' With `metric_rmsea_swain = TRUE`, an additional experimental point
#' estimate applies the single-group Swain factor with `p` indicators,
#' possibly fractional local degrees of freedom `df / J`, and harmonic effective
#' sample size `1 / mean(1 / (n_j - 1))` across the exact complete-case
#' group sizes `n_j`. It multiplies only the raw joint metric discrepancy
#' `T` before subtracting the unchanged robust trace. This requires a
#' verified MLM Wishart metric profile with no mean structure or with
#' independently unrestricted observed means at fixed covariance in every
#' group. It does not adjust robust RMSEA-D, confidence intervals, tests,
#' or p-values. Limited covariance-only simulations of four-indicator
#' models with 3 or 30 groups motivated this heuristic; they do not
#' establish general bias reduction or reliable thresholds. The correction
#' can produce additional zero estimates even when population misfit is
#' nonzero.
#'
#' Robust CFI compares the verified target endpoint with a same-case
#' independence baseline. The baseline allows variances and, when modeled,
#' means to vary freely by cluster. Its joint discrepancy is the sum of
#' `(n_j - 1) * -log(det(cor(S_j)))`, with `S_j` the Wishart sample
#' covariance, and its degrees of freedom are `J * p * (p - 1) / 2`.
#' The baseline trace sums the verified empirical Gamma diagonal entries for
#' off-diagonal covariance moments, divided by the corresponding sample
#' variance products. No additional fits are needed.
#'
#' Write `e` and `e0` for discrepancy minus robust trace at the target
#' and baseline. Robust CFI is `1 - max(e, 0) / max(e, e0, 0)`, with a
#' value of one when both clipped quantities are zero. A nonpositive
#' baseline excess is flagged as weak: the clipped CFI then cannot
#' distinguish degrees of relative fit. The package always uses the
#' verified traces; lavaan instead subtracts ordinary degrees of freedom
#' at both endpoints if either scaling factor is exactly one.
#' The experimental Swain CFI multiplies only the target discrepancy by
#' the same factor used for experimental absolute metric RMSEA, with
#' the same eligibility rules. Both traces and the entire independence
#' baseline are unchanged. Neither CFI changes any estimate or test.
#' @examples
#' \dontrun{
#' cfg <- cluster_fit(dat, cluster = "country", model = model,
#'   constraint = "none", estimator = "ML", likelihood = "wishart",
#'   se = "standard", information = "expected", store.vcov = TRUE,
#'   return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL)
#' md <- cluster_metric(cfg, marker = "item1", method = "md")
#' profiled <- cluster_metric(cfg, marker = "item1", method = "profile")
#' cfg_mlm <- cluster_fit(dat, cluster = "country", model = model,
#'   constraint = "none", estimator = "MLM", likelihood = "wishart",
#'   return_lavaan = TRUE)
#' e20 <- cluster_metric(cfg_mlm, marker = "item1", profile_e20 = TRUE,
#'   cfi_robust = TRUE)$profile$fit_indices$e20
#' e20[c("rmsea_robust", "cfi_robust")]
#' }
#' @return An object of class `cluster_metric`. `common` holds MD and final
#'   ratios and model-based uncertainty; `md` holds Q, degrees of freedom,
#'   tail probabilities, covariance, and descriptive cluster contributions.
#'   If MD is unavailable in a profile, `md$status` is `"unavailable"`,
#'   `md$note` explains why, and no MD test is reported.
#'   `profile` holds optimization status and an `attempts` log (starting
#'   patterns, termination, accepted updates, and final discrepancies).
#'   `profile$likelihood_ratio` holds the unscaled LR under `"require"`.
#'   With MLM its tail areas are `nominal_p_value` and `nominal_log_p_value`.
#'   With MLM, `profile$likelihood_ratio_scaled` separately reports
#'   `status = "ok"`, `method`, `statistic`, `df`, `p_value`, `log_p_value`,
#'   `scaling_factor`, `joint_configural_chisq`, `joint_metric_chisq`,
#'   `configural_trace`, `metric_trace`, and `endpoint` provenance (weights,
#'   ratios, and convergence diagnostics), or `status = "unavailable"` with
#'   a `reason`. The joint discrepancies are computed without a multigroup
#'   refit and can differ from the corresponding nominal profile discrepancies.
#'   Partial metric endpoints also record their `start_source`.
#'   For MLM profiles, `profile$fit_indices` contains `status = "ok"` with
#'   `rmsea_robust` (absolute metric fit) and, when available, a top-level
#'   `rmsea_diff_robust` (metric versus configural). The `vs_configural`
#'   entry always reports that comparison, with `status = "ok"` and
#'   `rmsea_diff_robust`, or `status = "unavailable"` and a `reason`; a failed
#'   comparison does not suppress absolute indices from a verified target. An
#'   unavailable target gives `status = "unavailable"` with a `reason`, and
#'   `vs_configural` carries the same diagnostic. Zero after truncation is an
#'   estimate, not an unavailable result. With `metric_rmsea_swain = TRUE`,
#'   `profile$fit_indices$swain`
#'   reports `status = "ok"`, `rmsea_robust`, `correction_factor`, `df_local`,
#'   and `effective_n` or `status = "unavailable"` and a `reason`, without
#'   affecting the unadjusted estimates. Requested CFI results are in
#'   `profile$fit_indices$cfi` and, for the experimental estimate,
#'   `profile$fit_indices$cfi_swain`. Each reports `status = "ok"`,
#'   `cfi_robust`, `weak_baseline`, the unclipped target and baseline
#'   excesses, the clipped denominator, and target/baseline discrepancies,
#'   degrees of freedom and traces, with baseline provenance. The Swain
#'   entry also reports `correction_factor`, `df_local` and `effective_n`.
#'   Unavailable CFI entries instead give `status = "unavailable"` and a
#'   `reason`; a baseline failure does not affect RMSEA or tests.
#'   With `profile_e20 = TRUE`, `profile$fit_indices$e20$rmsea_robust` and,
#'   if `cfi_robust = TRUE`, `profile$fit_indices$e20$cfi_robust` give the
#'   absolute e20 values when available. The `e20$rmsea` and (if requested)
#'   `e20$cfi` entries record `status = "ok"` with the value and joint target
#'   provenance, or `status = "unavailable"` with a `reason`. `e20$cfi$baseline`
#'   separately records baseline availability and, on success, the raw
#'   independence discrepancy, trace, and df.
#'   `fit_indices` is absent for `method = "md"` and for ordinary ML without
#'   an optional fit-index request.
#'   Under `"allow"`, only the unscaled `profile$likelihood_ratio_unrestricted`
#'   test is populated on success; it records affected clusters by endpoint, the
#'   nonpositive variance estimates, and nominal chi-square sensitivity tail
#'   areas, not a regular test. Negative LR differences within a small
#'   machine-precision tolerance scaled by the underlying sample size are
#'   treated as zero; a more negative difference gives a
#'   `likelihood_ratio_note` instead of a test. `trace` records accepted states;
#'   `diagnostics` contains loading summaries, final cluster diagnostics, and
#'   rejected trial reasons. Optional `lavaan_fits` contains conditional fits.
#'   With `configural_diagnostics = "yuan2005"`, `diagnostics$configural_yuan2005` is the
#'   selected Yuan 2005 configural table; `"yuan"` or `"yuan2015"` instead returns
#'   `diagnostics$configural_yuan2015` with the Yuan 2015 columns.
#'   Both tables have stored records and adjusted p-values
#'   preserved, but without the retained configural lavaan fits.
#'   Profile statuses include `finite_step`, `score_converged`, `maximum_steps`,
#'   `objective_stalled`, `line_search_failed`, `nuisance_not_converged`,
#'   `initial_inadmissible`, `initial_profile_failed`, and `no_usable_start`.
#'
#'   Underlying uncorrected discrepancies are used even when `x` contains
#'   Swain columns. Poor configural fit makes the metric comparison a conditional
#'   diagnostic. Cluster contributions are not independent local tests.
#' @export
cluster_metric <- function(x, marker = NULL, method = c("profile", "md"),
                           clusters = NULL, max_steps = 10L, control = list(),
                           return_lavaan = FALSE,
                           admissibility = c("require", "allow"),
                           configural_diagnostics = NULL,
                           metric_rmsea_swain = FALSE,
                           cfi_robust = FALSE, cfi_robust_swain = FALSE,
                           profile_e20 = FALSE, cluster_partial = NULL) {
    call <- match.call()
    cluster_partial <- .normalize_cluster_partial(cluster_partial)
    .reject_invariance_wrapper(x, "`x`")
    method <- match.arg(method)
    admissibility <- match.arg(admissibility)
    .validate_logical_flag(metric_rmsea_swain, "metric_rmsea_swain")
    .profile_validate_cfi(cfi_robust, cfi_robust_swain, method, "metric")
    .profile_validate_e20(profile_e20, method, "metric")
    if (metric_rmsea_swain && method != "profile") {
        stop("`metric_rmsea_swain = TRUE` requires `method = \"profile\"`.", call. = FALSE)
    }
    if (method != "profile" && admissibility != "require") {
        stop("`admissibility = \"allow\"` is available only with `method = \"profile\"`.", call. = FALSE)
    }
    if (!inherits(x, "cluster_fit")) stop("`x` must be a cluster_fit object.", call. = FALSE)
    .reject_fiml_sb_inference(x)
    if (!identical(attr(x, "constraint"), "none")) stop("`x` must contain independent configural fits (`constraint = \"none\").", call. = FALSE)
    x <- .select_cluster_rows(x, clusters)
    if (nrow(x) < 2L) stop("At least two selected clusters are required.", call. = FALSE)
    automatic_marker <- is.null(marker) && method == "profile"
    if (!automatic_marker &&
        (length(marker) != 1L || !is.character(marker) || is.na(marker) || !nzchar(marker))) {
        stop("`marker` must be one observed-indicator name (required for metric MD).",
             call. = FALSE)
    }
    if (!is.numeric(max_steps) || length(max_steps) != 1L || is.na(max_steps) || !is.finite(max_steps) || max_steps < 0 || max_steps > .Machine$integer.max || max_steps != floor(max_steps)) stop("`max_steps` must be a finite nonnegative integer.", call. = FALSE)
    if (!is.logical(return_lavaan) || length(return_lavaan) != 1L || is.na(return_lavaan)) stop("`return_lavaan` must be TRUE or FALSE.", call. = FALSE)
    if (isTRUE(return_lavaan) && method != "profile") stop("`return_lavaan = TRUE` is available only with `method = \"profile\"`.", call. = FALSE)
    configural_diagnostics <- .resolve_configural_diagnostics(configural_diagnostics)
    stored_diagnostics <- .invariance_configural_diagnostics(x, configural_diagnostics)
    controls <- .metric_control(control, metric_profile = method == "profile")
    if (length(cluster_partial) && length(controls$retry_markers)) {
        stop("Partial metric profiles do not support `control$retry_markers`.", call. = FALSE)
    }
    if (length(cluster_partial) && any(c(metric_rmsea_swain, cfi_robust, cfi_robust_swain, profile_e20))) {
        stop("Optional robust profile CFI, Swain, and e20 are unavailable for partial metric models.",
             call. = FALSE)
    }
    collected <- .metric_collect(x, marker, profile = method == "profile",
                                  admissibility = admissibility, allow_mlm = TRUE,
                                  cluster_partial = cluster_partial)
    summaries <- collected$summaries
    ids <- collected$ids
    marker <- summaries[[1L]]$marker
    covariance_mode <- collected$covariance_mode
    covariance_source <- if (identical(covariance_mode, "robust")) {
        "robust parameter covariance from lavaan vcov"
    } else {
        "model-based parameter covariance from lavaan vcov"
    }
    md <- .metric_md(summaries, covariance_source, optional = method == "profile")
    md_ratio <- md$ratios
    md$ratios <- NULL
    if (automatic_marker) {
        md <- list(status = "unavailable",
                   note = "Specify `marker` explicitly to report the marker-dependent MD Wald test.")
    }
    indicators <- c(marker, setdiff(collected$indicator_order, marker))
    result <- list(call = call, method = method, marker = marker,
        factor = summaries[[1]]$factor, indicators = indicators,
        cluster = ids, provenance = attr(x, "provenance"),
        common = list(md = if (!automatic_marker) md_ratio,
                      md_se = if (!automatic_marker && !is.null(md_ratio)) sqrt(diag(md$covariance)),
                      final = md_ratio,
                      source = if (!is.null(md_ratio)) {
                          if (automatic_marker) "automatic-marker loading-ratio MD start" else
                              "independent configural loading-ratio MD"
                      },
                      md_se_source = md$covariance_source),
        md = md,
        profile = list(status = "md_only", accepted_updates = 0L, evaluations = 0L),
        trace = data.frame(),
        diagnostics = list(loading_summaries = summaries,
                           covariance_mode = covariance_mode))
    if (automatic_marker) result$identification <- "automatic_marker"
    if (method == "profile") {
        if (length(setdiff(controls$retry_markers, indicators))) {
            stop("`control$retry_markers` must name observed indicators.", call. = FALSE)
        }
        profiling <- .metric_profile_attempts(md_ratio, summaries, x, max_steps, controls,
                                             admissibility, baseline = return_lavaan)
        result$common$final <- profiling$ratios
        if (is.null(md_ratio)) {
            selected <- profiling$summary$selected_attempt
            attempt <- if (!is.na(selected)) profiling$summary$attempts[[selected]] else NULL
            # An alternate start only becomes the reported source when the
            # selected attempt actually ran; a fully skipped cohort keeps the
            # generic median label rather than claiming an alternate start.
            result$common$source <- if (is.null(attempt) ||
                identical(unname(attempt$marker), unname(marker)) ||
                identical(attempt$source, "skipped")) {
                "median configural loading-ratio start"
            } else if (identical(attempt$source, "md")) {
                "alternate-marker configural loading-ratio MD"
            } else {
                "alternate-marker median configural loading-ratio start"
            }
        }
        result$common$final_se <- profiling$se
        result$common$profile_covariance <- profiling$covariance
        result$common$profile_uncertainty_source <- "inverse expected efficient profile information; model-based, not robust to misspecification"
        result$profile <- profiling$summary
        result$profile$score <- profiling$score
        result$profile$expected_profile_information <- profiling$information
        result$trace <- profiling$trace
        result$diagnostics$profile_failures <- profiling$failures
        result$diagnostics$profile_fit <- profiling$initial_failure
        result$diagnostics$cluster_profile <- profiling$cluster_diagnostics
        if (isTRUE(return_lavaan) && !is.null(profiling$fits)) result$lavaan_fits <- profiling$fits
        lr <- profiling$lr
        if (identical(covariance_mode, "robust")) {
            robust <- .metric_mlm_inference(x, summaries, profiling, admissibility, metric_rmsea_swain,
                                            cfi_robust, cfi_robust_swain, profile_e20)
            result$profile$likelihood_ratio_scaled <- robust$likelihood_ratio_scaled
            result$profile$fit_indices <- robust$fit_indices
            if (profile_e20) result$profile$e20_comparisons <- robust$e20_comparisons
            if (length(cluster_partial) && admissibility == "require" && !is.null(lr) &&
                !(isTRUE(profiling$summary$interior) &&
                  all(vapply(.stored_cluster_lavaan_fits(x)[ids], .profile_fit_interior, logical(1))))) {
                lr <- NULL
                profiling$lr_note <- "Nominal partial metric LR unavailable: a profile endpoint is not interior."
            }
            if (admissibility == "require" && !is.null(lr)) {
                lr <- list(statistic = lr$statistic, df = lr$df,
                           nominal_p_value = lr$p_value, nominal_log_p_value = lr$log_p_value,
                           inference = "nominal unscaled chi-square reference under MLM")
            }
        } else if (metric_rmsea_swain || cfi_robust || cfi_robust_swain) {
            indices <- .profile_cfi_unavailable("Robust CFI requires a verified MLM Wishart profile.",
                                                cfi_robust, cfi_robust_swain)
            if (metric_rmsea_swain) {
                indices$swain <- .profile_index_unavailable(
                    "Experimental Swain metric RMSEA requires a verified MLM Wishart profile.")
            }
            result$profile$fit_indices <- indices
        }
        if (profile_e20 && !identical(covariance_mode, "robust")) {
            result$profile <- .profile_attach_e20(result$profile, .profile_e20_unavailable(
                ids, "metric", "Profile e20 requires a verified raw-case MLM Wishart profile.",
                cfi_robust = cfi_robust))
        }
        # Name both slots even when NULL to prevent `$` partial matching.
        result$profile["likelihood_ratio"] <- list(if (admissibility == "require") lr)
        result$profile["likelihood_ratio_unrestricted"] <- list(if (admissibility == "allow") lr)
        if (!is.null(profiling$lr_note)) result$profile$likelihood_ratio_note <- profiling$lr_note
    }
    if (!is.null(stored_diagnostics)) {
        result$diagnostics[[paste0("configural_", configural_diagnostics)]] <- stored_diagnostics
    }
    class(result) <- "cluster_metric"
    if (length(cluster_partial)) result$cluster_partial <- cluster_partial
    result
}

.metric_md <- function(summaries, covariance_source, optional = FALSE) {
    compute <- function() {
        precision <- lapply(summaries, function(z) solve(z$covariance))
        md_cov <- solve(Reduce(`+`, precision))
        ratios <- drop(md_cov %*% Reduce(`+`, Map(function(w, z) w %*% z$ratios, precision, summaries)))
        ratios <- stats::setNames(ratios, names(summaries[[1]]$ratios))
        qj <- vapply(seq_along(summaries), function(j) {
            d <- summaries[[j]]$ratios - ratios
            drop(crossprod(d, precision[[j]] %*% d))
        }, numeric(1))
        q <- sum(qj)
        if (!is.finite(q) || any(!is.finite(ratios))) stop("Non-finite MD estimates.")
        df <- length(ratios) * (length(summaries) - 1L)
        list(ratios = ratios, Q = q, df = df,
             p_value = stats::pchisq(q, df, lower.tail = FALSE),
             log_p_value = stats::pchisq(q, df, lower.tail = FALSE, log.p = TRUE),
             covariance = md_cov, contributions = stats::setNames(qj, names(summaries)),
             inference = "asymptotic Wald/minimum-distance equality test",
             covariance_source = covariance_source)
    }
    if (!optional) return(compute())
    notes <- vapply(summaries, function(z) z$md_note %||% "", character(1))
    if (any(nzchar(notes))) return(list(status = "unavailable", note = notes[nzchar(notes)]))
    tryCatch(compute(), error = function(e) list(status = "unavailable", note = conditionMessage(e)))
}

#' Print a cluster_metric object
#'
#' @param x A `cluster_metric` object from [cluster_metric()].
#' @param ... Unused.
#' @return Invisibly returns `x`. Prints a header (method, marker, number of
#'   clusters), the MD Q test if available, and, for the profile method, the
#'   status, accepted updates, any unscaled, unrestricted, or MLM scaled LR, and
#'   requested robust CFI estimates or their unavailability.
#' @export
print.cluster_metric <- function(x, ...) {
    marker_label <- if (identical(x[["identification"]], "automatic_marker"))
        "method; automatic internal marker =" else "method; marker ="
    cat("<cluster_metric>", x$method, marker_label, x$marker,
        ";", length(x$cluster), "clusters\n")
    if (length(x[["cluster_partial"]])) {
        cat("Cluster-local loadings:", paste(x[["cluster_partial"]], collapse = ", "), "\n")
    }
    if (identical(x[["identification"]], "automatic_marker")) {
        cat("Loading-ratio MD Wald test not reported without an explicit marker.\n")
    } else if (identical(x$md$status, "unavailable")) {
        cat("Loading-ratio MD unavailable (see md$note).\n")
    } else {
        cat("Loading-ratio MD: Q =", format(x$md$Q), "on", x$md$df,
            "df; p =", format.pval(x$md$p_value), "\n")
    }
    if (x$method == "profile") cat("Profile status:", x$profile$status,
        "; accepted updates =", x$profile$accepted_updates, "\n")
    if (!is.null(x$profile$likelihood_ratio_note)) cat(x$profile$likelihood_ratio_note, "\n")
    lr <- x$profile[["likelihood_ratio"]]
    if (!is.null(lr)) {
        cat("Profile LR =", format(lr$statistic), "on", lr$df,
            if (is.null(lr$nominal_p_value)) "df; p =" else "df; nominal unscaled p =",
            format.pval(lr$nominal_p_value %||% lr$p_value), "\n")
    }
    lr <- x$profile[["likelihood_ratio_unrestricted"]]
    if (!is.null(lr)) cat("Unrestricted profile LR =", format(lr$statistic), "on", lr$df,
                          "df; nominal sensitivity p =", format.pval(lr$nominal_p_value), "\n")
    scaled <- x$profile[["likelihood_ratio_scaled"]]
    if (identical(scaled$status, "ok")) {
        cat("Joint Satorra-Bentler scaled LR =", format(scaled$statistic), "on", scaled$df,
            "df; p =", format.pval(scaled$p_value), "\n")
    } else if (!is.null(scaled)) {
        cat("Joint Satorra-Bentler scaled LR unavailable:", scaled$reason, "\n")
    }
    .profile_print_cfi(x$profile$fit_indices)
    invisible(x)
}

#' Summarize a cluster_metric object
#'
#' @param object A `cluster_metric` object from [cluster_metric()].
#' @param ... Unused.
#' @return The object, unchanged. The detailed content is accessible through
#'   its elements (`common`, `md`, `profile`, `diagnostics`).
#' @export
summary.cluster_metric <- function(object, ...) object

# Determine whether a retained configural fit supplies model-based or robust
# parameter covariance for minimum-distance inference. Ordinary ML keeps the existing
# expected-information/standard-error gate; robust aliases must expose the robust
# test and the matching robust covariance method.
.md_covariance_mode <- function(opts, id = NULL) {
    prefix <- if (is.null(id)) "" else paste0("Cluster '", id, "': ")
    if (!identical(opts$std.ov, FALSE)) {
        stop(prefix, "measurement invariance requires `std.ov = FALSE` (common observed units and origins).", call. = FALSE)
    }
    estimator <- opts$estimator.orig %||% opts$estimator
    if (identical(estimator, "ML")) {
        if (!identical(opts$likelihood, "wishart") ||
            !identical(opts$missing, "listwise") ||
            !identical(opts$se, "standard") ||
            any(opts$information != "expected") ||
            .is_scaled_estimator(opts)) {
            stop(
                prefix,
                "ordinary ML requires Wishart likelihood, listwise observations, ",
                "`se = \"standard\"`, expected information, and the standard test.",
                call. = FALSE
            )
        }
        return("model.based")
    }
    if (!estimator %in% .robust_estimators) {
        stop(
            prefix, "unsupported estimator '", estimator, "'. Robust MD supports ",
            paste(.robust_estimators, collapse = ", "), ".",
            call. = FALSE
        )
    }
    expected_test <- .robust_test_family(estimator)
    if (!identical(opts$estimator, "ML") || !identical(opts$categorical, FALSE)) {
        stop(prefix, "robust MD requires effective ML and continuous outcomes.", call. = FALSE)
    }
    tests <- opts$test %||% character()
    if (!expected_test %in% tests) {
        stop(
            prefix, "the robust test '", expected_test, "' is not available.",
            call. = FALSE
        )
    }
    if (identical(estimator, "MLR") && identical(opts$missing, "ml")) {
        if (!identical(opts$likelihood, "normal") ||
            !identical(opts$meanstructure, TRUE) ||
            !identical(opts$conditional.x, FALSE)) {
            stop(prefix, "MLR FIML MD requires normal likelihood, an unconditional model, ",
                 "and a mean structure.", call. = FALSE)
        }
        # The robust test and the parameter covariance are separate lavaan
        # calculations. Verify the actual sandwich, including options that
        # can override the nominal information setting.
        if (!identical(opts$se, "robust.huber.white") ||
            !identical(opts$information, rep("observed", 2L)) ||
            !identical(opts$observed.information, rep("hessian", 2L)) ||
            !(identical(opts$information.bread, "default") ||
              identical(opts$information.bread, "observed")) ||
            !identical(opts$information.meat, "first.order") ||
            !identical(opts$h1.information.meat, "structured") ||
            !identical(opts$information.meat.hc, "HC0")) {
            stop(prefix, "MLR FIML MD requires Huber-White covariance with observed ",
                 "Hessian bread and first-order HC0 meat.", call. = FALSE)
        }
        return("robust")
    }
    if (!identical(opts$missing, "listwise")) {
        stop(prefix, "robust MD requires listwise handling or MLR with `missing = \"ml\"`.",
             call. = FALSE)
    }
    if (!is.character(opts$likelihood) || length(opts$likelihood) != 1L ||
        !opts$likelihood %in% c("normal", "wishart")) {
        stop(prefix, "unknown likelihood convention.", call. = FALSE)
    }
    if (identical(estimator, "MLR")) {
        if (!identical(opts$se, "robust.huber.white") ||
            any(opts$information != "observed")) {
            stop(
                prefix, "MLR MD requires `se = \"robust.huber.white\"` and ",
                "observed information.",
                call. = FALSE
            )
        }
    } else {
        if (!identical(opts$se, "robust.sem") ||
            any(opts$information != "expected")) {
            stop(
                prefix, "robust MD requires `se = \"robust.sem\"` and ",
                "expected information.",
                call. = FALSE
            )
        }
    }
    "robust"
}

# Validate retained configural fits and build the per-cluster loading-ratio
# summaries shared by metric and scalar MD and profiling. No refits happen here.
.metric_collect <- function(x, marker, profile = FALSE, admissibility = "require",
                            verify_endpoint = profile, allow_mlm = FALSE,
                            optional_mlm_covariance = FALSE,
                            cluster_partial = character()) {
    fits <- .stored_cluster_lavaan_fits(x)
    if (is.null(fits)) {
        stop(
            "No stored lavaan fits. Refit with `return_lavaan = TRUE` and ",
            "retain the parameter covariance (`store.vcov = TRUE`).",
            call. = FALSE
        )
    }
    ids <- .pool_cluster_ids(x)
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
        stop("Cluster IDs must be unique and non-missing; each selected fit can contribute only once.", call. = FALSE)
    }
    if (any(!ids %in% names(fits))) {
        stop("Stored lavaan fits do not cover every selected cluster.", call. = FALSE)
    }
    indicator_order <- NULL
    covariance_mode <- NULL
    robust_signature <- NULL
    summaries <- lapply(seq_along(ids), function(i) {
        id <- ids[i]
        fit <- fits[[id]]
        if (inherits(fit, "lavaan")) {
            underidentified <- .negative_standard_df_note(fit)
            if (!is.null(underidentified)) {
                stop("Cluster '", id, "': ", underidentified, call. = FALSE)
            }
        }
        if (!inherits(fit, "lavaan") || !isTRUE(lavaan::lavInspect(fit, "converged"))) {
            if (admissibility == "require") {
                stop("Cluster '", id, "' is not a converged admissible lavaan fit.", call. = FALSE)
            }
            stop("Cluster '", id, "' is not a converged lavaan fit.", call. = FALSE)
        }
        row_admissible <- if ("admissible" %in% names(x)) x$admissible[i] else TRUE
        post_check <- tryCatch(suppressWarnings(lavaan::lavInspect(fit, "post.check")),
                               error = function(e) NA)
        if (admissibility == "require" && !(isTRUE(row_admissible) && isTRUE(post_check))) {
            stop("Cluster '", id, "' is not a converged admissible lavaan fit.", call. = FALSE)
        }
        opts <- lavaan::lavInspect(fit, "options")
        if (fit@Data@ngroups != 1L || fit@Data@nlevels != 1L) {
            stop("Only single-group single-level configural fits are supported.", call. = FALSE)
        }
        if (.lavaan_has_sampling_weights(fit)) {
            stop("Sampling weights are unsupported in cluster '", id, "'.", call. = FALSE)
        }
        mlm_wishart <- allow_mlm && identical(opts$estimator.orig %||% opts$estimator, "MLM") &&
            identical(opts$likelihood, "wishart")
        use_profile <- profile || (optional_mlm_covariance && mlm_wishart)
        mode <- if (use_profile) {
            .metric_profile_options(opts, id, allow_mlm = allow_mlm)
        } else {
            .md_covariance_mode(opts, id)
        }
        if (is.null(covariance_mode)) {
            covariance_mode <<- mode
        } else if (!identical(covariance_mode, mode)) {
            stop(
                "Selected clusters mix model-based and robust parameter covariance; ",
                "MD inference requires one homogeneous covariance configuration.",
                call. = FALSE
            )
        }
        if (identical(mode, "robust")) {
            if (identical(opts$missing, "ml") && !identical(fit@Data@data.type, "full")) {
                stop("Cluster '", id, "': MLR FIML MD requires a fit to raw observations.",
                     call. = FALSE)
            }
            signature <- list(
                estimator = opts$estimator.orig %||% opts$estimator,
                test = sort(unique(.comparable_lavaan_tests(
                    opts$test, opts$standard.test, opts$scaled.test)), na.last = TRUE),
                likelihood = opts$likelihood,
                missing = opts$missing,
                # A scalar MLM profile can proceed without MD covariance.
                # Keep comparing estimator and test settings; only the SE
                # option is irrelevant to the distributed fit and SB trace.
                se = if (!(optional_mlm_covariance && mlm_wishart)) opts$se,
                information = opts$information,
                observed.information = opts$observed.information,
                h1.information = opts$h1.information,
                information.meat = opts$information.meat
            )
            if (is.null(robust_signature)) {
                robust_signature <<- signature
            } else if (!identical(robust_signature, signature)) {
                stop(
                    "Cluster '", id, "' has a different robust estimator, test, likelihood, ",
                    "missing-data mode, or covariance configuration; ",
                    "MD inference requires one homogeneous covariance configuration.",
                    call. = FALSE
                )
            }
        }
        pt <- lavaan::parTable(fit)
        load_rows <- which(pt$op == "=~")
        if ("efa" %in% names(pt) && any(!is.na(pt$efa[load_rows]) & nzchar(pt$efa[load_rows]))) {
            stop("EFA models are unsupported in cluster '", id, "'.", call. = FALSE)
        }
        if (!identical(opts$bounds, "none") ||
            any(vapply(intersect(c("lower", "upper"), names(pt)), function(nm) {
                any(is.finite(pt[[nm]][pt$free > 0L]))
            }, logical(1)))) {
            stop("Parameter bounds are unsupported in cluster '", id, "'; conditional refits must use the same unbounded parameter space.", call. = FALSE)
        }
        if (length(unique(pt$lhs[load_rows])) != 1L || length(load_rows) < 2L) {
            stop("Only identified single-factor CFA configural fits are supported.", call. = FALSE)
        }
        factor <- unique(pt$lhs[load_rows])
        vars <- pt$rhs[load_rows]
        if (anyDuplicated(vars) || (!is.null(marker) && !marker %in% vars)) {
            stop("The same indicator structure including `marker` is required in every cluster.", call. = FALSE)
        }
        if (any(pt$op == "~") ||
            any(pt$op == "~~" & pt$lhs %in% vars & pt$rhs %in% vars & pt$lhs == pt$rhs & pt$free == 0L)) {
            stop("Structural regressions and fixed residual variances are unsupported.", call. = FALSE)
        }
        observed <- lavaan::lavNames(fit, type = "ov")
        if (!setequal(observed, vars)) {
            extra <- setdiff(observed, vars)
            missing <- setdiff(vars, observed)
            detail <- c(
                if (length(extra)) paste0("extra: ", paste(extra, collapse = ", ")),
                if (length(missing)) paste0("missing: ", paste(missing, collapse = ", "))
            )
            stop(
                "The model's observed variables must be exactly the factor indicators in cluster '",
                id, "' (", paste(detail, collapse = "; "), ").",
                call. = FALSE
            )
        }
        covariance_rows <- which(pt$op == "~~")
        supported_covariance <- (pt$lhs[covariance_rows] %in% vars & pt$rhs[covariance_rows] %in% vars) |
            (pt$lhs[covariance_rows] == factor & pt$rhs[covariance_rows] == factor)
        if (any(!supported_covariance)) {
            bad <- covariance_rows[!supported_covariance]
            terms <- paste(pt$lhs[bad], pt$op[bad], pt$rhs[bad])
            stop(
                "Unsupported covariance term(s) in cluster '", id, "': ",
                paste(terms, collapse = ", "),
                ". Only indicator residual covariances and the factor variance are supported.",
                call. = FALSE
            )
        }
        unsupported_ops <- setdiff(unique(pt$op), c("=~", "~~", "~1", "~", "==", "<", ">"))
        if (length(unsupported_ops)) {
            stop("Unsupported model operator(s) in cluster '", id, "': ", paste(unsupported_ops, collapse = ", "), ".", call. = FALSE)
        }
        relevant_rows <- c(
            load_rows,
            which(pt$op == "~~" & pt$lhs %in% c(vars, factor) & pt$rhs %in% c(vars, factor)),
            which(pt$op == "~1" & pt$lhs %in% c(vars, factor))
        )
        relevant_constraints <- pt$label[relevant_rows]
        relevant_constraints <- relevant_constraints[!is.na(relevant_constraints) & nzchar(relevant_constraints)]
        relevant_free <- pt$free[relevant_rows]
        relevant_free <- relevant_free[relevant_free > 0L]
        if (anyDuplicated(relevant_constraints) || anyDuplicated(relevant_free) ||
            any(pt$op %in% c("==", "<", ">"))) {
            stop("Additional parameter equality or inequality constraints are unsupported.", call. = FALSE)
        }
        if (is.null(indicator_order)) indicator_order <<- vars
        canonical_vars <- indicator_order
        rows <- load_rows[match(canonical_vars, pt$rhs[load_rows])]
        if (anyNA(rows)) stop("Selected fits have differing indicator structures.", call. = FALSE)
        partial_items <- if (length(cluster_partial)) {
            pt$rhs[.cluster_partial_rows(pt, cluster_partial, marker)]
        } else character()
        fixed_loadings <- canonical_vars[pt$free[rows] == 0L]
        factor_variance <- which(pt$op == "~~" & pt$lhs == factor & pt$rhs == factor)
        if (length(factor_variance) != 1L || length(fixed_loadings) > 1L ||
            (length(fixed_loadings) == 1L) == (pt$free[factor_variance] == 0L) ||
            (pt$free[factor_variance] == 0L && (!is.finite(pt$est[factor_variance]) || pt$est[factor_variance] <= 0)) ||
            (length(fixed_loadings) == 1L && abs(pt$est[rows[pt$free[rows] == 0L]]) < sqrt(.Machine$double.eps))) {
            stop("Unsupported factor identification: use either one fixed nonzero loading with free factor variance or free loadings with one fixed positive factor variance.", call. = FALSE)
        }
        lambda <- stats::setNames(pt$est[rows], canonical_vars)
        residual_var_rows <- which(pt$op == "~~" & pt$lhs == pt$rhs & pt$lhs %in% canonical_vars)
        residual_vars <- pt$lhs[residual_var_rows]
        if (!setequal(residual_vars, canonical_vars) || any(pt$free[residual_var_rows] == 0L)) {
            stop("Every observed residual variance must be freely estimated in cluster '", id, "'.", call. = FALSE)
        }
        residual_pairs <- pt[pt$op == "~~" & pt$lhs != pt$rhs & pt$lhs %in% canonical_vars & pt$rhs %in% canonical_vars, c("lhs", "rhs", "free"), drop = FALSE]
        if (nrow(residual_pairs) && any(residual_pairs$free == 0L)) {
            stop("Residual covariances must be freely estimated in cluster '", id, "'.", call. = FALSE)
        }
        pair_keys <- if (nrow(residual_pairs)) sort(apply(residual_pairs[, c("lhs", "rhs"), drop = FALSE], 1L, function(pair) paste(sort(pair), collapse = "~~"))) else character()
        observed_intercepts <- pt[pt$op == "~1" & pt$lhs %in% canonical_vars, , drop = FALSE]
        factor_intercepts <- pt[pt$op == "~1" & pt$lhs == factor, , drop = FALSE]
        mean_structure <- nrow(observed_intercepts) > 0L
        if (mean_structure && (!setequal(observed_intercepts$lhs, canonical_vars) || any(observed_intercepts$free == 0L))) {
            stop("Observed intercepts must be freely estimated for all indicators when a mean structure is used.", call. = FALSE)
        }
        if (nrow(factor_intercepts) && (any(factor_intercepts$free > 0L) || any(abs(factor_intercepts$est) > 1e-10))) {
            stop("Factor means must be fixed to zero.", call. = FALSE)
        }
        residual_pair_names <- if (nrow(residual_pairs)) {
            lapply(seq_len(nrow(residual_pairs)), function(k) as.character(residual_pairs[k, c("lhs", "rhs")]))
        } else {
            list()
        }
        # MD uses estimates and their parameter covariance, not sample moments.
        moments <- NULL
        profile_inputs <- if (verify_endpoint &&
            (use_profile || identical(mode, "model.based") || mlm_wishart)) {
            if (!use_profile) .metric_profile_options(opts, id, allow_mlm = allow_mlm)
            sampstat <- lavaan::lavInspect(fit, "sampstat")
            sample_cov <- sampstat$cov[canonical_vars, canonical_vars, drop = FALSE]
            n_obs <- as.numeric(lavaan::lavInspect(fit, "nobs"))[1]
            sample_mean <- if (mean_structure) sampstat$mean[canonical_vars] else NULL
            if (!is.finite(n_obs) || n_obs < 2 || any(!is.finite(sample_cov)) ||
                (mean_structure && (is.null(sample_mean) || any(!is.finite(sample_mean))))) {
                stop("Usable retained sample moments are unavailable for cluster '", id, "'.", call. = FALSE)
            }
            moments <- list(covariance = sample_cov, mean = sample_mean, n = n_obs,
                            log_determinant = .metric_logdet(sample_cov))
            row_note <- x[["admissibility_note"]][i]
            # The moment and separate raw fitters report a failed post-check
            # ahead of unavailable core statistics if both checks fail.
            if (admissibility == "allow" && !isTRUE(row_admissible) &&
                identical(row_note, "lavaan post-check failed.")) {
                df <- x[["df"]][i]
                p <- x[["pvalue"]][i]
                if (!isTRUE(is.finite(x[["chisq"]][i]) && is.finite(df) &&
                            (is.finite(p) || (df == 0 && is.na(p))))) {
                    row_note <- "Core fit statistics are unavailable."
                }
            }
            .metric_configural_endpoint(fit, opts, pt, moments, canonical_vars, id,
                                        post_check, row_admissible, row_note, admissibility)
        }
        load_cov <- function() {
            if (use_profile) {
                if (!profile_inputs$admissible) stop("Configural fit is not admissible for MD.")
                .md_covariance_mode(opts, id)
            }
            .metric_loading_covariance(fit, pt, rows, canonical_vars, id)
        }
        covload <- if (use_profile) tryCatch(load_cov(), error = identity) else load_cov()
        if (use_profile) {
            profile_inputs["loading_covariance"] <- list(if (!inherits(covload, "error")) covload)
            profile_inputs$loading_covariance_note <- if (inherits(covload, "error")) conditionMessage(covload)
        }
        c(list(
            ratio_inputs = list(covload = covload, optional = use_profile,
                                partial_items = partial_items),
            loadings = lambda, factor = factor, indicators = canonical_vars,
            residual_pairs = pair_keys, residual_pair_names = residual_pair_names,
            mean_structure = mean_structure, moments = moments, covariance_mode = mode
        ), profile_inputs)
    })
    names(summaries) <- ids
    compatible <- vapply(summaries, function(z) {
        identical(z$factor, summaries[[1]]$factor) &&
            identical(z$indicators, summaries[[1]]$indicators) &&
            identical(z$residual_pairs, summaries[[1]]$residual_pairs) &&
            identical(z$mean_structure, summaries[[1]]$mean_structure)
    }, logical(1))
    if (!all(compatible)) {
        stop("Selected fits have differing indicator, residual-covariance, or mean structures.", call. = FALSE)
    }
    if (is.null(marker)) {
        marker <- .metric_choose_marker(
            lapply(summaries, `[[`, "loadings"),
            setdiff(indicator_order, summaries[[1L]]$ratio_inputs$partial_items)
        )
    }
    summaries <- Map(function(z, id) {
        inputs <- z$ratio_inputs
        z$ratio_inputs <- NULL
        z$loadings <- z$loadings[c(marker, setdiff(indicator_order, marker))]
        # Preserve the existing marker-coordinate summary and diagnostics.
        z <- append(z, list(marker = marker), after = match("moments", names(z)))
        c(.metric_ratio_summary(z$loadings, inputs$covload, marker, id,
                                optional = inputs$optional, exclude = inputs$partial_items),
          if (length(inputs$partial_items)) list(partial_items = inputs$partial_items), z)
    }, summaries, ids)
    list(
        summaries = summaries, ids = ids,
        covariance_mode = covariance_mode,
        indicator_order = indicator_order
    )
}

.metric_choose_marker <- function(loadings, shared) {
    if (length(shared) < 2L) {
        stop("`cluster_partial` must leave at least two shared loadings with `marker = NULL`; ",
             "use a configural model instead.", call. = FALSE)
    }
    strength <- lapply(loadings, function(lambda) {
        a <- abs(lambda[shared])
        relative <- a / max(abs(lambda))
        # Use the same numerical floor as the loading-ratio calculations.
        relative[!is.finite(relative) | !is.finite(a) | a < sqrt(.Machine$double.eps)] <- -Inf
        relative
    })
    weakest <- Reduce(pmin, strength)
    if (!any(is.finite(weakest))) {
        stop("No shared indicator has a numerically nonzero loading in every selected cluster; ",
             "cannot select an internal marker.", call. = FALSE)
    }
    shared[which.max(weakest)]
}

.metric_loading_covariance <- function(fit, pt, rows, vars, id) {
    vc <- tryCatch(lavaan::lavInspect(fit, "vcov"), error = function(e) NULL)
    if (is.null(vc)) {
        stop("Parameter covariance is unavailable for cluster '", id, "'. ",
             "Retain `store.vcov = TRUE`.", call. = FALSE)
    }
    .md_validate_vcov(vc, pt, id, names(lavaan::coef(fit)))
    free <- pt$free[rows]
    out <- matrix(0, length(rows), length(rows), dimnames = list(vars, vars))
    active <- which(free > 0L)
    if (length(active)) out[active, active] <- vc[free[active], free[active], drop = FALSE]
    out
}

.metric_ratios <- function(lambda, marker) {
    denom <- lambda[[marker]]
    if (!is.finite(denom) || abs(denom) < sqrt(.Machine$double.eps)) return(NULL)
    ratios <- lambda[names(lambda) != marker] / denom
    if (all(is.finite(ratios))) ratios else NULL
}

.metric_ratio_summary <- function(lambda, covload, marker, id, optional = FALSE,
                                  exclude = character()) {
    # Subsetting before the delta method obtains the marginal covariance of
    # the shared ratios, not the covariance conditional on local loadings.
    lambda <- lambda[!names(lambda) %in% exclude]
    compute <- function() {
        if (inherits(covload, "error")) stop(covload)
        ratio <- .metric_ratios(lambda, marker)
        if (is.null(ratio)) {
            stop("Marker loading is zero or numerically weak in cluster '", id, "'.", call. = FALSE)
        }
        ord <- c(marker, names(ratio))
        jac <- cbind(-lambda[names(ratio)] / lambda[[marker]]^2,
                     diag(1 / lambda[[marker]], length(ratio)))
        v <- jac %*% covload[ord, ord, drop = FALSE] %*% t(jac)
        dimnames(v) <- list(names(ratio), names(ratio))
        if (any(!is.finite(v)) || inherits(try(chol(v), silent = TRUE), "try-error")) {
            stop("Loading-ratio covariance is not positive definite for cluster '", id, "'.", call. = FALSE)
        }
        list(ratios = ratio, covariance = v)
    }
    if (!optional) return(compute())
    tryCatch(compute(), error = function(e) {
        list(ratios = .metric_ratios(lambda, marker), covariance = NULL, md_note = conditionMessage(e))
    })
}

# Verify the free-index contract before extracting any covariance block. The
# full covariance may be singular under identification; transformed blocks
# must be positive definite, as checked by each estimator.
.md_validate_vcov <- function(vc, pt, id, parameter_names = NULL) {
    free <- sort(unique(pt$free[pt$free > 0L]))
    if (!is.matrix(vc) || !is.numeric(vc) ||
        !identical(dim(vc), rep(length(free), 2L)) ||
        !identical(as.integer(free), seq_along(free)) ||
        any(!is.finite(vc)) || !isSymmetric(unname(vc), tol = 1e-8) ||
        (!is.null(parameter_names) &&
         (!identical(rownames(vc), parameter_names) ||
          !identical(colnames(vc), parameter_names)))) {
        stop("Invalid parameter covariance dimensions, free-parameter alignment, finiteness or symmetry for cluster '",
             id, "'.", call. = FALSE)
    }
    invisible(NULL)
}
