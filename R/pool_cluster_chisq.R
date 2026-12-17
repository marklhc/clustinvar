#' Pool Cluster-Level Chi-Square Statistics into an Omnibus Test
#'
#' Combines cluster-specific chi-square test statistics into a single omnibus
#' test, handling both scaled (robust) and unscaled estimators.
#'
#' @param cluster_results A `cluster_fit` or `cluster_lrt` object, or a data frame
#'   containing per-cluster chi-square and degrees-of-freedom columns.
#' @param use_swain A single `TRUE` or `FALSE`. If `TRUE` (default), pool the corresponding
#'   `.swain` column for the selected chi-square family when present.
#'   Degrees of freedom are unaffected by the Swain correction and come from
#'   the base `df`/`df.scaled` column. If `FALSE`, pool the uncorrected base
#'   column when present. If `TRUE` but the selected `.swain` column is absent,
#'   fall back to the uncorrected base column, with a warning for SB-FIML
#'   results. If `FALSE` and only the corrected column exists, `cluster_lrt`
#'   pooling errors; `cluster_fit` and plain data-frame pooling warn and use
#'   the corrected column. If a selected `.swain` column is partly usable,
#'   unavailable corrections are not replaced with base statistics. Omitting
#'   clusters that have otherwise usable base statistics is reported (see
#'   Details). An entirely unusable selected `.swain` column is an error.
#' @param chisq_col Character. Name of the base chi-square column to pool
#'   from. One of `"chisq"` (unscaled ML), `"chisq.scaled"` (e.g., MLR),
#'   or `"chisq.sb.fiml"` (custom SB-FIML). The corresponding `.swain`
#'   column is used when available and `use_swain = TRUE`. Use
#'   `use_swain = FALSE` with `"chisq.yuan2005"` to pool Yuan 2005 or
#'   `"chisq.sb.fiml.yuan2005"` for its custom SB-FIML sensitivity statistic.
#'   With `use_swain = FALSE`, select `"chisq.yuan2015"`, `"chisq.scaled.yuan2015"`, or
#'   `"chisq.sb.fiml.yuan2015"` for verified Yuan 2015 statistics. The pooled
#'   p-value is nominal; the scaled option is heuristic and retains the
#'   legacy exclusions for MLMV and MLMVS. RMSEA for incomplete FIML and
#'   custom SB-FIML is descriptive.
#'   Verified, finite Yuan 2015 statistics from structurally inadmissible fits
#'   are included with an extrapolation note. The calibration study excluded
#'   inadmissible fits and does not validate this extension. Use
#'   [filter_clusters()] before pooling to require structural admissibility.
#'   With `use_swain = FALSE`, select `"chisq.scaled.yuan2017"` or
#'   `"chisq.sb.fiml.yuan2017"` for the verified Yuan, Yang, and Jiang (2017)
#'   `e20` corrected statistics. Pooling sums the corrected per-cluster
#'   statistics directly and reports a nominal chi-square reference tail; it is
#'   exploratory and not a calibrated joint test. Clusters with unavailable
#'   `e20` statistics are omitted and reported, and contributors outside the
#'   Table 2 calibration ranges are flagged as extrapolations.
#'   For all corrections, unusable corrected statistics are omitted rather
#'   than replaced by base statistics. The research-only inputs
#'   `"chisq.bartlett"`, `"chisq.scaled.yuan2005"`, and `"chisq.scaled.bartlett"`
#'   also require `use_swain = FALSE`; scaled inputs still use the legacy
#'   scaled reweighting. Defaults to `NULL`,
#'   which auto-detects the column from the `chisq_family` attribute
#'   (backward compatible). Use `"chisq"` to pool the raw ML statistic.
#'
#' @details For `chisq_col = "chisq.sb.fiml"`, pooling sums the available
#'   corrected statistics directly (no scaling-factor reweighting) and
#'   uses the sum of their degrees of freedom. It is supported only for
#'   configural (`constraint = "none"`) results, or for constraint levels that
#'   reuse no estimated parameters (`n_constrained = 0`): the reused reference
#'   estimates of a constrained fit are not a joint maximum, so subtracting
#'   `n_constrained` would not give a valid reference distribution. The same
#'   restriction applies to data frames that retain the reused parameter count.
#'   RMSEA uses the same
#'   multigroup convention as the other test families: one group per
#'   contributing cluster and retained `N` under the normal likelihood.
#'   Pooling is descriptive. The `p.value` and any Swain-adjusted p-value
#'   are nominal reference tail areas, not calibrated joint tests of
#'   configural fit or invariance; the result carries a `p_value_note`
#'   attribute recording this. RMSEA confidence intervals and matching
#'   baseline/robust indices are not available for this family. The
#'   `"chisq.sb.fiml.yuan2005"` variant likewise sums the selected statistics
#'   and is restricted to independent configural fits wherever the
#'   constraint is known. Its reference tail area and descriptive RMSEA
#'   are labeled as empirical sensitivity results using retained sample
#'   sizes, even when all observations are complete.
#'
#'   `"chisq.scaled.yuan2017"` and `"chisq.sb.fiml.yuan2017"` pool the
#'   verified per-cluster Yuan 2017 `e20` corrected statistics by direct
#'   summation, using `df.scaled` or `df` respectively. The pooled
#'   `scaling.factor` is `NA` even for the scaled Wishart family because the
#'   corrected statistics are summed directly. The reference tail area is a
#'   nominal chi-square approximation based on the per-cluster calibration,
#'   not a validated joint test. Every selected row without a usable correction
#'   (for example, inadmissible fits, incomplete SB-FIML retained data, or an
#'   unavailable base statistic) is omitted and reported in `yuan2017_omitted`,
#'   with reason counts in its `reasons` element. Included clusters outside
#'   the Table 2 calibration ranges are listed in `yuan2017_extrapolated`.
#'   Ordinary pooled CFI/TLI and scaled Yuan 2017 indices are not defined for the
#'   e20-corrected target, and RMSEA confidence intervals are unavailable.
#'   For Wishart MLM fits only, the experimental target-only
#'   `"rmsea.robust.yuan2017"`, `"cfi.robust.yuan2017"`, and
#'   `"tli.robust.yuan2017"` indices are available: the target uses the
#'   e20 robust excess and the independence baseline uses raw baseline
#'   statistics with their own Satorra-Bentler scaling factors, matching the
#'   pooled Yuan 2015 robust convention. They are not available for SB-FIML.
#'   Pooling requires independent configural (`constraint = "none"`,
#'   `n_constrained = 0`) fits. The input must retain the corrected statistic,
#'   its df column, `n_j`, the base statistic, scaling factor, factor column,
#'   likelihood metadata, and the keyed `yuan2017_records` attribute; the
#'   `admissible` column is checked when present and may be projected out like
#'   Yuan 2015 records.
#' @param fit_indices Character or NULL. Optional pooled fit indices to compute.
#'   Yuan 2017 scaled indices (`rmsea.scaled.yuan2017`, `cfi.scaled.yuan2017`)
#'   remain local per-cluster diagnostics and cannot be pooled. When pooling a
#'   Yuan 2017-corrected statistic, ordinary target-dependent pooled indices
#'   return `NA` with a diagnostic; `"srmr.rms"` and the experimental
#'   target-only `"rmsea.robust.yuan2017"`, `"cfi.robust.yuan2017"`, and
#'   `"tli.robust.yuan2017"` (Wishart MLM only) are supported.
#'   Supported names: `"cfi"` and `"tli"` (computed from pooled target and
#'   baseline totals, honoring the `use_swain` selection with a separate,
#'   model-specific baseline factor for Swain or Yuan 2015), and `"srmr.rms"` (a sample-size-weighted
#'   RMS summary of per-cluster SRMR). `"rmsea.robust"`, `"cfi.robust"`, and
#'   `"tli.robust"` are available for the conservative supported provenance
#'   table; unsupported cases produce `NA` with a diagnostic.
#'   `"rmsea.robust.swain"` and `"cfi.robust.swain"` are experimental options
#'   for that same provenance when a Swain-corrected target is actually
#'   pooled (see Details). `"cfi.yuan2005"` and `"tli.yuan2005"` are experimental
#'   target-only alternatives for complete/listwise ordinary ML fits.
#'   `"rmsea.robust.yuan2015"`, `"cfi.robust.yuan2015"`, and
#'   `"tli.robust.yuan2015"` use the same experimental target-only method as
#'   the robust-plus-Swain indices, with a Yuan 2015 target instead. These
#'   indices are heuristic; use a corrected raw or scaled target and retain
#'   the corresponding robust scaling and baseline inputs.
#'   `cluster_lrt` objects accept only
#'   `"rmsea.diff.multigroup"` (multigroup RMSEA-D; see Details).
#' @param rmsea_ci Logical. If `TRUE`, request approximate noncentral-
#'   chi-square confidence limits for pooled RMSEA. Supported only for
#'   configural, unscaled standard ML fits with complete continuous data
#'   and fitting provenance. Supported selections are uncorrected
#'   `"chisq"` or corrected `"chisq.yuan2005"`/`"chisq.yuan2015"`/`"chisq.bartlett"`,
#'   with `use_swain = FALSE`. For FIML, limits are available only when
#'   pooling ordinary `"chisq.yuan2005"` or `"chisq.yuan2015"` and all contributors are verified
#'   complete before any case removal. No interval is validated for
#'   incomplete FIML, custom SB-FIML, or Yuan 2017 pooling. Defaults to `FALSE`.
#' @param conf_level Confidence level for the optional pooled RMSEA interval.
#'   Defaults to `0.90`.
#' @param clusters Optional character or numeric vector of cluster IDs to
#'   consider. IDs are matched exactly after character conversion; duplicates
#'   are ignored and input row order is retained. Unknown IDs are an error.
#'   A column subset that retains the `cluster_fit` or `cluster_lrt` class can
#'   use retained IDs even without a `cluster` column. A plain data frame
#'   (including one made with `as.data.frame()`) needs an explicit `cluster`
#'   column for selection.
#' @param pooling Pooling algorithm: `"legacy"` (default) or experimental
#'   `"satterthwaite"`. The latter is an MLMVS moment-matched global test that
#'   sums the per-cluster trace moments and uses a Satterthwaite fractional-df
#'   reference; it requires configural, independently fitted, admissible ML/MLMVS
#'   clusters with verified complete continuous data and unbounded parameter
#'   spaces, unrounded trace components, `chisq_col = "chisq.scaled"`, and
#'   `use_swain = FALSE`. Its global
#'   chi-square reference is approximate (see Details).
#' @param ... Additional arguments (not used).
#'
#' @details
#' When per-cluster fits use the Wishart likelihood (`likelihood = "wishart"`
#' in [cluster_fit()]), the unscaled `chisq` column holds the (N-1)-based
#' chi-square, which is the correct reference for testing a single cluster's
#' covariance structure. Pooling with `chisq_col = "chisq"` produces the
#' (N-1) Wishart omnibus test. By contrast, `chisq_col = "chisq.scaled"` (or
#' the default auto-detect for MLR fits) pools the scaled (MLR) omnibus.
#'
#' Note: with `use_swain = TRUE` (default), each per-cluster chi-square is
#' shrunk by the Swain factor before summing, so the pooled statistic is
#' smaller than the corresponding uncorrected statistic. Both versions use an
#' approximate chi-square reference distribution; disabling Swain correction
#' does not make the test exact in finite samples.
#'
#' The chi-square family and the Swain correction are two independent choices.
#' `chisq_col` selects the base family: `"chisq"` (unscaled/ML, the (N-1)
#' Wishart statistic under the default likelihood) or `"chisq.scaled"` (robust,
#' e.g. MLR). `use_swain` then selects, *within the chosen family*, whether to
#' pool the Swain-corrected column (`"chisq.swain"` or `"chisq.scaled.swain"`)
#' or the uncorrected base column. Each family's Swain-corrected column is
#' corrected using that family's own degrees of freedom (the raw family's
#' `chisq.swain` is computed from the raw `df`, not the scaled family's
#' scaled-df `c.swain` factor), so `chisq_col = "chisq"` can pool the raw family
#' under the fitted likelihood convention even when the active family is
#' scaled. The raw family is not robust-scaled; it is an ordinary chi-square
#' omnibus and not a substitute for a robust test. With `use_swain = FALSE` it
#' pools the uncorrected raw statistics, and with `use_swain = TRUE` the
#' per-cluster raw-df Swain-corrected `chisq.swain` column. Toggling
#' `use_swain` does not change the family.
#' Verified saturated configural ordinary-ML fits contribute zero chi-square
#' and df to Swain-corrected absolute-fit pooling, with no local Swain factor,
#' p-value, or RMSEA. Only roundoff of up to 100 times machine epsilon times
#' the number of observed variables and the effective cluster size is treated
#' as zero. Retained blocks count toward the pooled cluster count and sample
#' size and can contribute their matching baseline statistics to CFI/TLI.
#' When all retained blocks are saturated, pooled p-value and RMSEA are
#' undefined. Unverified zero-df rows without a correction remain omitted.
#' Yuan 2005 pooling likewise retains zero-df rows only when a saturated configural
#' fit was verified and recorded. Unavailable Yuan 2005 corrections are omitted
#' rather than replaced with uncorrected statistics. If any contributor
#' to ordinary `"chisq.yuan2005"` pooling used incomplete FIML, both the
#' pooled nominal p-value and descriptive RMSEA are labeled empirical
#' sensitivity results, including for configural fits. The attributes
#' `yuan2005_contributor_modes` and `yuan2005_sensitivity_clusters` identify
#' the actual contributing modes and sensitivity cluster IDs.
#' Per-cluster Swain calculations can use fractional MLMVS df; neither that
#' application nor the extension to robust-adjusted tests has been separately
#' validated. Use MLMVS without Swain for robust inference. This does not
#' make MLMVS eligible for legacy scaled pooling.
#'
#' Pooling requires finite, nonnegative chi-square and df values. Scaled pooling
#' also requires finite, positive `chisq.scaling.factor` values, except for
#' saturated clusters with zero chi-square and df. Legacy scaled pooling,
#' including `"chisq.scaled.yuan2015"`, is unavailable for
#' scaled-and-shifted (`"MLMV"`) and mean/variance-adjusted (`"MLMVS"`)
#' tests when identified by stored provenance, robust-test metadata, or retained
#' lavaan fits. For MLMV, multiplication by the scaling factor does not recover
#' raw T because of the shift. MLMVS is unshifted and multiplication does recover
#' raw T, but legacy df-weighted rescaling does not generally preserve its
#' mean/variance match. For a robust configural cohort, the exploratory
#' `configural_test` returned by [cluster_invariance()] is a different,
#' approximate omnibus: it sums the *independent per-cluster* corrected
#' (robust) chi-square statistics and evaluates them against a chi-square
#' reference with the *sum of the per-cluster reported* degrees of freedom. It
#' is not the legacy df-weighted scaled pooling performed here (which is
#' unavailable for MLMV/MLMVS) and not a joint multigroup test. Explicit raw
#' `chisq` pooling is not robust-scaled.
#' Admissibility diagnostics do
#' not otherwise exclude clusters; use [filter_clusters()] to apply that filter.
#' `clusters` optionally restricts which input cluster IDs are considered before
#' these statistic-validity checks, so the final contributing cohort may be
#' smaller than the requested set.
#'
#' With `pooling = "satterthwaite"` the per-cluster MLMVS trace moments
#' (`trace.UGamma` and `trace.UGamma2`) are summed into global moments `M1` and
#' `M2`; the global scale is `M2 / M1`, the global reference df is
#' `M1^2 / M2` (Satterthwaite's approximation), and the global statistic is
#' `sum(raw_statistic) / (M2 / M1)` evaluated against a chi-square distribution
#' with `M1^2 / M2` fractional df. This is a moment-matched global test over the
#' independently fitted clusters; it is approximate and is not a validated
#' finite-sample or joint multigroup procedure. This mode requires a configural
#' (`constraint = "none"`, `n_constrained = 0`), independently fitted,
#' admissible ML/MLMVS `cluster_fit` with verified complete continuous data and
#' unbounded parameter spaces, `chisq_col = "chisq.scaled"`,
#' `use_swain = FALSE`, and `rmsea_ci = FALSE`;
#' fit indices, constrained or shifted (MLMV) families, and LRT inputs are
#' rejected. The unrounded MLMVS components are extracted at fit time and
#' carried in the `test_components` attribute even when `return_lavaan =
#' FALSE`, so this mode runs from a stored object without the retained lavaan
#' fits; every included cluster's component must have `component_status =
#' "available"` and `complete_data = TRUE`, or an explicit usable cohort must be
#' selected with `clusters`.
#'
#' Multiple-testing adjustment (legacy mode): in `pooling = "legacy"` mode the
#' `adjust` attribute on the result is forwarded from the input `cluster_fit`
#' object and records the method (e.g. `"BH"`) used to produce the per-cluster
#' `.adj` p-value columns at fit time. Each column is adjusted separately
#' over its nonmissing p-values before any subsequent selection or filtering;
#' selecting a subset with `clusters` changes the pooled omnibus statistic and
#' its p-value (computed fresh over the selected cohort) but does not re-run the
#' per-cluster multiple-testing adjustment, which remains stored against the
#' original cohort. The pooled omnibus p-value itself is never
#' multiple-testing-adjusted. Satterthwaite mode does not forward or carry an
#' `adjust` attribute.
#'
#' Pooled CFI/TLI are computed from pooled target and baseline totals over the
#' same included cluster IDs (not by averaging per-cluster CFI/TLI values):
#' `CFI = 1 - max(T - D, 0) / max(T - D, T0 - D0, 0)` (CFI is 1 when the
#' denominator is zero) and `TLI = 1 - ((T - D)/D) / ((T0 - D0)/D0)` (TLI is
#' `NA` when a required df or the baseline ratio denominator is nonpositive or
#' undefined, and is not truncated to the interval from 0 to 1). When `use_swain = TRUE` and the
#' selected statistic is Swain-corrected, target and baseline Swain factors are
#' computed separately (model-specific: they depend on each model's df, the
#' cluster sample sizes, and P); the baseline target-model factor is never
#' reused. `cfi` and `tli` require per-cluster `baseline.chisq` and
#' `baseline.df` columns (collected by [cluster_fit()] when baseline-relative
#' measures were requested) and `n_j` sample sizes. Ordinary CFI/TLI require
#' unique, known cluster IDs; when per-cluster provenance is available,
#' likelihood and robust test family must be homogeneous across the matched
#' cohort. Missing or incompatible provenance returns `NA` with a diagnostic.
#' The ordinary CFI/TLI cohort can be smaller than the omnibus cohort, for
#' example when only some clusters have usable matching baseline statistics.
#' The omnibus statistic, df, and sample size are not recomputed on the
#' CFI/TLI cohort.
#' Raw and scaled target statistics require their respective baseline pairs.
#' With scaled statistics, the printed summary labels ordinary `cfi` and `tli`
#' as "scaled statistic" indices, distinct from `cfi.robust` and `tli.robust`.
#' When only the other family's baseline pair is available, CFI/TLI are
#' `NA` with a diagnostic; omnibus inference is unchanged. Ordinary CFI/TLI
#' are also unavailable for Yuan 2005- or Bartlett-corrected statistics because
#' they do not use the experimental target-only correction.
#' Instead, `cfi.yuan2005` and `tli.yuan2005` compare the summed Yuan 2005-corrected
#' targets to the summed uncorrected ordinary ML independence baselines.
#' Request a baseline-relative `fit_measures` name such as `"cfi.yuan2005"`
#' in [cluster_fit()] with `small_sample_correction = "yuan2005"`. Select
#' `chisq_col = "chisq.yuan2005"` or `"chisq"` with `use_swain = FALSE`.
#' The indices require verified matched corrected targets and baselines for
#' every selected omnibus contributor; they never silently shrink that
#' cohort or fall back to a scaled or corrected baseline. If available,
#' `yuan2005_cfi_tli_included_clusters` records their cluster IDs. They are not
#' available for incomplete FIML or for SB-FIML.
#' `srmr.rms` is a
#' sample-size-weighted residual summary, `sqrt(sum(w_j * srmr_j^2) /
#' sum(w_j))` with `w_j = n_j - 1` under Wishart and `w_j = n_j` under normal
#' likelihood; it is not automatically the conventional multilevel
#' SRMR-within and is computed over its own cohort of clusters with finite,
#' nonnegative SRMR values. Its method metadata reports the number of
#' contributing clusters and their total weight.
#'
#' Robust pooled indices are approximate configural-only indices. For an
#' included cohort, each raw target/baseline statistic is corrected by its own
#' mean-bias term `c_j * df_j` (saturated zero-statistic/zero-df blocks
#' contribute zero bias); robust RMSEA/CFI/TLI use these summed excesses and
#' each model's own overall scaling factors. Supported provenance is effective
#' ML with homogeneous original ML/MLM/MLR estimators, one homogeneous
#' `satorra.bentler`, `yuan.bentler`, or `yuan.bentler.mplus` test, continuous
#' complete/listwise data, known homogeneous likelihood, and known
#' `n_constrained = 0`. Other robust paths, constrained fits, mismatched or
#' unknown provenance, and invalid required scaling factors return `NA`
#' with diagnostics. The uncorrected robust indices also return `NA` when
#' the selected statistic is Swain-corrected. When used with pre-corrected
#' research columns, uncorrected robust indices still use the raw target
#' rather than the corrected target; when an e20 statistic is selected, those
#' uncorrected names return `NA` with diagnostics. These are descriptive
#' approximations, not validated joint multigroup inference or exact
#' finite-sample corrections. `rmsea.robust` does not need baseline statistics;
#' robust CFI/TLI do, for the same complete matched cohort.
#'
#' Experimental `rmsea.robust.swain` and `cfi.robust.swain` use the exact
#' Swain omnibus cohort. They require `chisq.swain` or `chisq.scaled.swain`
#' to be the statistic actually selected; requesting `use_swain = TRUE` is
#' not enough if pooling falls back to an uncorrected column. The target is
#' the sum of raw Swain-corrected statistics (for scaled input, each corrected
#' statistic is multiplied by its own robust scaling factor). With verified
#' pure scaling, `df.scaled` is the structural df and must agree with `df`
#' if present. The default scaled `cluster_fit()` measures suffice for RMSEA;
#' separate uncorrected raw target columns are not required. The mean-bias
#' term remains `sum(c_j * df_j)`, using the original target degrees of freedom;
#' RMSEA uses the same multigroup normalization as `rmsea.robust`.
#' For CFI, Swain adjusts only the target: the baseline uses uncorrected raw
#' chi-square minus its own summed mean-bias term and must be available for
#' every contributor. Include a baseline-relative measure such as `"cfi.robust"`
#' in `cluster_fit(fit_measures = ...)` to collect the baseline inputs.
#' This does not change ordinary `cfi`, which uses a
#' separate baseline Swain correction when applicable.
#'
#' Experimental `rmsea.robust.yuan2017`, `cfi.robust.yuan2017`, and
#' `tli.robust.yuan2017` apply the same target-only robust convention to
#' pooled `chisq.scaled.yuan2017` statistics for Wishart MLM fits only.
#' They require `chisq_col = "chisq.scaled.yuan2017"` with
#' `use_swain = FALSE`. The target robust excess is
#' `sum(c_j * (chisq.scaled.yuan2017_j - df.scaled_j))`; baseline CFI/TLI
#' use uncorrected raw baseline chi-square and its own scaling factor for
#' every contributor, matching the pooled Yuan 2015 robust convention.
#' Request `fit_measures = "cfi.robust"` in [cluster_fit()] to retain those
#' baseline inputs. Missing baseline inputs affect only CFI/TLI; robust
#' RMSEA needs no baseline. These indices require per-cluster fit provenance
#' (not retained lavaan fits) and are unavailable for SB-FIML. This pooled
#' definition is target-only and therefore differs
#' from the local per-cluster `cfi.robust.yuan2017`, which corrects both
#' target and baseline with e20.
#'
#' Use these options descriptively, not as calibrated finite-sample indices.
#' Herzog and Boomsma (2009, \doi{10.1080/10705510802561279}) recommended
#' target-only adjustment for ordinary ML, not for robust pooled indices.
#' An exploratory six-condition pilot favored target-only CFI and found mixed
#' results for RMSEA; it does not establish general calibration.
#'
#' Pooled inference is unavailable for scalar `constraint = "intercepts"`
#' because local latent means can absorb shared intercept directions. For
#' `constraint = "lv.means"`, explicit reference equality or inequality
#' constraints also prevent verification of the pooled df adjustment.
#'
#' Pooled df subtracts `n_constrained`, the number of reference parameters
#' reused across clusters, when this attribute is stored on a `cluster_fit`
#' object or plain data frame. Inputs marked as constrained require a valid
#' count. For `cluster_lrt` objects, the corresponding difference in parameter
#' counts is subtracted, and direct selection of a proper subset warns when
#' reusing a positive adjustment.
#' Results with reused reference estimates are approximate because the models
#' are fitted separately rather than jointly across clusters. Legacy scaled
#' pooling computes the df-weighted scale from the original per-cluster
#' degrees of freedom, then subtracts `n_constrained` from the reference df.
#' The resulting constrained scaled p-value is a nominal chi-square tail area
#' with an approximate reference distribution, not a calibrated joint test.
#' When initial
#' fitted output IDs are available, the actual omnibus and ordinary CFI/TLI
#' contributors are compared with them, including after filtering, row
#' subsetting, or selecting `clusters`. A changed cohort retains the original
#' adjustment and warns because the reference was not refitted to those
#' contributors. For an external reference, its original cohort is unknown
#' even when all fitted output IDs contribute. Legacy inputs may lack cohort
#' metadata, limiting this comparison. An explicit `clusters` selection that
#' reduces the input still warns when reusing a positive adjustment, including
#' for a plain data frame with no stored initial cohort.
#'
#' Pooled RMSEA summarizes approximate model misfit across the included
#' clusters. It uses the pooled chi-square and adjusted df, rather than an
#' average of cluster RMSEA values, and accounts for the number of clusters
#' following the multigroup RMSEA convention. For constrained fits, interpret
#' it as a descriptive fit index based on estimates from the reference model.
#' Selecting a scaled chi-square gives scaled RMSEA, which differs from
#' lavaan's robust RMSEA. The printed summary labels it
#' "RMSEA (scaled statistic)" so it is not read as the robust index.
#'
#' The effective sample size is `N - J` under Wishart and `N` under normal
#' likelihood, where `N` is the total sample size and `J` the number of included
#' clusters. Plain data frames without a `likelihood` attribute use `N - J`.
#' RMSEA is `NA` if any included cluster's sample size is missing, nonfinite,
#' or nonpositive, or if pooled df or effective sample size is nonpositive.
#' For `cluster_lrt` model comparisons, the printed "RMSEA (LRT difference)"
#' describes the difference statistic rather than absolute fit. It uses the
#' same effective sample size convention but without the cluster-count
#' multiplier. Request `fit_indices = "rmsea.diff.multigroup"` to also report
#' multigroup RMSEA-D: the legacy `rmsea` multiplied by `sqrt(J)`, using
#' exactly the clusters contributing to the pooled LRT. RMSEA-D is computed
#' from the difference statistic and its df, not by subtracting the two
#' models' RMSEAs. Unlike [lavaan::lavTestLRT()], which uses `N` for both
#' likelihoods, this package uses `N - J` under Wishart. Neither index changes
#' the statistic, df, or p-value. See the
#' `vignette("cluster-fit-details", package = "clustinvar")` for formulas.
#'
#' Multigroup RMSEA-D requires a verified standard, unscaled ML difference
#' with no Swain correction to the pooled statistic. Use `use_swain = FALSE`
#' to select the uncorrected column when Swain corrections are available.
#' Both endpoint fits must have `constraint = "none"` and a recorded count
#' of zero reused reference estimates; a zero difference in counts is not
#' sufficient. Contributing pairs must have unique known cluster IDs and use
#' a matching normal or Wishart likelihood, continuous listwise input,
#' one group and level per fit, and no parameter bounds. Models must be
#' nested as for [cluster_lrt()]; a lavaan NET warning that indicates
#' non-nesting makes the index unavailable. Explicit bounds and inequality
#' constraints are unsupported. The contributing statistics, df, and
#' sample sizes must match the values recorded by `cluster_lrt()`.
#' Unsupported fits, older LRT objects
#' without verification metadata, and unusable sample sizes give `NA` with
#' a `fit_index_notes` diagnostic. No confidence interval is provided.
#'
#' Requesting `rmsea_ci = TRUE` adds `rmsea.ci.lower` and `rmsea.ci.upper`.
#' They are obtained by inverting the noncentral chi-square distribution and
#' transforming the noncentrality limits using the pooled RMSEA normalization.
#' These are approximate limits, not validated for all designs or finite-sample
#' settings. They are unavailable for scaled, Swain-corrected, constrained, or
#' provenance-free results. If legacy provenance lists both standard and
#' Browne residual tests without identifying their roles, the interval requires
#' retained lavaan fits verifying that the Browne test was only auxiliary.
#' Requesting an interval for a `cluster_lrt` object
#' errors because intervals for difference RMSEA are not supported. If the lower
#' limit reaches the zero boundary, it is clipped to zero, so exact-fit coverage
#' may exceed the nominal level. An exactly zero pooled chi-square returns `NA` for
#' both limits with a diagnostic because noncentrality inversion is undefined.
#'
#' @return A one-row data frame containing:
#'   * `n_clusters`: Number of valid clusters used in pooling
#'   * Chi-square column matching the selected input, or `chisq.diff.pooled`
#'     for a `cluster_lrt` object.
#'   * `df`: Pooled degrees of freedom
#'   * `scaling.factor`: df-weighted mean scaling factor if using a scaled
#'     estimator, otherwise `NA` (always `NA` for Yuan 2017 e20 pooling)
#'   * `p.value`: Omnibus p-value from the pooled chi-square test
#'   * `rmsea`: Pooled RMSEA, or `NA` when sample sizes or df are invalid
#'     (see Details)
#'   * When `rmsea_ci = TRUE`, `rmsea.ci.lower` and `rmsea.ci.upper`; see
#'     `rmsea_ci_note` for why limits are unavailable.
#'   * `n_total`: Total sample size across valid clusters (from summing `n_j`).
#'     In legacy pooling, a missing or malformed `n_j` column (not a real
#'     numeric vector) makes `n_total`, `rmsea`, and size-dependent optional
#'     indices unavailable without changing the omnibus test. SB-FIML pooling
#'     requires the `n_j` column to be present.
#'   * Optional columns requested via `fit_indices`: `cfi`, `tli`, `cfi.yuan2005`,
#'     `tli.yuan2005`, `srmr.rms`,
#'     and supported robust indices `rmsea.robust`, `cfi.robust`, `tli.robust`,
#'     `rmsea.robust.swain`, `cfi.robust.swain`, `rmsea.robust.yuan2015`,
#'     `cfi.robust.yuan2015`, `tli.robust.yuan2015`, `rmsea.robust.yuan2017`,
#'     `cfi.robust.yuan2017`, and `tli.robust.yuan2017`
#'     (unsupported robust cases are `NA` with diagnostics). For `cluster_lrt`
#'     results, the only optional column is `rmsea.diff.multigroup`.
#'   * For `pooling = "satterthwaite"`, the chi-square column is
#'     `chisq.scaled`, alongside `raw.chisq` (sum of per-cluster raw
#'     statistics), `df` (global `M1^2 / M2` fractional df), `structural.df`
#'     (sum of per-cluster model df), `local.effective.df` (sum of per-cluster
#'     local Satterthwaite df), `scaling.factor` (global `M2 / M1` scale), and
#'     `M1` / `M2` (the summed trace moments). `rmsea` is always `NA` in this
#'     mode, and the result carries `pooling = "satterthwaite"`,
#'     `included_clusters`, and a `pooling_note` attribute.
#'
#' When called on a `cluster_fit` or `cluster_lrt` object, the result has class
#' `"cluster_fit_pooled"` and metadata attributes. `included_clusters`
#' identifies omnibus contributors when IDs are available. Under legacy
#' pooling, `chisq_source` names the per-cluster column actually used, and
#' `swain_fallback_note` records any fallback to the other column in the
#' selected family. If any Yuan 2015 contributors are structurally inadmissible,
#' `yuan2015_inadmissible` records their IDs and `pooling_note` flags the
#' extrapolation. Source, fallback, and pooling notes are printed for pooled
#' objects. Source and fallback attributes are also available for plain
#' data-frame results. `cfi_tli_included_clusters` identifies the cohort
#' used for ordinary CFI/TLI when requested and IDs are available;
#' `cfi_tli_cohort_note` describes any reduction due to the matching
#' requirements. `constrained_cohort_note` describes changes to the cohort or
#' limits on verifying its alignment with the reference. When `fit_indices` are
#' requested, the result also carries `fit_index_methods` (how each index was
#' computed) and `fit_index_notes` (why an unavailable index is `NA`) named
#' attributes. If a Swain-corrected column is selected but some clusters have an
#' invalid or unavailable correction and an otherwise poolable base statistic,
#' those clusters are omitted from the pooled cohort and
#' the result carries a `swain_omitted` attribute (the omitted count, their IDs
#' when available, the remaining count, and the printed message); a warning names
#' the omitted clusters. When base statistics are available but no selected
#' Swain-corrected result can be pooled, use `use_swain = FALSE`.
#' `swain_saturated_clusters` identifies the verified saturated clusters
#' retained as zero contributions in Swain-corrected absolute-fit pooling.
#' Yuan 2005 and Yuan 2015 selections use the same pattern with
#' `yuan2005_omitted`/`yuan2005_saturated_clusters` and
#' `yuan2015_omitted`/`yuan2015_saturated_clusters`. Yuan 2017 selections
#' report unavailable corrections in `yuan2017_omitted`; included clusters
#' outside the Table 2 calibration ranges are listed in
#' `yuan2017_extrapolated`, with a `pooling_note` flagging the extrapolation.
#' The pooled Yuan 2017 p-value is nominal and exploratory, not a calibrated
#' joint test (`p_value_note`).
#'
#' @export
pool_cluster_chisq <- function(cluster_results, use_swain = TRUE, chisq_col = NULL,
                               fit_indices = NULL, rmsea_ci = FALSE,
                               conf_level = 0.90, ..., clusters = NULL,
                               pooling = c("legacy", "satterthwaite")) {
    .reject_unversioned_yuan_columns(chisq_col)
    .reject_unversioned_yuan_columns(fit_indices)
    .reject_unversioned_yuan_result(cluster_results)
    .reject_yuan2017_pooled_indices(fit_indices)
    UseMethod("pool_cluster_chisq")
}

.yuan2017_local_only_index_names <- c("rmsea.scaled.yuan2017", "cfi.scaled.yuan2017")

.reject_yuan2017_pooled_indices <- function(measures) {
    if (any(measures %in% .yuan2017_local_only_index_names)) {
        stop("Yuan 2017 scaled fit indices are local per-cluster diagnostics and cannot be pooled.",
             call. = FALSE)
    }
}

#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.default <- function(cluster_results, use_swain = TRUE,
                                       chisq_col = NULL, fit_indices = NULL,
                                       rmsea_ci = FALSE, conf_level = 0.90, ...,
                                       clusters = NULL,
                                       pooling = c("legacy", "satterthwaite")) {
    .validate_logical_flag(use_swain, "use_swain")
    pooling <- match.arg(pooling)
    if (pooling != "legacy") {
        stop("Global Satterthwaite pooling requires a `cluster_fit` object with fitting metadata.",
             call. = FALSE)
    }
    if (!is.data.frame(cluster_results)) {
        stop("cluster_results must be a data frame.")
    }
    original_ids <- .pool_cluster_ids(cluster_results)
    cluster_results <- .select_cluster_rows(cluster_results, clusters)
    n_constrained <- .cluster_fit_constraint_count(cluster_results)
    .reject_constrained_sb_pooling(cluster_results, chisq_col, n_constrained)
    columns <- .pool_chisq_columns(cluster_results, use_swain, chisq_col)
    .validate_fit_indices(fit_indices, cluster_results, is_fiml_sb = columns$is_fiml_sb,
                          yuan2017 = .chisq_correction_suffix(columns$chisq) == "yuan2017")
    if (!is.logical(rmsea_ci) || length(rmsea_ci) != 1L || is.na(rmsea_ci)) {
        stop("`rmsea_ci` must be TRUE or FALSE.", call. = FALSE)
    }
    if (rmsea_ci && (!is.numeric(conf_level) || length(conf_level) != 1L ||
                     is.complex(conf_level) || !is.finite(conf_level) ||
                     conf_level <= 0 || conf_level >= 1)) {
        stop("`conf_level` must be a finite number strictly between 0 and 1.",
             call. = FALSE)
    }
    pool_col <- columns$chisq
    df_col <- columns$df
    is_scaled_input <- columns$is_scaled
    sb_fiml <- columns$is_fiml_sb
    correction <- .chisq_correction_suffix(pool_col)
    if (is_scaled_input && !"chisq.scaling.factor" %in% names(cluster_results)) {
        stop("Scaled pooling requires 'chisq.scaling.factor'.")
    }
    scaling <- if (is_scaled_input) cluster_results[["chisq.scaling.factor"]]
    correction_base_ok <- if (correction == "yuan2015") {
        .verify_yuan2015_pool(cluster_results, pool_col, df_col, scaling)
    } else if (correction == "yuan2017") {
        .verify_yuan2017_pool(cluster_results, pool_col, df_col, scaling)
    }
    if (identical(pool_col, "chisq.yuan2015")) {
        # Keep the local corrected test undefined for saturated blocks;
        # only its verified contribution to the pooled statistic is zero.
        saturated <- .verified_correction_saturation(cluster_results, "yuan2015") &
            cluster_results[[df_col]] %in% 0
        cluster_results[[pool_col]][saturated] <- 0
    }
    cohort <- .pool_chisq_cohort(cluster_results[[pool_col]], cluster_results[[df_col]], scaling)
    valid_idx <- cohort$valid
    if (correction %in% c("yuan2005", "bartlett", "yuan2015")) {
        valid_idx <- valid_idx & (!(cluster_results[[df_col]] %in% 0) |
            .retained_correction_saturated(cluster_results, pool_col))
    }

    valid_results <- cluster_results[valid_idx, , drop = FALSE]
    J <- nrow(valid_results)
    correction_label <- .chisq_correction_label(correction)
    omitted <- .correction_omitted(cluster_results, pool_col, df_col, valid_idx, scaling,
                                   base_ok = correction_base_ok)
    if (correction == "yuan2017" && !is.null(omitted)) {
        records <- attr(cluster_results, "yuan2017_records", exact = TRUE)
        reasons <- vapply(omitted$ids, function(id) {
            row <- records[[id]]
            if (is.list(row) && is.character(row$issue) &&
                length(row$issue) == 1L && !is.na(row$issue) &&
                nzchar(row$issue)) {
                row$issue
            } else {
                "invalid or unavailable Yuan 2017 correction"
            }
        }, character(1))
        if (length(reasons)) {
            counts <- table(reasons)
            omitted$reasons <- stats::setNames(as.integer(counts), names(counts))
        }
    }

    if (J == 0) {
        if (!is.null(omitted)) {
            stop(sprintf(
                paste0(
                    "No clusters have a valid %s-corrected statistic in the selected ",
                    "column%s. Pool the uncorrected statistic with ",
                    "%s."
                ),
                correction_label, omitted$id_text,
                if (correction %in% c("yuan2005", "bartlett", "yuan2015", "yuan2017")) {
                    paste0('`chisq_col = "', sub("\\.[^.]+$", "", pool_col),
                           '", use_swain = FALSE`')
                } else "`use_swain = FALSE`"
            ), call. = FALSE)
        }
        stop("No valid clusters with non-missing chi-square and df values.")
    }

    shifted_results <- if (correction == "yuan2017") valid_results else cluster_results
    if (is_scaled_input && .has_shifted_test_object(shifted_results)) {
        stop(
            "Scaled pooling is not supported for scaled-and-shifted or ",
            "mean/variance-adjusted tests. MLMV's shift prevents raw-T recovery by multiplication; ",
            "MLMVS is unshifted but legacy df-weighted rescaling does not preserve the moment match. See ",
            "the `configural_test` returned by `cluster_invariance()`, or ",
            "explicit raw `chisq` pooling is unadjusted, not a robust alternative.",
            call. = FALSE
        )
    }

    global_df <- sum(valid_results[[df_col]])

    df_values <- unique(valid_results[[df_col]])
    if (length(df_values) > 1) {
        warning(
            "Degrees of freedom are not constant across clusters. ",
            "Pooled df sums across clusters (total = ",
            global_df,
            ")."
        )
    }

    n_j_vec <- .pool_legacy_sizes(cluster_results, valid_idx)
    total_n <- if (is.null(n_j_vec)) NA_real_ else sum(n_j_vec)

    if (is_scaled_input && correction != "yuan2017") {
        chisq_scaled_j <- valid_results[[pool_col]]
        scale_factors_j <- cohort$scaling[valid_idx]
        df_j <- valid_results[[df_col]]
        global_scale_factor <- if (global_df > 0) {
            sum(scale_factors_j * df_j) / global_df
        } else {
            NA_real_
        }

        # Reconstruct the raw statistic before applying the pooled scaling factor.
        unadj_chisq_j <- chisq_scaled_j * scale_factors_j
        global_unadj_chisq <- sum(unadj_chisq_j)

        global_chisq <- if (global_df > 0) global_unadj_chisq / global_scale_factor else 0
    } else {
        global_chisq <- sum(valid_results[[pool_col]])
        global_scale_factor <- NA_real_
    }
    # The scaling factor uses the original cluster dfs; inference uses the
    # df after accounting for parameters estimated once in the reference.
    if (n_constrained > 0) {
        global_df <- global_df - n_constrained
        if (global_df <= 0) global_df <- 0L
    }
    result_df <- data.frame(
        n_clusters = J,
        chisq = global_chisq,
        df = global_df,
        scaling.factor = global_scale_factor,
        p.value = if (global_df > 0) pchisq(global_chisq, global_df, lower.tail = FALSE) else NA_real_
    )
    names(result_df)[names(result_df) == "chisq"] <- pool_col

    rmsea_likelihood <- if (correction == "yuan2017") {
        if (sb_fiml) "normal" else "wishart"
    } else if (sb_fiml) {
        "normal"
    } else {
        attr(cluster_results, "likelihood")
    }
    rmsea_n <- .pool_effective_n(total_n, J, rmsea_likelihood)
    result_df$rmsea <- if (.pool_n_valid(n_j_vec)) {
        .pooled_rmsea(global_chisq, global_df, rmsea_n, n_groups = J)
    } else {
        NA_real_
    }
    result_df$n_total <- total_n

    if (rmsea_ci) {
        eligibility <- if (correction == "yuan2017") {
            list(eligible = FALSE,
                 reason = "RMSEA confidence intervals are not validated for Yuan 2017 pooling.")
        } else if (sb_fiml) {
            list(eligible = FALSE, reason = "RMSEA confidence intervals are unsupported for SB-FIML.")
        } else .pooled_rmsea_ci_eligibility(
            cluster_results, which(valid_idx), pool_col, use_swain
        )
        ci <- if (eligibility$eligible && .pool_n_valid(n_j_vec)) {
            .pooled_rmsea_ci(global_chisq, global_df, rmsea_n, J, conf_level)
        } else if (!eligibility$eligible) {
            list(lower = NA_real_, upper = NA_real_, reason = eligibility$reason)
        } else {
            list(lower = NA_real_, upper = NA_real_,
                 reason = "RMSEA CI requires finite positive sample sizes for every included cluster.")
        }
        result_df$rmsea.ci.lower <- ci$lower
        result_df$rmsea.ci.upper <- ci$upper
        attr(result_df, "rmsea_ci_conf_level") <- conf_level
        if (nzchar(ci$reason)) attr(result_df, "rmsea_ci_note") <- ci$reason
    }

    result_df <- .record_pool_source(
        result_df, cluster_results, pool_col, use_swain, valid_idx
    )
    saturated <- valid_idx & .retained_correction_saturated(cluster_results, pool_col)
    if (any(saturated)) {
        attr(result_df, paste0(correction, "_saturated_clusters")) <-
            .pool_cluster_ids(cluster_results)[saturated]
    }
    result_df <- .apply_stage_c_indices(
        cluster_results, result_df, fit_indices, columns, use_swain, n_constrained,
        omnibus = valid_idx, swain_saturated = saturated
    )
    result_df <- .report_constrained_cohorts(result_df, cluster_results, n_constrained,
                                              original_ids, clusters)

    if (!is.null(omitted)) {
        result_df <- .report_correction_omitted(result_df, omitted, correction)
    }
    if (correction == "yuan2005" && (sb_fiml || identical(pool_col, "chisq.yuan2005"))) {
        result_df <- .report_pooled_yuan2005(result_df, valid_results, sb_fiml)
    }
    if (correction == "yuan2015") {
        # Use the verified records even when the fit was projected without
        # its admissible column.
        ids <- .pool_cluster_ids(valid_results)
        records <- attr(valid_results, "yuan2015_records", exact = TRUE)
        inadmissible <- ids[vapply(records[ids], function(row) {
            isTRUE(.yuan2015_record(row)$values[["admissible"]] == 0)
        }, logical(1))]
        if (length(inadmissible)) {
            attr(result_df, "yuan2015_inadmissible") <- inadmissible
            attr(result_df, "pooling_note") <- paste(c(
                attr(result_df, "pooling_note", exact = TRUE),
                sprintf(paste0(
                    "Yuan2015 pooling includes structurally inadmissible fits; ",
                    "treat the pooled statistic as an extrapolation. (%d of %d contributors)"
                ), length(inadmissible), J)
            ), collapse = " ")
        }
        modes <- .yuan2015_modes(valid_results)
        sensitivity <- sb_fiml || any(modes == "incomplete_fiml_sensitivity")
        attr(result_df, "p_value_note") <- if (sensitivity) {
            "Nominal p-value; Yuan2015 retained-N sensitivity with descriptive RMSEA."
        } else if (is_scaled_input) {
            "Nominal p-value; scaled Yuan2015 is heuristic, not a calibrated joint test."
        } else {
            "nominal chi-square tail; Yuan2015 pooling is not a calibrated joint test."
        }
    } else if (correction == "yuan2017") {
        ids <- .pool_cluster_ids(valid_results)
        records <- attr(valid_results, "yuan2017_records", exact = TRUE)
        extrapolated <- ids[vapply(records[ids], function(row) {
            is.list(row) && length(row$issue) == 1L && !nzchar(row$issue) &&
                length(row$extrapolation) == 1L && nzchar(row$extrapolation)
        }, logical(1))]
        if (length(extrapolated)) {
            attr(result_df, "yuan2017_extrapolated") <- extrapolated
            attr(result_df, "pooling_note") <- paste(c(
                attr(result_df, "pooling_note", exact = TRUE),
                sprintf(paste0(
                    "Yuan 2017 pooling includes %d of %d contributors outside the ",
                    "Table 2 calibration ranges; treat the pooled statistic as an extrapolation."
                ), length(extrapolated), J)
            ), collapse = " ")
        }
        attr(result_df, "p_value_note") <- if (sb_fiml) {
            "Nominal p-value; Yuan 2017 SB-FIML pooling is exploratory and not a calibrated joint test."
        } else {
            "Nominal p-value; Yuan 2017 e20 pooling is exploratory and not a calibrated joint test."
        }
    } else if (sb_fiml && correction != "yuan2005") {
        attr(result_df, "p_value_note") <- "nominal p-value, not a calibrated joint test"
    } else if (is_scaled_input && n_constrained > 0L) {
        attr(result_df, "p_value_note") <- "nominal p-value; approximate reference with reused estimates"
    }

    result_df
}

.report_constrained_cohorts <- function(pooled, x, n_constrained, original_ids, clusters) {
    if (n_constrained <= 0L) return(pooled)
    initial <- attr(x, "fitted_cohort", exact = TRUE)
    source <- attr(x, "reference_source", exact = TRUE)
    attr(pooled, "fitted_cohort") <- initial
    attr(pooled, "reference_source") <- source
    omnibus <- attr(pooled, "included_clusters", exact = TRUE)
    indices <- attr(pooled, "cfi_tli_included_clusters", exact = TRUE)
    subset <- if (!is.null(initial)) {
        labels <- c(
            if (!is.null(omnibus) && !setequal(initial, omnibus)) "omnibus",
            if (length(indices) && !setequal(initial, indices)) "ordinary CFI/TLI"
        )
        if (length(labels)) paste(labels, collapse = " and ")
    } else if (!is.null(clusters) && nrow(x) < length(original_ids)) {
        "omnibus"
    }
    caveat <- if (!is.null(subset)) {
        paste0("Pooling a selected subset (", subset, ") with reused reference estimates retains ",
               "the original n_constrained adjustment; inference is approximate because ",
               "the reference was not refitted to the contributing clusters.")
    }
    limits <- if (identical(source, "external")) {
        "The external reference cohort is unknown; the fitted output cohort is not necessarily the reference cohort."
    } else if (is.null(initial) || is.null(omnibus)) {
        "The initial fitted cohort or contributing IDs are unavailable; alignment with the reference cannot be verified."
    }
    note <- c(caveat, limits)
    if (length(note)) attr(pooled, "constrained_cohort_note") <- paste(note, collapse = " ")
    if (!is.null(caveat)) warning(caveat, call. = FALSE)
    pooled
}

.reject_constrained_sb_pooling <- function(results, chisq_col, n_constrained) {
    constraint <- attr(results, "constraint", exact = TRUE)
    yuan2005_nonconfigural <- identical(chisq_col, "chisq.sb.fiml.yuan2005") &&
        !is.null(constraint) && !identical(constraint, "none")
    if ((n_constrained > 0 || yuan2005_nonconfigural) &&
        (.has_fiml_sb(results) || any(.is_sb_chisq_col(chisq_col)))) {
        stop(
            "Pooling SB-FIML results across constrained clusters is unsupported. ",
            "The reused reference estimates are not a joint maximum, so subtracting ",
            "`n_constrained` from the summed df does not give a valid reference ",
            "distribution. Pool configural (`constraint = \"none\"`) SB-FIML results, ",
            "or summarize the local conditional statistics descriptively.",
            call. = FALSE
        )
    }
}

.pool_effective_n <- function(total_n, J, likelihood = NULL) {
    if (identical(likelihood, "normal")) total_n else total_n - J
}

# Share the omnibus row filter with the MLR simulation provenance check.
.pool_chisq_cohort <- function(chisq, df, scaling = NULL) {
    valid <- is.finite(chisq) & chisq >= 0 & is.finite(df) & df >= 0
    if (!is.null(scaling)) {
        saturated <- valid & df == 0 & chisq == 0
        scaling[saturated] <- 1
        valid <- valid & is.finite(scaling) & scaling > 0
    }
    list(valid = valid, scaling = scaling)
}

# Check the column before row selection, which would flatten a matrix.
.pool_legacy_sizes <- function(results, valid = TRUE) {
    n_j <- results[["n_j"]]
    if (!is.numeric(n_j) || is.complex(n_j) || !is.null(dim(n_j))) return(NULL)
    n_j[valid]
}

# Validate retained per-cluster sample sizes individually. RMSEA is NA unless
# every retained n_j is finite and positive; the pooling cohort itself is
# unchanged. Gate 0 amendment 3 requires individual validation, not just the sum.
.pool_n_valid <- function(n_j_vec) {
    if (is.null(n_j_vec)) return(FALSE)
    length(n_j_vec) > 0 && all(is.finite(n_j_vec) & n_j_vec > 0)
}

.retained_correction_saturated <- function(results, chisq_col) {
    if (!all(c(chisq_col, "df") %in% names(results))) {
        return(rep(FALSE, nrow(results)))
    }
    suffix <- .chisq_correction_suffix(chisq_col)
    .verified_correction_saturation(results, suffix) &
        results[[chisq_col]] %in% 0 & results[["df"]] %in% 0
}

.retained_swain_saturated <- function(results, chisq_col) {
    .retained_correction_saturated(results, chisq_col)
}

# Record the input statistic separately from the pooled output column (the
# latter has a fixed name for LRTs). Existing fallback warnings are unchanged.
.record_pool_source <- function(pooled, results, source, use_swain, valid) {
    attr(pooled, "chisq_source") <- source
    attr(pooled, "included_clusters") <- .pool_cluster_ids(results)[valid]
    is_swain <- endsWith(source, ".swain")
    if (use_swain && !is_swain) {
        attr(pooled, "swain_fallback_note") <-
            "Swain correction requested but unavailable; pooled the uncorrected statistic."
        yuan2005_col <- paste0(source, ".yuan2005")
        if (isTRUE(attr(results, "yuan2005_correction")) &&
            any(is.finite(results[[yuan2005_col]]))) {
            attr(pooled, "swain_fallback_note") <- paste0(
                'Pooled the uncorrected statistic. To pool Yuan 2005, use `chisq_col = "',
                yuan2005_col, '", use_swain = FALSE`.')
        }
        yuan2015_col <- paste0(source, ".yuan2015")
        if (!is.null(attr(results, "yuan2015_records", exact = TRUE)) &&
            yuan2015_col %in% names(results)) {
            attr(pooled, "swain_fallback_note") <- paste0(
                'Pooled the uncorrected statistic. To pool Yuan 2015, use `chisq_col = "',
                yuan2015_col, '", use_swain = FALSE`.')
        }
        yuan2017_col <- paste0(source, ".yuan2017")
        if (!is.null(attr(results, "yuan2017_records", exact = TRUE)) &&
            yuan2017_col %in% names(results) &&
            any(is.finite(results[[yuan2017_col]][valid]))) {
            attr(pooled, "swain_fallback_note") <- paste0(
                'Pooled the uncorrected statistic. To pool Yuan 2017, use `chisq_col = "',
                yuan2017_col, '", use_swain = FALSE`.')
        }
    } else if (!use_swain && is_swain) {
        attr(pooled, "swain_fallback_note") <-
            "Uncorrected statistic unavailable; pooled the Swain-corrected statistic."
    }
    pooled
}

# A selected Swain correction can be invalid or unavailable even when the
# uncorrected statistic is usable. Pooling drops those rows, so report
# which clusters left the cohort and how many remain.
.correction_omitted <- function(results, chisq_col, df_col, valid, scaling = NULL,
                                base_ok = NULL) {
    suffix <- .chisq_correction_suffix(chisq_col)
    if (!nzchar(suffix)) return(NULL)
    base_col <- sub(paste0("\\.", suffix, "$"), "", chisq_col)
    if (is.null(base_ok)) {
        if (!base_col %in% names(results) || !df_col %in% names(results)) {
            return(NULL)
        }
        base_ok <- .pool_chisq_cohort(results[[base_col]], results[[df_col]], scaling)$valid
    }
    if (identical(df_col, "df.diff")) base_ok <- base_ok & results[[df_col]] > 0
    omitted <- base_ok & !valid
    n <- sum(omitted)
    if (n == 0L) return(NULL)
    ids <- .pool_cluster_ids(results)[omitted]
    included <- sum(valid)
    id_text <- if (!is.null(ids) && length(ids)) {
        shown <- utils::head(ids, 5L)
        more <- if (length(ids) > length(shown)) {
            paste0(", ...; ", length(ids), " total")
        } else {
            ""
        }
        paste0(" (cluster IDs: ", paste(shown, collapse = ", "), more, ")")
    } else {
        ""
    }
    label <- .chisq_correction_label(suffix)
    list(
        n = n,
        ids = ids,
        included = included,
        id_text = id_text,
        suffix = suffix,
        text = sprintf(
            paste0(
                "%s-corrected pooling omitted %d cluster(s) with invalid or ",
                "unavailable %s corrections%s; the pooled statistic uses the ",
                "remaining %d cluster(s)."
            ),
            label, n, label, id_text, included
        )
    )
}

.swain_omitted <- function(results, chisq_col, df_col, valid, scaling = NULL) {
    .correction_omitted(results, chisq_col, df_col, valid, scaling)
}

.report_correction_omitted <- function(pooled, omitted, suffix = omitted$suffix %||% "swain") {
    attr(pooled, paste0(suffix, "_omitted")) <- omitted
    warning(omitted$text, call. = FALSE)
    pooled
}

.report_swain_omitted <- function(pooled, omitted) {
    .report_correction_omitted(pooled, omitted, suffix = "swain")
}

.pool_chisq_columns <- function(results, use_swain, chisq_col, warn_swain = TRUE) {
    if (is.null(chisq_col)) {
        chisq_col <- attr(results, "chisq_family")$chisq
    }
    if (is.null(chisq_col)) {
        for (candidate in c("chisq.sb.fiml", "chisq.scaled", "chisq")) {
            if (candidate == "chisq.sb.fiml" && !"n_j" %in% names(results)) next
            df <- if (candidate == "chisq.scaled") "df.scaled" else "df"
            if (any(c(candidate, paste0(candidate, ".swain")) %in% names(results)) &&
                df %in% names(results)) {
                chisq_col <- candidate
                break
            }
        }
    }
    if (is.null(chisq_col)) {
        stop("Input data frame must contain chi-square and df columns.")
    }
    if (!is.character(chisq_col) || !is.null(dim(chisq_col)) ||
        length(chisq_col) != 1L || is.na(chisq_col) || !nzchar(chisq_col)) {
        stop("Invalid chisq_col; must be a single character column name.",
             call. = FALSE)
    }
    .reject_unversioned_yuan_columns(chisq_col)
    .reject_yuan2017_pooled_indices(chisq_col)
    allowed <- c(
        "chisq", "chisq.scaled", "chisq.sb.fiml",
        "chisq.yuan2005", "chisq.sb.fiml.yuan2005", "chisq.yuan2015", "chisq.bartlett",
        "chisq.scaled.yuan2005", "chisq.scaled.bartlett", "chisq.scaled.yuan2015",
        "chisq.sb.fiml.yuan2015", "chisq.scaled.yuan2017", "chisq.sb.fiml.yuan2017"
    )
    if (length(chisq_col) != 1L || is.na(chisq_col) || !chisq_col %in% allowed) {
        stop("Invalid chisq_col; must be one of: ", paste(allowed, collapse = ", "), ".")
    }
    correction <- .chisq_correction_suffix(chisq_col)
    if (nzchar(correction) && isTRUE(use_swain)) {
        stop("`use_swain` is not supported when `chisq_col` already selects a ",
             "'", correction, "' correction. Select the corrected column directly.",
             call. = FALSE)
    }
    sb_fiml <- .is_sb_chisq_col(chisq_col)
    if (sb_fiml && !"n_j" %in% names(results)) {
        stop("Invalid chisq_col for this input: SB-FIML pooling requires cluster results with 'n_j'.")
    }
    if (startsWith(chisq_col, "chisq.scaled") && .has_fiml_sb(results)) {
        stop("SB-FIML does not support scaled pooling; select 'chisq.sb.fiml'.",
             call. = FALSE)
    }
    if (nzchar(correction)) {
        # Corrected columns are pooled as-is: they already carry their own
        # correction and their df column. A second Swain correction would be
        # a different statistic, not a correction of the selected one.
        # Corrected scaled statistics use the legacy df-weighted rescaling
        # except for Yuan 2017, which sums e20 statistics directly.
        pool_col <- chisq_col
        scaled_col <- grepl("^chisq\\.scaled\\.", chisq_col)
        df_col <- if (scaled_col) "df.scaled" else "df"
        if (!all(c(pool_col, df_col) %in% names(results))) {
            stop("Cannot pool: chi-square/df columns not found. Expected '", pool_col,
                 "' and '", df_col, "'.")
        }
        return(list(chisq = pool_col, df = df_col, is_scaled = scaled_col,
                    is_fiml_sb = sb_fiml))
    }
    swain_col <- paste0(chisq_col, ".swain")
    pool_col <- if (isTRUE(use_swain) && swain_col %in% names(results)) {
        swain_col
    } else if (chisq_col %in% names(results)) {
        chisq_col
    } else {
        if (warn_swain && !isTRUE(use_swain) && swain_col %in% names(results)) {
            warning("Uncorrected column '", chisq_col, "' not found. Defaulting to '", swain_col, "'.")
        }
        swain_col
    }
    # SB-FIML results have separate corrected and uncorrected columns.
    # Silently pooling the uncorrected one after a Swain request would
    # report a different statistic than the caller asked for.
    if (warn_swain && (sb_fiml || .has_fiml_sb(results)) && isTRUE(use_swain) &&
        !swain_col %in% names(results) &&
        chisq_col %in% c("chisq", "chisq.sb.fiml")) {
        warning("Swain correction requested but '", swain_col,
                "' is not available; pooling the uncorrected '", chisq_col,
                "' statistic.", call. = FALSE)
    }
    df_col <- if (chisq_col == "chisq.scaled") "df.scaled" else "df"
    if (!all(c(pool_col, df_col) %in% names(results))) {
        stop("Cannot pool: chi-square/df columns not found. Expected '", pool_col,
             "' and '", df_col, "'.")
    }
    list(chisq = pool_col, df = df_col, is_scaled = chisq_col == "chisq.scaled",
         is_fiml_sb = sb_fiml)
}

# Return the correction family encoded in a pooled column name, or "" for a
# base (uncorrected) family. Corrected columns are pooled as-is.
.chisq_correction_suffix <- function(chisq_col) {
    for (suffix in c("swain", "yuan2005", "yuan2015", "yuan2017", "bartlett")) {
        if (endsWith(chisq_col, paste0(".", suffix))) return(suffix)
    }
    ""
}

# Human-readable label for a correction suffix, shared by pooling messages
# and the pooled print method.
.chisq_correction_label <- function(suffix) {
    if (identical(suffix, "yuan2005")) {
        "Yuan 2005"
    } else if (identical(suffix, "yuan2017")) {
        "Yuan 2017"
    } else if (nzchar(suffix)) {
        paste0(toupper(substring(suffix, 1L, 1L)), substring(suffix, 2L))
    } else {
        "corrected"
    }
}

#' Validate optional pooled fit-index requests
#'
#' Stage B/C validation for the `fit_indices` argument. The supported
#' optional index names are fixed by the API contract; unknown names are
#' rejected with an informative error. Requesting `cfi` or `tli` requires
#' per-cluster baseline chi-square/df columns, which `cluster_fit()` collects
#' only when baseline-relative measures were requested; when the needed
#' columns are absent, an error with actionable guidance is raised. The
#' reserved robust indices (`rmsea.robust`, `cfi.robust`, `tli.robust`) pass
#' validation and return `NA` columns with diagnostics (Stage D evaluates
#' eligibility). When a Yuan 2017 e20 statistic is selected, scaled and ordinary
#' pooled indices are withheld with diagnostics, while experimental target-only
#' robust-plus-Yuan2017 indices are available for Wishart MLM; baseline columns
#' are not required by validation, and missing ingredients yield `NA` with a
#' diagnostic.
#'
#' @param fit_indices Character vector or NULL.
#' @param results The cluster_results input (used to check column availability).
#' @param for_lrt Logical. TRUE when called on a cluster_lrt object.
#' @param is_fiml_sb Logical. TRUE when the selected statistic is SB-FIML;
#'   matching baseline indices are unavailable regardless of stored columns.
#' @param yuan2017 Logical. TRUE when the selected statistic is a Yuan 2017 e20
#'   column; scaled and ordinary pooled indices are withheld, while experimental
#'   target-only robust-plus-Yuan2017 indices are available for Wishart MLM.
#'   Baseline columns are not required by validation; missing ingredients yield
#'   `NA` with a diagnostic.
#'
#' @return NULL invisibly; errors on invalid requests.
#' @keywords internal
.validate_fit_indices <- function(fit_indices, results, for_lrt = FALSE,
                                  is_fiml_sb = FALSE, yuan2017 = FALSE) {
    if (is.null(fit_indices)) {
        return(invisible(NULL))
    }
    supported <- c(
        "rmsea.robust",
        "cfi", "tli", .yuan2005_index_names,
        "cfi.robust", "tli.robust",
        .robust_swain_index_names, .robust_yuan2015_index_names,
        .robust_yuan2017_index_names,
        "srmr.rms"
    )
    if (!is.character(fit_indices) || anyNA(fit_indices) || any(!nzchar(fit_indices))) {
        stop("fit_indices must be NULL or a character vector of index names.")
    }
    .reject_yuan2017_pooled_indices(fit_indices)
    if (for_lrt && length(fit_indices) && all(fit_indices == "rmsea.diff.multigroup")) {
        return(invisible(NULL))
    }
    if (!for_lrt && "rmsea.diff.multigroup" %in% fit_indices) {
        stop("`rmsea.diff.multigroup` requires a `cluster_lrt` object.", call. = FALSE)
    }
    unknown <- setdiff(fit_indices, c(supported, if (for_lrt) "rmsea.diff.multigroup"))
    if (length(unknown) > 0L) {
        stop(
            "Unknown fit_indices: ", paste(unknown, collapse = ", "), ". ",
            "Supported optional indices: ", paste(supported, collapse = ", "), "."
        )
    }
    if (for_lrt) {
        stop(
            "Optional absolute-fit indices are not supported for cluster_lrt objects; ",
            "use `fit_indices = \"rmsea.diff.multigroup\"` to request RMSEA-D."
        )
    }
    baseline_required <- c("cfi", "tli")
    if (!is_fiml_sb && !yuan2017 && any(baseline_required %in% fit_indices)) {
        # Scaled-family frames may carry only the scaled baseline pair; the
        # raw pair is required otherwise. (Real cluster_fit() results always
        # inject both families.)
        has_scaled_baseline <- all(c(
            "baseline.chisq.scaled", "baseline.df.scaled"
        ) %in% names(results))
        needed <- if (has_scaled_baseline) {
            character(0)
        } else {
            c("baseline.chisq", "baseline.df")
        }
        missing_cols <- setdiff(needed, names(results))
        if (length(missing_cols) > 0L) {
            stop(
                "Cannot compute pooled CFI/TLI: baseline statistics are missing ",
                "(", paste(missing_cols, collapse = ", "), "). ",
                "Re-run cluster_fit() with fit_measures requesting a ",
                "baseline-relative index (e.g., fit_measures = c('chisq', 'df', ",
                "'pvalue', 'rmsea', 'cfi')) so the per-cluster baseline ",
                "chi-square and df are collected."
            )
        }
    }
    invisible(NULL)
}

# Stage C: pooled CFI/TLI and weighted-RMS SRMR ----------------------------

# Order fit_indices consistently for column/method/note bookkeeping.
.robust_index_names <- c("rmsea.robust", "cfi.robust", "tli.robust")
.robust_swain_index_names <- c("rmsea.robust.swain", "cfi.robust.swain")
.robust_yuan2015_index_names <- paste0(.robust_index_names, ".yuan2015")
.robust_yuan2017_index_names <- paste0(.robust_index_names, ".yuan2017")
.stage_c_index_order <- c("rmsea.robust", "cfi", "tli", "cfi.robust", "tli.robust",
                          "srmr.rms", .yuan2005_index_names, .robust_swain_index_names,
                          .robust_yuan2015_index_names, .robust_yuan2017_index_names)

#' Compute pooled CFI/TLI from pooled target and baseline totals
#'
#' Gate 0 approved formulas (boundary conventions included):
#' `CFI = 1 - max(T - D, 0) / max(T - D, T0 - D0, 0)` with CFI = 1 when the
#' denominator is zero; `TLI = 1 - ((T - D)/D) / ((T0 - D0)/D0)` with TLI = NA
#' when a required df or the baseline excess-ratio denominator is nonpositive
#' or undefined. TLI is not truncated.
#'
#' @param T_pooled Pooled target statistic.
#' @param D_pooled Pooled target df (positive).
#' @param T0_pooled Pooled baseline statistic.
#' @param D0_pooled Pooled baseline df (positive).
#'
#' @return A list with `cfi` and `tli` values (possibly NA).
#' @keywords internal
.pooled_cfi_tli <- function(T_pooled, D_pooled, T0_pooled, D0_pooled) {
    invalid <- !is.finite(T_pooled) || !is.finite(D_pooled) ||
        !is.finite(T0_pooled) || !is.finite(D0_pooled) ||
        T_pooled < 0 || T0_pooled < 0 || D_pooled <= 0 || D0_pooled <= 0
    if (invalid) {
        return(list(cfi = NA_real_, tli = NA_real_))
    }

    excess <- T_pooled - D_pooled
    excess0 <- T0_pooled - D0_pooled

    cfi_den <- max(excess, excess0, 0)
    cfi <- if (cfi_den == 0) {
        1
    } else {
        1 - max(excess, 0) / cfi_den
    }

    # TLI denominator is the baseline excess-ratio (T0 - D0)/D0; it is
    # nonpositive/undefined exactly when excess0 <= 0 (D0 > 0 is enforced).
    tli <- if (excess0 <= 0) NA_real_ else 1 - (excess / D_pooled) / (excess0 / D0_pooled)

    list(cfi = cfi, tli = tli)
}

#' Compute the sample-size-weighted RMS summary of per-cluster SRMR
#'
#' `sqrt(sum(w_j * srmr_j^2) / sum(w_j))` over a cohort of clusters with
#' finite, nonnegative SRMR values and positive finite weights.
#'
#' @param srmr Numeric vector of per-cluster SRMR values (may contain NA).
#' @param w Numeric vector of weights (same length as `srmr`).
#'
#' @return A list with `value` (the RMS summary or NA) and `n_used` (number
#'   of values entering the summary).
#' @keywords internal
.srmr_rms_summary <- function(srmr, w) {
    usable <- is.finite(srmr) & srmr >= 0 & is.finite(w) & w > 0
    n_used <- sum(usable)
    if (n_used == 0L) {
        return(list(value = NA_real_, n_used = 0L))
    }
    list(
        value = sqrt(sum(w[usable] * srmr[usable]^2) / sum(w[usable])),
        n_used = n_used
    )
}

#' Check robust-index provenance for the selected cluster cohort
#'
#' Robust pooled indices require configural, independent fits with known
#' effective/original estimators, test family, likelihood, missing-data mode,
#' and categorical status. The accepted original estimators are ML/MLM/MLR
#' with effective ML and one homogeneous supported mean-bias test.
#'
#' @param results A `cluster_fit` data frame with provenance metadata.
#' @param rows Integer row indices in the fixed target pooling cohort.
#' @param yuan2017 Logical. Require Wishart MLM with the Satorra-Bentler test.
#'
#' @return A list with `eligible` and `reason`.
#' @keywords internal
.robust_pool_eligibility <- function(results, rows, yuan2017 = FALSE) {
    if (!inherits(results, "cluster_fit")) {
        return(list(eligible = FALSE,
                    reason = "Robust pooled indices require cluster_fit provenance metadata."))
    }
    constraint <- attr(results, "constraint")
    n_constrained <- attr(results, "n_constrained")
    if (is.null(constraint) || !identical(constraint, "none") ||
        is.null(n_constrained) || length(n_constrained) != 1L ||
        !is.finite(n_constrained) || n_constrained != 0) {
        return(list(
            eligible = FALSE,
            reason = paste(
                "Robust pooled indices require a configural fit with known",
                "n_constrained = 0; constrained or unverified fits are unsupported."
            )
        ))
    }
    cluster_ids <- .pool_cluster_ids(results)[rows]
    if (is.null(cluster_ids) || anyNA(cluster_ids) ||
        any(!nzchar(trimws(cluster_ids))) || anyDuplicated(cluster_ids)) {
        return(list(eligible = FALSE,
                    reason = "Robust pooled indices require unique, known cluster IDs."))
    }
    provenance <- attr(results, "provenance")
    if (!is.list(provenance)) {
        return(list(eligible = FALSE,
                    reason = "Per-cluster robust provenance is missing or incomplete."))
    }
    provenance_names <- names(provenance)
    if (!is.null(provenance_names)) {
        if (anyDuplicated(provenance_names) || !all(cluster_ids %in% provenance_names)) {
            return(list(
                eligible = FALSE,
                reason = paste(
                    "Per-cluster robust provenance is missing or ambiguous for",
                    "one or more included cluster IDs."
                )
            ))
        }
        # Named provenance survives ordinary data-frame row permutations and
        # subsets; match by the original cluster ID rather than stale position.
        selected <- provenance[match(cluster_ids, provenance_names)]
    } else {
        if (length(provenance) != nrow(results)) {
            return(list(eligible = FALSE,
                        reason = "Per-cluster robust provenance is missing or incomplete."))
        }
        selected <- provenance[rows]
    }
    checks <- lapply(selected, .robust_provenance_guard)
    bad <- which(!vapply(checks, `[[`, logical(1), "eligible"))
    if (length(bad)) {
        reason <- checks[[bad[1L]]]$reason
        return(list(
            eligible = FALSE,
            reason = paste0(
                "Robust provenance is unsupported for cluster '",
                cluster_ids[bad[1L]], "': ", reason, "."
            )
        ))
    }
    if (yuan2017 && !all(vapply(selected, function(p) {
        parts <- .provenance_test_parts(p)
        identical(p$estimator, "MLM") && identical(p$likelihood, "wishart") &&
            identical(parts[parts != "standard"], "satorra.bentler")
    }, logical(1)))) {
        return(list(
            eligible = FALSE,
            reason = "Experimental robust-plus-Yuan2017 indices require Wishart MLM with the Satorra-Bentler test."
        ))
    }
    signature <- vapply(selected, function(p) {
        parts <- .provenance_test_parts(p)
        paste(
            p$estimator, p$estimator.effective,
            parts[parts != "standard"], p$likelihood,
            p$missing, p$categorical, sep = "|"
        )
    }, character(1))
    if (length(unique(signature)) != 1L) {
        return(list(
            eligible = FALSE,
            reason = "Robust estimator/test/likelihood/data provenance differs across included clusters."
        ))
    }
    list(eligible = TRUE, reason = "")
}

#' Compute the summed mean-bias contribution for raw robust statistics
#'
#' A genuinely saturated block (`T = d = 0`) contributes exactly zero and
#' requires no estimable scaling factor. Other blocks require positive df and
#' a finite positive overall scaling factor. Zero df with nonzero statistic,
#' or any invalid required input, makes the result unavailable rather than
#' silently excluding a cluster.
#'
#' @param chisq Raw per-cluster chi-square statistics.
#' @param df Original per-cluster model degrees of freedom.
#' @param factor Overall per-cluster robust scaling factors.
#'
#' @return A list with `bias` (sum of c_j*d_j or NULL) and `reason`.
#' @keywords internal
.robust_bias_sum <- function(chisq, df, factor) {
    real_vector <- function(x) is.numeric(x) && !is.complex(x) && is.null(dim(x))
    if (!real_vector(chisq) || !real_vector(df) || !real_vector(factor) ||
        length(chisq) != length(df) || length(chisq) != length(factor) ||
        length(chisq) == 0L) {
        return(list(bias = NULL, reason = "Robust statistics, dfs, or scaling factors have incompatible lengths."))
    }
    if (any(!is.finite(chisq) | chisq < 0) ||
        any(!is.finite(df) | df < 0)) {
        return(list(bias = NULL, reason = "Raw robust chi-square statistics and dfs must be finite and nonnegative."))
    }
    saturated <- df == 0 & chisq == 0
    inconsistent_zero_df <- df == 0 & chisq != 0
    if (any(inconsistent_zero_df)) {
        return(list(bias = NULL, reason = "A zero-df robust block has a nonzero chi-square and is not a valid saturated block."))
    }
    nonsaturated <- !saturated
    if (any(nonsaturated & (!is.finite(factor) | factor <= 0))) {
        return(list(bias = NULL, reason = "A nonsaturated robust block lacks a finite positive overall scaling factor."))
    }
    bias <- sum(factor[nonsaturated] * df[nonsaturated])
    if (!is.finite(bias)) {
        return(list(bias = NULL, reason = "The summed robust mean-bias contribution is nonfinite."))
    }
    list(bias = bias, reason = "")
}

#' Compute robust pooled RMSEA/CFI/TLI for an included cluster cohort
#'
#' Uses raw target and baseline statistics and each side's own overall robust
#' scaling factors. The cohort is fixed by the selected omnibus pooling inputs;
#' missing robust ingredients make the requested index unavailable rather
#' than shrinking the cohort. Baseline ingredients are required only for CFI
#' and TLI, not robust RMSEA.
#'
#' @param results The per-cluster results.
#' @param rows Integer rows in the selected omnibus cohort.
#' @param fit_indices Requested robust index names.
#' @param likelihood Effective likelihood convention.
#' @param selected_chisq_col Effective selected target statistic column.
#' @param correction Empty for uncorrected indices, `"swain"`,
#'   `"yuan2015"`, or `"yuan2017"` for the experimental target-only
#'   variants.
#' @return A list with index values and named `methods`/`notes` vectors.
#' @keywords internal
.compute_robust_indices <- function(results, rows, fit_indices, likelihood,
                                    selected_chisq_col, correction = "") {
    corrected <- nzchar(correction)
    yuan2017 <- correction == "yuan2017"
    label <- switch(correction, swain = "Swain", yuan2015 = "Yuan2015",
        yuan2017 = "Yuan2017", "")
    index_names <- switch(correction, swain = .robust_swain_index_names,
        yuan2015 = .robust_yuan2015_index_names,
        yuan2017 = .robust_yuan2017_index_names, .robust_index_names)
    rmsea_index <- index_names[1L]
    cfi_index <- index_names[2L]
    tli_index <- switch(correction, yuan2015 = "tli.robust.yuan2015",
        yuan2017 = "tli.robust.yuan2017", "tli.robust")
    requested <- intersect(index_names, fit_indices)
    values <- stats::setNames(as.list(rep(NA_real_, length(requested))), requested)
    methods <- notes <- character(0)
    if (!length(requested)) {
        return(list(values = values, methods = methods, notes = notes))
    }

    note_all <- function(reason, indexes = requested) {
        list(
            values = values,
            methods = methods,
            notes = stats::setNames(rep(reason, length(indexes)), indexes)
        )
    }

    # Gate on the effective column, not use_swain (which can fall back).
    if (!corrected && .chisq_correction_suffix(selected_chisq_col) %in% c("swain", "yuan2015")) {
        selected_label <- if (endsWith(selected_chisq_col, ".swain")) "Swain" else "Yuan2015"
        return(note_all(
            paste0("Robust-plus-", selected_label, " is not computed under the uncorrected index names: select the corresponding base statistic with `use_swain = FALSE`.")
        ))
    }
    eligible_columns <- if (yuan2017) "chisq.scaled.yuan2017" else
        paste0(c("chisq.", "chisq.scaled."), correction)
    if (corrected && !selected_chisq_col %in% eligible_columns) {
        return(note_all(
            paste0("Experimental robust-plus-", label, " indices require a selected ",
                   label, "-corrected target statistic; pooling selected ",
                   if (!nzchar(.chisq_correction_suffix(selected_chisq_col))) {
                       "an uncorrected column."
                   } else "a different correction or statistic family.")
        ))
    }

    eligibility <- .robust_pool_eligibility(results, rows, yuan2017 = yuan2017)
    if (!eligibility$eligible) {
        return(note_all(eligibility$reason))
    }
    provenance <- attr(results, "provenance")
    provenance_names <- names(provenance)
    first_cluster <- .pool_cluster_ids(results)[rows[1L]]
    first_provenance <- if (!is.null(provenance_names) &&
                            first_cluster %in% provenance_names) {
        provenance[[match(first_cluster, provenance_names)]]
    } else {
        provenance[[rows[1L]]]
    }
    robust_test <- .provenance_test_parts(first_provenance)
    robust_test <- robust_test[robust_test != "standard"]
    robust_method <- paste0(
        "approximate ", robust_test, " additive mean-bias correction"
    )
    if (is.null(likelihood)) likelihood <- first_provenance$likelihood
    if (!likelihood %in% c("wishart", "normal") ||
        !identical(likelihood, first_provenance$likelihood)) {
        return(note_all("Robust pooled indices require a known likelihood attribute consistent with per-cluster provenance."))
    }
    scaled_corrected <- corrected && startsWith(selected_chisq_col, "chisq.scaled.")
    stat_col <- if (corrected) selected_chisq_col else "chisq"
    df_col <- if (yuan2017 || (scaled_corrected && !"df" %in% names(results))) {
        "df.scaled"
    } else "df"
    if (!corrected && !all(c("n_j", stat_col, df_col) %in% names(results))) {
        return(note_all(
            "Robust pooled RMSEA requires raw `chisq`, original `df`, and `n_j`; request them in cluster_fit(fit_measures=...)."
        ))
    }

    n_j <- .pool_legacy_sizes(results, rows)
    if (is.null(n_j)) {
        if (corrected) {
            return(note_all(
                paste0("Experimental robust-plus-", label, " indices require numeric `n_j` values for every included cluster; retain the `n_j` column from cluster_fit().")
            ))
        }
        return(note_all(
            "Robust pooled indices require one numeric n_j value for every included cluster."
        ))
    }
    if (any(!is.finite(n_j) | n_j <= 0) ||
        (identical(likelihood, "wishart") && any(n_j - 1 <= 0))) {
        return(note_all(
            "Robust pooled indices require finite positive n_j and, under Wishart, finite positive n_j - 1 for every included cluster."
        ))
    }
    x <- results[rows, , drop = FALSE]
    T <- x[[stat_col]]
    d <- x[[df_col]]
    if (scaled_corrected && !yuan2017 && any(!is.finite(d) | x$df.scaled != d)) {
        return(note_all(paste0("Scaled robust-plus-", label, " requires the original target df, when present, to equal `df.scaled`. Use those columns from the same cluster_fit() results.")))
    }
    if (any(!is.finite(T) | T < 0) || any(!is.finite(d) | d < 0)) {
        return(note_all(
            "Robust pooled indices require finite nonnegative raw target chi-square and original df for every included cluster."
        ))
    }
    target_factor <- if ("chisq.scaling.factor" %in% names(x)) {
        x$chisq.scaling.factor
    } else {
        rep(NA_real_, nrow(x))
    }
    if (yuan2017) {
        # The e20 cohort has already verified the scaled statistic, df, and
        # SB factor; raw target columns are neither needed nor used.
        A <- sum(target_factor * (T - d))
    } else {
        target_bias <- .robust_bias_sum(T, d, target_factor)
        if (is.null(target_bias$bias)) {
            if (corrected && !"chisq.scaling.factor" %in% names(x) && any(d > 0)) {
                return(note_all(
                    paste0("Experimental robust-plus-", label, " indices require `chisq.scaling.factor` for nonsaturated targets; retain it from the scaled cluster_fit() results.")
                ))
            }
            return(note_all(paste0("Target ", target_bias$reason)))
        }
        if (scaled_corrected) {
            # Saturated blocks contribute zero even without an estimable scale.
            conversion <- replace(target_factor, d == 0, 1)
            raw_base <- x[["chisq"]]
            scaled_base <- x[["chisq.scaled"]]
            if (is.numeric(raw_base) && !is.complex(raw_base) &&
                is.numeric(scaled_base) && !is.complex(scaled_base)) {
                both_valid <- is.finite(raw_base) & raw_base >= 0 &
                    is.finite(scaled_base) & scaled_base >= 0
                raw_base <- raw_base[both_valid]
                scaled_raw_base <- scaled_base[both_valid] * conversion[both_valid]
                if (any(!is.finite(scaled_raw_base) |
                        abs(scaled_raw_base - raw_base) > 1e-7 * pmax(1, raw_base))) {
                    return(note_all(paste0("Scaled robust-plus-", label, " requires raw chi-square to equal scaled chi-square times the local scaling factor when both base statistics are available.")))
                }
            }
            T <- T * conversion
        }
        target_total <- sum(T)
        if (!is.finite(target_total)) {
            return(note_all("The summed raw target robust chi-square is nonfinite."))
        }
        A <- target_total - target_bias$bias
    }
    if (!is.finite(A)) {
        return(note_all("The target bias-adjusted robust excess is nonfinite."))
    }
    if (corrected) {
        robust_method <- paste("experimental", robust_method, "with target-only", label, "correction")
    }
    J <- nrow(x)
    N <- sum(n_j)
    if (!is.finite(N)) {
        return(note_all("The total robust-index sample size is nonfinite."))
    }
    E <- if (identical(likelihood, "wishart")) N - J else N
    D <- sum(d)

    if (rmsea_index %in% requested) {
        if (!is.finite(D) || D <= 0 || !is.finite(E) || E <= 0) {
            notes[[rmsea_index]] <- paste0(
                rmsea_index, " is NA: pooled original df D and effective sample size E must be finite and positive."
            )
        } else {
            values[[rmsea_index]] <- sqrt(J * max(A, 0) / (D * E))
            methods[[rmsea_index]] <- paste(
                robust_method, "using",
                if (corrected) "corrected target statistic on the raw scale" else "raw target chi-square",
                "minus summed c_j*d_j; multigroup normalization; E =",
                if (identical(likelihood, "wishart")) "N-J (Wishart)" else "N (normal)"
            )
        }
    }

    incremental <- intersect(c(cfi_index, tli_index), requested)
    if (length(incremental)) {
        baseline_required <- c("baseline.chisq", "baseline.df",
                               if (yuan2017) "baseline.chisq.scaling.factor")
        missing_base <- setdiff(baseline_required, names(results))
        if (length(missing_base)) {
            note <- if (corrected) paste0(
                "Robust-plus-", label, " CFI/TLI requires raw baseline chi-square, baseline df, and the baseline scaling factor (missing columns: ",
                paste(setdiff(unique(c(baseline_required, "baseline.chisq.scaling.factor")), names(results)),
                      collapse = ", "),
                "). Retain baseline components using `fit_measures = \"cfi.robust\"`."
            ) else paste0(
                "Robust CFI/TLI require raw baseline chi-square, baseline df, and baseline overall scaling factor for every included cluster (missing columns: ",
                paste(missing_base, collapse = ", "), "). Request baseline-relative fit measures in cluster_fit()."
            )
            for (idx in incremental) notes[[idx]] <- note
        } else {
            T0 <- x$baseline.chisq
            d0 <- x$baseline.df
            c0 <- if ("baseline.chisq.scaling.factor" %in% names(x)) {
                x$baseline.chisq.scaling.factor
            } else {
                rep(NA_real_, nrow(x))
            }
            baseline_bias <- .robust_bias_sum(T0, d0, c0)
            if (is.null(baseline_bias$bias)) {
                note <- paste0("Baseline ", baseline_bias$reason)
                if (corrected) {
                    note <- paste0(note, " Robust-plus-", label, " CFI/TLI need a valid baseline for every contributing cluster. Retain the baseline columns from cluster_fit(fit_measures = \"cfi.robust\").")
                }
                for (idx in incremental) notes[[idx]] <- note
            } else {
                baseline_total <- sum(T0)
                A0 <- baseline_total - baseline_bias$bias
                D0 <- sum(d0)
                if (!is.finite(baseline_total) || !is.finite(A0) || !is.finite(D0)) {
                    note <- "Baseline robust totals, bias-adjusted excess, and pooled df must be finite."
                    for (idx in incremental) notes[[idx]] <- note
                    return(list(values = values, methods = methods, notes = notes))
                }
                if (cfi_index %in% incremental) {
                    denom <- max(A, A0, 0)
                    values[[cfi_index]] <- if (denom == 0) 1 else 1 - max(A, 0) / denom
                    methods[[cfi_index]] <- paste(
                        robust_method,
                        "using matched",
                        if (corrected) "raw-scale target/baseline totals" else "raw target/baseline totals",
                        "and their separate summed c_j*d_j terms"
                    )
                }
                if (tli_index %in% incremental) {
                    if (!is.finite(D) || D <= 0 || !is.finite(D0) || D0 <= 0 ||
                        !is.finite(A0 / D0) || A0 / D0 <= 0) {
                        notes[[tli_index]] <- paste(tli_index,
                            "is NA: target/baseline pooled original df and the baseline bias-adjusted excess ratio must be positive and finite."
                        )
                    } else {
                        values[[tli_index]] <- 1 - (A / D) / (A0 / D0)
                        methods[[tli_index]] <- paste(
                            robust_method, "using matched",
                            if (corrected) "raw-scale target/baseline totals" else "raw target/baseline totals",
                            "and separate summed c_j*d_j terms; TLI is untruncated"
                        )
                    }
                }
            }
        }
    }

    list(values = values, methods = methods, notes = notes)
}

#' Compute Stage C pooled indices for a cluster_fit-shaped input
#'
#' Matches target and baseline cohorts on cluster IDs (rows with finite target
#' AND baseline statistics/df AND valid n_j), pools the totals over that
#' matched cohort, and applies the selected-statistic Swain convention: when
#' `use_swain` is active and Swain-corrected columns exist, the corrected
#' target and baseline columns are used as-is (they were corrected once
#' per cluster); no factor is reapplied. The pooled target df D is the cohort
#' df sum minus `n_con` (the caller's `n_constrained` adjustment, which is a
#' global count of shared parameters and therefore applies to any cohort of
#' the same constrained fits).
#'
#' @param results A data frame with columns `cluster`, `n_j`, the selected
#'   target chi-square/df columns (base and, optionally, `.swain`), and the
#'   matching-family baseline pair: `baseline.chisq`/`baseline.df` for the
#'   unscaled family, or `baseline.chisq.scaled`/`baseline.df.scaled` for the
#'   scaled family (the families are never mixed).
#' @param target_col The selected chi-square column, including a `.swain`
#'   suffix if the Swain-corrected statistics are selected.
#' @param ok Logical mask for the matched target and baseline cohort.
#' @param use_swain Logical. Reports an uncorrected fallback when the caller
#'   requested Swain but no Swain-corrected column was selected.
#' @param n_con Integer. Number of pooled parameters to subtract from the
#'   cohort target df (the `n_constrained` adjustment; 0 for unconstrained).
#' @param P Number of observed variables (required to compute the baseline
#'   Swain factor when a Swain-corrected target column is selected).
#' @param is_wishart Logical. TRUE when the Wishart likelihood is in effect
#'   (the baseline Swain factor then uses `n_j - 1` as the effective sample
#'   size).
#'
#' @return A list with:
#'   * `cfi`, `tli`: pooled values or NA with a `note` explaining NA results.
#'   * `methods`, `notes`: named character vectors keyed by requested index.
#' @keywords internal
.compute_pooled_cfi_tli <- function(results, target_col, ok, use_swain, n_con = 0L,
                                    P = NULL, is_wishart = FALSE) {
    notes <- character(0)
    methods <- character(0)

    chisq_col <- sub("\\.(swain|yuan|yuan2015|bartlett)$", "", target_col)
    df_col <- if (chisq_col == "chisq.scaled") "df.scaled" else "df"
    # Never mix raw and scaled families in the incremental indices.
    scaled_family <- chisq_col == "chisq.scaled"
    suffix <- if (scaled_family) ".scaled" else ""
    baseline_target_col <- paste0("baseline.chisq", suffix)
    baseline_df_col <- paste0("baseline.df", suffix)
    if (!all(c(baseline_target_col, baseline_df_col) %in% names(results))) {
        family <- if (scaled_family) "scaled" else "raw"
        other <- if (scaled_family) "raw" else "scaled"
        note <- sprintf(paste(
            "Pooled CFI/TLI unavailable: the %s family requires the %s baseline",
            "pair (%s, %s); %s baseline statistics are not compatible and are",
            "never mixed with a %s target. Re-run cluster_fit() requesting a",
            "baseline-relative fit measure so the matching statistics are collected."
        ), family, family, baseline_target_col, baseline_df_col, other, family)
        notes <- c(notes, cfi = note, tli = note)
        return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
    }
    # Swain selection: the target `.swain` column was already corrected once
    # per cluster at cluster_fit() time. The baseline chi-square is NOT
    # corrected, so its model-specific baseline Swain factor is computed here
    # (needs P; Gate 0: target and baseline factors are model-specific).
    correction <- .chisq_correction_suffix(target_col)
    label <- if (correction == "swain") "Swain" else "Yuan2015"

    if (!any(ok)) {
        note <- paste(
            "No clusters have complete, finite target and baseline",
            "chi-square/df with positive df and n_j; pooled CFI/TLI unavailable."
        )
        notes <- c(notes, cfi = note, tli = note)
        return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
    }

    cohort <- results[ok, , drop = FALSE]
    n_j <- cohort[["n_j"]]
    df_t <- cohort[[df_col]]
    df_b <- cohort[[baseline_df_col]]
    T_vec <- cohort[[target_col]]
    T0_vec <- cohort[[baseline_target_col]]

    # Family-consistent totals: for the scaled family, the omnibus pooling
    # reconstructs raw statistics per cluster and divides by the df-weighted
    # mean scaling factor; CFI/TLI totals follow the same convention so the
    # incremental indices are consistent with the pooled omnibus statistic.
    T_scale <- T0_scale <- NA_real_
    if (scaled_family) {
        missing_scaled <- setdiff(
            c("chisq.scaling.factor", "baseline.chisq.scaling.factor"),
            names(results)
        )
        if (length(missing_scaled) > 0L) {
            note <- paste0(
                "Pooled CFI/TLI unavailable: the scaled family requires ",
                "per-cluster target and baseline scaling factors (missing: ",
                paste(missing_scaled, collapse = ", "),
                "). Re-run cluster_fit() requesting the baseline-relative ",
                "measures so the baseline scaling factor is collected."
            )
            notes <- c(notes, cfi = note, tli = note)
            return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
        }
        c_t <- results[["chisq.scaling.factor"]][ok]
        c_b <- results[["baseline.chisq.scaling.factor"]][ok]
        if (!all(is.finite(c_t) & c_t > 0) || !all(is.finite(c_b) & c_b > 0)) {
            note <- paste(
                "Pooled CFI/TLI unavailable: the scaled family requires finite,",
                "positive target and baseline scaling factors."
            )
            notes <- c(notes, cfi = note, tli = note)
            return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
        }
        D_t_sum <- sum(df_t)
        D_b_sum <- sum(df_b)
        T_scale <- if (D_t_sum > 0) sum(c_t * df_t) / D_t_sum else NA_real_
        T0_scale <- if (D_b_sum > 0) sum(c_b * df_b) / D_b_sum else NA_real_
        if (is.na(T_scale) || is.na(T0_scale) || T_scale <= 0 || T0_scale <= 0) {
            note <- paste(
                "Pooled CFI/TLI unavailable: the pooled scaling factors are",
                "invalid (nonpositive df or scaling factors)."
            )
            notes <- c(notes, cfi = note, tli = note)
            return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
        }
    }

    method_label <- paste0("pooled totals (", target_col, " over matched baseline cohort)")

    if (correction %in% c("swain", "yuan2015")) {
        # The target column is already corrected; compute the SEPARATE
        # baseline factor now from the baseline dfs (model-specific; the
        # target factor is never reused). Requires P.
        if (is.null(P)) {
            note <- paste(
                paste0(label, "-selected pooled CFI/TLI unavailable: the number of"),
                "observed variables (P) is required to compute the",
                paste0("model-specific baseline ", label, " factor.")
            )
            notes <- c(notes, cfi = note, tli = note)
            return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
        }
        factor_fun <- if (correction == "swain") .swain_correction_factor else
            .yuan2015_correction_factor
        c_baseline <- factor_fun(
            cohort[[baseline_df_col]], n_j, P, n_minus = is_wishart
        )
        if (anyNA(c_baseline)) {
            note <- paste(
                "Baseline", label, "factors are NA for some cohort clusters",
                paste0("(invalid df/n_j/P inputs); pooled ", label, "-selected CFI/TLI"),
                "unavailable."
            )
            notes <- c(notes, cfi = note, tli = note)
            return(list(cfi = NA_real_, tli = NA_real_, methods = methods, notes = notes))
        }
        T0_vec <- T0_vec * c_baseline
        method_label <- paste0(
            if (correction == "yuan2015") "heuristic ",
            "pooled ", label, "-corrected totals (target ", target_col,
            " corrected per cluster; separate model-specific baseline ", label, " factor; ",
            if (isTRUE(is_wishart)) "n_j - 1" else "n_j",
            " effective sample size)"
        )
    } else {
        if (isTRUE(use_swain)) {
            method_label <- paste0(method_label, " (uncorrected: no Swain columns available)")
        }
    }

    T_pooled <- sum(T_vec)
    T0_pooled <- sum(T0_vec)
    if (scaled_family) {
        # Reconstruct the df-weighted scaled totals exactly like the omnibus
        # scaled pooling: sum(raw) / df-weighted mean scaling factor.
        T_pooled <- sum(T_vec * c_t) / T_scale
        T0_pooled <- sum(T0_vec * c_b) / T0_scale
    }
    D_final <- sum(df_t) - n_con
    D0_final <- sum(df_b)
    # When the caller adjusted the target df (n_constrained), the baseline df
    # is left unadjusted: the baseline independence model shares no pooled
    # parameters, so no subtraction applies to D0.
    vals <- .pooled_cfi_tli(T_pooled, D_final, T0_pooled, D0_final)
    methods <- c(cfi = method_label, tli = method_label)
    if (is.na(vals$cfi)) {
        notes <- c(notes, cfi = paste(
            "Pooled CFI is NA: the cohort target df is nonpositive after the",
            "n_constrained adjustment, or pooled totals/df are invalid."
        ))
    }
    if (is.na(vals$tli)) {
        note <- paste(
            "Pooled TLI is NA: the cohort target df is nonpositive or the",
            "baseline excess ratio (T0 - D0)/D0 is nonpositive or undefined."
        )
        notes <- c(notes, tli = note)
    }
    list(cfi = vals$cfi, tli = vals$tli, methods = methods, notes = notes)
}

#' Check ordinary pooled CFI/TLI cohort compatibility
#'
#' The ordinary incremental indices combine target and baseline statistics
#' from the same fits, so the included clusters must have unique, known IDs
#' and homogeneous fitting provenance (likelihood convention and robust test
#' family must not differ across the cohort). Plain data frames without
#' provenance metadata are accepted (compatibility convention), but any
#' available provenance must be internally consistent.
#'
#' @param results The cluster_fit-shaped input.
#' @param rows Integer row indices of the candidate cohort (complete target
#'   and baseline pairs).
#'
#' @return A list with `eligible` and `reason`.
#' @keywords internal
.ordinary_cfi_tli_eligibility <- function(results, rows) {
    if (!length(rows)) {
        return(list(
            eligible = FALSE,
            reason = paste(
                "No clusters have complete, finite target and matching-family",
                "baseline statistics with positive dfs and n_j; pooled CFI/TLI",
                "are unavailable."
            )
        ))
    }
    cluster_ids <- .pool_cluster_ids(results)[rows]
    if (is.null(cluster_ids) || anyNA(cluster_ids) ||
        any(!nzchar(trimws(cluster_ids))) || anyDuplicated(cluster_ids)) {
        return(list(
            eligible = FALSE,
            reason = paste(
                "Pooled CFI/TLI require unique, known cluster IDs; duplicate",
                "or missing IDs prevent matching target and baseline cohorts."
            )
        ))
    }
    provenance <- attr(results, "provenance")
    if (is.null(provenance)) {
        return(list(eligible = TRUE, reason = ""))
    }
    if (!is.list(provenance)) {
        return(list(
            eligible = FALSE,
            reason = paste(
                "Per-cluster provenance is malformed; expected a named list",
                "of fitting metadata for pooled CFI/TLI."
            )
        ))
    }
    provenance_names <- names(provenance)
    has_names <- !is.null(provenance_names)
    if (has_names) {
        if (anyDuplicated(provenance_names) || !all(cluster_ids %in% provenance_names)) {
            return(list(
                eligible = FALSE,
                reason = paste(
                    "Per-cluster provenance is missing or ambiguous for one or",
                    "more included cluster IDs; pooled CFI/TLI are unavailable."
                )
            ))
        }
        selected <- provenance[match(cluster_ids, provenance_names)]
    } else {
        if (length(provenance) != nrow(results)) {
            return(list(
                eligible = FALSE,
                reason = paste(
                    "Per-cluster provenance is incomplete; pooled CFI/TLI",
                    "cannot verify fitting compatibility."
                )
            ))
        }
        selected <- provenance[rows]
    }
    # Validate each field before constructing signatures. Pasting missing
    # values would turn NA into the literal string "NA" and can falsely make
    # unknown provenance look homogeneous.
    fields_valid <- vapply(selected, function(p) {
        is.list(p) &&
            is.character(p$likelihood) && length(p$likelihood) == 1L &&
            !is.na(p$likelihood) && p$likelihood %in% c("wishart", "normal") &&
            is.character(p$test) && length(p$test) == 1L &&
            !is.na(p$test) && nzchar(p$test)
    }, logical(1))
    if (!all(fields_valid)) {
        return(list(
            eligible = FALSE,
            reason = paste(
                "Per-cluster provenance is incomplete or unknown (likelihood",
                "and test family must be known); pooled CFI/TLI are unavailable."
            )
        ))
    }
    signature <- vapply(selected, function(p) {
        paste(p$likelihood, paste(.provenance_test_parts(p), collapse = ","), sep = "|")
    }, character(1))
    if (length(unique(signature)) != 1L) {
        return(list(
            eligible = FALSE,
            reason = paste(
                "Fitting provenance (likelihood convention or robust test",
                "family) differs across the included clusters; pooled CFI/TLI",
                "would mix incompatible statistic families and are unavailable."
            )
        ))
    }
    list(eligible = TRUE, reason = "")
}

#' Attach Stage C optional indices to a pooled result
#'
#' Computes the requested optional indices (pooled CFI/TLI, weighted-RMS SRMR)
#' and attaches `fit_index_methods` / `fit_index_notes` attributes. Robust
#' indices use raw target/baseline statistics and separate model/baseline
#' mean-bias terms only for the supported configural provenance. Unsupported
#' robust cases, including effective Swain selection, produce NA with a
#' diagnostic.
#'
#' @param cluster_results The original input (cluster_fit or data frame).
#' @param pooled The pooled one-row data frame built so far (its `df` already
#'   includes the caller's n_constrained adjustment).
#' @param fit_indices Character vector of requested optional indices (may be
#'   NULL or empty).
#' @param columns Output of `.pool_chisq_columns()` for the selected
#'   chi-square/df columns.
#' @param use_swain Logical as passed to `pool_cluster_chisq()`.
#' @param n_constrained Validated number of reused reference parameters.
#' @param omnibus Logical mask for the rows contributing to the omnibus.
#' @param swain_saturated Logical mask for verified saturated Swain
#'   contributors, whose zero-df targets may be matched with their baselines.
#'
#' @return The pooled data frame with optional index columns and attributes
#'   added (returned unchanged when no indices are requested).
#' @keywords internal
.apply_stage_c_indices <- function(cluster_results, pooled, fit_indices,
                                    columns, use_swain, n_constrained, omnibus,
                                    swain_saturated) {
    if (is.null(fit_indices) || length(fit_indices) == 0L) {
        return(pooled)
    }

    requested <- unique(fit_indices)
    requested <- .stage_c_index_order[.stage_c_index_order %in% requested]

    methods <- character(0)
    notes <- character(0)
    correction <- .chisq_correction_suffix(columns$chisq)
    if (correction == "yuan2017" && !isTRUE(columns$is_fiml_sb)) {
        allowed <- c("srmr.rms", .robust_yuan2017_index_names)
        unsupported <- setdiff(requested, allowed)
        if (length(unsupported)) {
            note <- paste0(
                "Pooled fit indices are not available for Yuan 2017-corrected statistics; ",
                "only srmr.rms and experimental robust-plus-Yuan2017 indices (",
                paste(.robust_yuan2017_index_names, collapse = ", "),
                ") are supported."
            )
            for (idx in unsupported) {
                pooled[[idx]] <- NA_real_
                notes[[idx]] <- note
            }
            requested <- intersect(requested, allowed)
        }
    }
    if (correction %in% c("yuan2005", "bartlett") && !isTRUE(columns$is_fiml_sb)) {
        incremental <- intersect(requested, c("cfi", "tli"))
        if (length(incremental)) {
            note <- paste0(
                "Pooled CFI/TLI are not supported for ", correction,
                "-corrected statistics: the baseline correction policy is undefined."
            )
            for (idx in incremental) {
                pooled[[idx]] <- NA_real_
                notes[[idx]] <- note
            }
            requested <- setdiff(requested, incremental)
        }
    }
    if (isTRUE(columns$is_fiml_sb)) {
        unsupported <- setdiff(requested, "srmr.rms")
        for (idx in unsupported) {
            pooled[[idx]] <- NA_real_
            notes[[idx]] <- "No matching baseline or robust fit index is defined for SB-FIML pooling."
        }
        requested <- intersect(requested, "srmr.rms")
    }

    yuan2005_indices <- intersect(requested, .yuan2005_index_names)
    if (length(yuan2005_indices)) {
        yuan2005 <- .pool_yuan2005_indices(cluster_results, omnibus, columns$chisq, use_swain,
                                  n_constrained)
        for (idx in yuan2005_indices) {
            pooled[[idx]] <- yuan2005$values[[sub("\\.yuan2005$", "", idx)]] %||% NA_real_
            note <- yuan2005$reason
            if (is.null(note)) {
                methods[[idx]] <- .yuan2005_index_method
                if (is.na(pooled[[idx]])) note <- paste(
                    "Undefined for the pooled target and ordinary independence baseline.")
            }
            if (!is.null(note)) notes[[idx]] <- note
        }
        if (is.null(yuan2005$reason)) {
            attr(pooled, "yuan2005_cfi_tli_included_clusters") <- .pool_cluster_ids(cluster_results)[omnibus]
        }
        requested <- setdiff(requested, yuan2005_indices)
    }

    likelihood <- tolower(as.character(attr(cluster_results, "likelihood") %||% "wishart"))
    is_wishart <- !isTRUE(columns$is_fiml_sb) && !identical(likelihood, "normal")
    P <- attr(cluster_results, "P")
    n_j <- .pool_legacy_sizes(cluster_results)
    size_note <- "The per-cluster `n_j` column is missing or is not a real numeric vector."

    # --- pooled CFI/TLI ---
    if (any(c("cfi", "tli") %in% requested)) {
        ids <- .pool_cluster_ids(cluster_results)
        attr(pooled, "cfi_tli_included_clusters") <- ids[FALSE]
        # Scaled-family frames may carry only the scaled baseline pair;
        # the raw pair is required otherwise. (Real cluster_fit() results
        # always inject both families.)
        has_scaled_baseline <- all(c(
            "baseline.chisq.scaled", "baseline.df.scaled"
        ) %in% names(cluster_results))
        has_baseline <- if (has_scaled_baseline) {
            TRUE
        } else {
            all(c("baseline.chisq", "baseline.df") %in% names(cluster_results))
        }
        if (is.null(n_j)) {
            for (idx in intersect(requested, c("cfi", "tli"))) {
                pooled[[idx]] <- NA_real_
                notes[[idx]] <- paste("Pooled CFI/TLI unavailable:", size_note)
            }
            attr(pooled, "cfi_tli_cohort_note") <- sprintf(
                "Ordinary CFI/TLI match 0 of %d omnibus contributors; %s",
                sum(omnibus), size_note
            )
        } else if (!has_baseline) {
            note <- paste(
                "Pooled CFI/TLI unavailable: baseline statistics are missing. ",
                "Re-run cluster_fit() with fit_measures requesting a ",
                "baseline-relative index (e.g., fit_measures = c('chisq', 'df', ",
                "'pvalue', 'rmsea', 'cfi')) so the per-cluster baseline ",
                "chi-square and df are collected."
            )
            if ("cfi" %in% requested) {
                pooled$cfi <- NA_real_
                notes[["cfi"]] <- note
            }
            if ("tli" %in% requested) {
                pooled$tli <- NA_real_
                notes[["tli"]] <- note
            }
            attr(pooled, "cfi_tli_cohort_note") <- sprintf(
                "Ordinary CFI/TLI match 0 of %d omnibus contributors; matching baseline columns are unavailable.",
                sum(omnibus)
            )
        } else {
            base_chisq_col <- sub("\\.(swain|yuan|yuan2015|bartlett)$", "", columns$chisq)
            selected_target <- columns$chisq
            scaled_family <- base_chisq_col == "chisq.scaled"
            baseline_chisq_col <- if (scaled_family) {
                "baseline.chisq.scaled"
            } else {
                "baseline.chisq"
            }
            baseline_df_col <- if (scaled_family) {
                "baseline.df.scaled"
            } else {
                "baseline.df"
            }
            target_df_col <- columns$df
            valid_measure <- function(col, strictly_positive = TRUE) {
                val <- cluster_results[[col]]
                if (is.null(val)) return(rep(FALSE, nrow(cluster_results)))
                is.finite(val) & (if (strictly_positive) val > 0 else val >= 0)
            }
            target_ok <- omnibus & valid_measure(selected_target, FALSE) &
                (valid_measure(target_df_col) | swain_saturated) & is.finite(n_j) & n_j > 0
            baseline_ok <- valid_measure(baseline_chisq_col, FALSE) &
                valid_measure(baseline_df_col)
            matched <- target_ok & baseline_ok
            scaling_ok <- !scaled_family || all((valid_measure("chisq.scaling.factor") &
                valid_measure("baseline.chisq.scaling.factor"))[matched])
            missing_pair <- !all(c(baseline_chisq_col, baseline_df_col) %in%
                names(cluster_results))
            eligibility <- if (missing_pair || !scaling_ok) {
                # Let the computation helper return its specific family-mismatch
                # or scaling diagnostic; there is no compatible baseline cohort.
                list(eligible = TRUE, reason = "")
            } else {
                .ordinary_cfi_tli_eligibility(
                    cluster_results, which(matched)
                )
            }
            contributed <- FALSE
            if (!eligibility$eligible) {
                if ("cfi" %in% requested) {
                    pooled$cfi <- NA_real_
                    notes[["cfi"]] <- eligibility$reason
                }
                if ("tli" %in% requested) {
                    pooled$tli <- NA_real_
                    notes[["tli"]] <- eligibility$reason
                }
            } else {
                res <- .compute_pooled_cfi_tli(
                    cluster_results, selected_target, matched, use_swain,
                    n_con = n_constrained, P = P, is_wishart = is_wishart
                )
                contributed <- length(res$methods) > 0L
                if (contributed) {
                    attr(pooled, "cfi_tli_included_clusters") <- ids[matched]
                }
                for (idx in intersect(requested, c("cfi", "tli"))) {
                    pooled[[idx]] <- res[[idx]]
                    if (idx %in% names(res$methods)) methods[[idx]] <- res$methods[[idx]]
                    if (idx %in% names(res$notes)) notes[[idx]] <- res$notes[[idx]]
                }
            }
            if (any(matched) && !contributed) {
                attr(pooled, "cfi_tli_cohort_note") <- sprintf(
                    paste0("Ordinary CFI/TLI found %d candidate matches among %d omnibus ",
                           "contributors; none contributed to CFI/TLI."),
                    sum(matched), sum(omnibus)
                )
            } else if (any(omnibus & !matched)) {
                attr(pooled, "cfi_tli_cohort_note") <- sprintf(
                    paste0("Ordinary CFI/TLI match %d of %d omnibus contributors; ",
                           "%d lacked valid matching baseline statistics."),
                    sum(matched), sum(omnibus), sum(omnibus & !baseline_ok))
            }
        }
    }

    # --- srmr.rms ---
    if ("srmr.rms" %in% requested) {
        if ("srmr" %in% names(cluster_results) && is.null(n_j)) {
            pooled$srmr.rms <- NA_real_
            notes[["srmr.rms"]] <- paste("srmr.rms is NA:", size_note)
        } else if ("srmr" %in% names(cluster_results)) {
            srmr <- cluster_results[["srmr"]]
            w <- if (is_wishart) n_j - 1 else n_j
            summ <- .srmr_rms_summary(srmr, w)
            pooled$srmr.rms <- summ$value
            # Stage C requires srmr.rms to report its own cohort size; the
            # summed weight (the effective sample size of the summary) is
            # reported too, since the srmr.rms cohort can differ from the
            # omnibus pooling cohort.
            w_total <- if (summ$n_used > 0L) {
                sum(w[is.finite(srmr) & srmr >= 0 & is.finite(w) & w > 0])
            } else {
                NA_real_
            }
            methods[["srmr.rms"]] <- paste0(
                "sample-size-weighted RMS of per-cluster srmr (w_j = ",
                if (is_wishart) "n_j - 1" else "n_j",
                ", ", summ$n_used, " of ", nrow(cluster_results),
                " clusters used, total weight ",
                format(w_total, digits = 6, scientific = FALSE), ")"
            )
            if (is.na(summ$value)) {
                notes[["srmr.rms"]] <- paste(
                    "srmr.rms is NA: no clusters have finite, nonnegative srmr",
                    "values with positive finite weights."
                )
            } else if (summ$n_used < nrow(cluster_results)) {
                notes[["srmr.rms"]] <- sprintf(
                    "srmr.rms uses %d of %d clusters (excludes missing/nonfinite/invalid srmr or weights).",
                    summ$n_used, nrow(cluster_results)
                )
            }
        } else {
            pooled$srmr.rms <- NA_real_
            notes[["srmr.rms"]] <- paste(
                "srmr.rms is NA: no per-cluster 'srmr' column is available. ",
                "Re-run cluster_fit() with 'srmr' in fit_measures."
            )
        }
    }

    # --- robust pooled indices (Stage D) ---
    robust_requested <- intersect(requested, .robust_index_names)
    if (length(robust_requested)) {
        pool_chisq <- cluster_results[[columns$chisq]]
        pool_df <- cluster_results[[columns$df]]
        robust_rows <- is.finite(pool_chisq) & pool_chisq >= 0 &
            is.finite(pool_df) & pool_df >= 0
        # Do not apply the scaled-omnibus scaling-factor filter here. A row
        # with finite selected target statistic/df belongs to the robust
        # cohort even when its robust factor is missing; the robust helper
        # must report NA for invalid ingredients rather than silently shrinking
        # J/N/D by dropping that cluster.
        robust_result <- .compute_robust_indices(
            cluster_results, which(robust_rows), robust_requested,
            likelihood = attr(cluster_results, "likelihood"),
            selected_chisq_col = columns$chisq
        )
        for (idx in robust_requested) {
            pooled[[idx]] <- robust_result$values[[idx]] %||% NA_real_
        }
        methods <- c(methods, robust_result$methods)
        notes <- c(notes, robust_result$notes)
    }
    for (suffix in c("swain", "yuan2015", "yuan2017")) {
        corrected_requested <- intersect(requested, switch(suffix,
            swain = .robust_swain_index_names,
            yuan2015 = .robust_yuan2015_index_names,
            yuan2017 = .robust_yuan2017_index_names))
        if (!length(corrected_requested)) next
        # Unlike the uncorrected robust indices, use exactly the selected
        # corrected omnibus cohort, including any retained saturated blocks.
        corrected_result <- .compute_robust_indices(
            cluster_results, which(omnibus), corrected_requested,
            likelihood = attr(cluster_results, "likelihood"),
            selected_chisq_col = columns$chisq, correction = suffix
        )
        for (idx in corrected_requested) {
            pooled[[idx]] <- corrected_result$values[[idx]]
        }
        methods <- c(methods, corrected_result$methods)
        notes <- c(notes, corrected_result$notes)
    }

    if (length(methods) > 0L) {
        attr(pooled, "fit_index_methods") <- methods
    }
    if (length(notes) > 0L) {
        attr(pooled, "fit_index_notes") <- notes
    }
    pooled
}



.pool_global_satterthwaite <- function(results, use_swain, chisq_col,
                                       fit_indices, rmsea_ci) {
    fail <- function(message) stop(message, call. = FALSE)
    if (!identical(use_swain, FALSE)) fail("Global Satterthwaite pooling requires `use_swain = FALSE`.")
    if (!identical(rmsea_ci, FALSE)) fail("`rmsea_ci` must be FALSE for global Satterthwaite pooling.")
    if (!is.null(fit_indices) && length(fit_indices)) fail("Fit indices are unavailable for global Satterthwaite pooling.")
    if (!identical(attr(results, "constraint"), "none") ||
        !identical(attr(results, "n_constrained"), 0L)) {
        fail("Global Satterthwaite pooling requires `constraint = 'none'` and known `n_constrained = 0`.")
    }
    if (is.null(chisq_col)) chisq_col <- "chisq.scaled"
    if (!identical(chisq_col, "chisq.scaled")) {
        fail("Global Satterthwaite pooling requires `chisq_col = 'chisq.scaled'` for MLMVS.")
    }
    ids <- .pool_cluster_ids(results)
    if (is.null(ids) || anyNA(ids) || anyDuplicated(ids) || any(!nzchar(trimws(ids)))) {
        fail("Global Satterthwaite pooling requires unique known cluster IDs.")
    }
    if (!"admissible" %in% names(results)) {
        fail("Global Satterthwaite pooling requires per-cluster admissibility diagnostics.")
    }
    admissible <- results$admissible
    if (!is.logical(admissible) || anyNA(admissible) || any(!admissible)) {
        fail("Global Satterthwaite pooling requires admissible fits for every selected cluster.")
    }
    components <- attr(results, "test_components")
    provenance <- attr(results, "provenance")
    if (!is.list(components) || is.null(names(components)) ||
        anyDuplicated(names(components)) || !all(ids %in% names(components))) {
        fail("Unrounded per-cluster test components are missing; refit with the current cluster_fit version.")
    }
    if (!is.list(provenance) || is.null(names(provenance)) ||
        anyDuplicated(names(provenance)) || !all(ids %in% names(provenance))) {
        fail("Per-cluster fitting provenance is required for global Satterthwaite pooling.")
    }
    comp <- components[match(ids, names(components))]
    prov <- provenance[match(ids, names(provenance))]
    component_available <- vapply(comp, function(x) {
        is.list(x) && identical(x$component_status, "available") &&
            isTRUE(x$complete_data) &&
            identical(x$selected_test, "mean.var.adjusted")
    }, logical(1))
    if (any(!component_available)) {
        fail("Every selected cluster must have available MLMVS components and verified complete input data; select an explicit usable cohort with `clusters=`.")
    }
    if (any(!vapply(prov, function(x) {
        tests <- .provenance_test_parts(x)
        identical(x$estimator.effective, "ML") &&
            x$estimator %in% c("ML", "MLMVS") &&
            setequal(tests, c("standard", "mean.var.adjusted")) &&
            identical(x$likelihood %||% NA_character_, x$likelihood) &&
            x$likelihood %in% c("normal", "wishart") &&
            identical(x$missing, "listwise") &&
            identical(x$categorical, "FALSE")
    }, logical(1)))) {
        fail("Global Satterthwaite pooling supports only complete continuous ML/MLMVS fits using `mean.var.adjusted`.")
    }
    structural_mismatch <- function(field, expected) {
        any(!vapply(prov, function(x) identical(x[[field]], expected), logical(1)))
    }
    if (structural_mismatch("std.ov", "FALSE")) {
        fail("Global Satterthwaite pooling requires std.ov = FALSE (common observed units and origins).")
    }
    for (field in c("unweighted", "single.group", "single.level", "unbounded")) {
        if (structural_mismatch(field, "TRUE")) {
            fail(paste0("Global Satterthwaite pooling requires verified structural provenance: ", field, "."))
        }
    }
    known_component_text <- function(x) {
        required <- c("information", "observed_information", "h1_information",
                      "mimic", "df_convention")
        all(vapply(required, function(nm) is.character(x[[nm]]) &&
                   length(x[[nm]]) == 1L && !is.na(x[[nm]]) &&
                   nzchar(x[[nm]]) && !identical(x[[nm]], "NA"), logical(1)))
    }
    if (any(!vapply(comp, known_component_text, logical(1)))) {
        fail("Global Satterthwaite pooling requires known information and degrees-of-freedom provenance.")
    }
    settings_known <- vapply(comp, function(x) {
        info <- strsplit(x$information, ",", fixed = TRUE)[[1L]]
        observed <- strsplit(x$observed_information, ",", fixed = TRUE)[[1L]]
        h1 <- strsplit(x$h1_information, ",", fixed = TRUE)[[1L]]
        all(info %in% c("expected", "observed", "first.order")) &&
            all(observed %in% c("hessian", "observed", "first.order", "h1")) &&
            all(h1 %in% c("structured", "unstructured")) &&
            identical(tolower(x$mimic), "lavaan") &&
            identical(x$df_convention, "unrounded")
    }, logical(1))
    if (any(!settings_known)) fail("Information or df-rounding settings are unsupported or unknown; only unrounded lavaan MLMVS moments are accepted.")
    signatures <- vapply(comp, function(x) paste(x$information,
        x$observed_information, x$h1_information, x$mimic, x$df_convention,
        sep = "|"), character(1))
    if (length(unique(signatures)) != 1L) fail("Information settings must be homogeneous across clusters.")
    fit_signatures <- vapply(prov, function(x) paste(x$estimator, x$estimator.effective,
        x$likelihood, x$missing, x$categorical, sep = "|"), character(1))
    if (length(unique(fit_signatures)) != 1L) fail("Estimator, likelihood, and data provenance must be homogeneous across clusters.")
    field <- function(name) {
        values <- lapply(comp, `[[`, name)
        valid_shape <- vapply(values, function(x) is.numeric(x) && length(x) == 1L,
                              logical(1))
        if (any(!valid_shape)) fail("Each stored component field must be a scalar numeric value: `", name, "`.")
        vapply(values, as.numeric, numeric(1))
    }
    raw_T <- field("raw_statistic")
    model_df <- field("model_df")
    adjusted_T <- field("adjusted_statistic")
    local_df <- field("reference_df")
    scaling <- field("scaling_factor")
    m1 <- field("trace1")
    m2 <- field("trace2")
    if (any(!is.finite(raw_T) | raw_T < 0) || any(!is.finite(model_df) | model_df < 0)) {
        fail("Raw statistics and structural degrees of freedom must be finite and nonnegative.")
    }
    # lavaan can leave an O(1e-14) numerical residual for an exactly saturated
    # model. Treat only tiny absolute residuals as zero; larger values remain
    # invalid for a zero-df block.
    saturated <- model_df == 0 & raw_T <= 1e-10
    if (any(model_df == 0 & !saturated)) fail("A zero-df cluster has a nonzero raw statistic beyond numerical tolerance.")
    if (any(!saturated & (!is.finite(adjusted_T) | adjusted_T < 0))) {
        fail("Nonsaturated clusters require finite, nonnegative adjusted statistics.")
    }
    base_tests <- vapply(comp, function(x) as.character(x$base_test %||% NA_character_),
                         character(1))
    if (any(!saturated & !base_tests %in% "standard")) {
        fail("Nonsaturated MLMVS components must use the standard base test.")
    }
    nonsaturated <- !saturated
    if (any(nonsaturated & (!is.finite(m1) | !is.finite(m2) | m1 <= 0 | m2 <= 0 |
                            !is.finite(scaling) | scaling <= 0 | !is.finite(local_df) | local_df <= 0))) {
        fail("Nonsaturated clusters require positive finite trace, scale, and effective-df components.")
    }
    if (any(nonsaturated & (abs(scaling - m2 / m1) > 1e-6 * pmax(1, abs(scaling)) |
                            abs(local_df - m1^2 / m2) > 1e-6 * pmax(1, abs(local_df)) |
                            abs(adjusted_T - raw_T / scaling) > 1e-6 * pmax(1, abs(adjusted_T))))) {
        fail("Stored MLMVS statistics and moment components are inconsistent.")
    }
    raw_T[saturated] <- 0
    local_df[saturated] <- 0
    m1[saturated] <- 0
    m2[saturated] <- 0
    if (!any(nonsaturated)) {
        result <- data.frame(n_clusters = length(ids), chisq.scaled = 0,
            raw.chisq = 0, df = NA_real_, structural.df = 0,
            local.effective.df = 0, scaling.factor = NA_real_, M1 = 0,
            M2 = 0, p.value = NA_real_, rmsea = NA_real_,
            n_total = if ("n_j" %in% names(results)) sum(results$n_j) else NA_real_)
        attr(result, "pooling_note") <- "All selected clusters are saturated; no test is defined."
    } else {
        M1 <- sum(m1); M2 <- sum(m2); raw_sum <- sum(raw_T)
        structural_df <- sum(model_df)
        local_df_sum <- sum(local_df)
        global_scale <- M2 / M1
        global_df <- M1^2 / M2
        statistic <- raw_sum / global_scale
        if (!all(is.finite(c(M1, M2, raw_sum, structural_df, local_df_sum,
                             global_scale, global_df, statistic))) ||
            M1 <= 0 || M2 <= 0 || global_scale <= 0 || global_df <= 0) {
            fail("Global moment totals are invalid or overflowed.")
        }
        result <- data.frame(n_clusters = length(ids), chisq.scaled = statistic,
            raw.chisq = raw_sum, df = global_df,
            structural.df = structural_df,
            local.effective.df = local_df_sum, scaling.factor = global_scale,
            M1 = M1, M2 = M2,
            p.value = stats::pchisq(statistic, global_df, lower.tail = FALSE),
            rmsea = NA_real_,
            n_total = if ("n_j" %in% names(results)) sum(results$n_j) else NA_real_)
        attr(result, "pooling_note") <- paste(
            "Global Satterthwaite moment-matched chi-square is experimental and approximate.",
            "RMSEA and fit indices are not defined for this pooling mode."
        )
    }
    structure(result, class = c("cluster_fit_pooled", "data.frame"),
        n_clusters = nrow(results), chisq_col = "chisq.scaled",
        pooling = "satterthwaite", included_clusters = ids,
        constraint = "none", n_constrained = 0L)
}

#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.cluster_fit <- function(cluster_results, use_swain = TRUE,
                                           chisq_col = NULL, fit_indices = NULL,
                                           rmsea_ci = FALSE, conf_level = 0.90, ...,
                                           clusters = NULL,
                                           pooling = c("legacy", "satterthwaite")) {
    .validate_logical_flag(use_swain, "use_swain")
    pooling <- match.arg(pooling)
    if (pooling == "satterthwaite") {
        cluster_results <- .select_cluster_rows(cluster_results, clusters)
        if (.has_fiml_sb(cluster_results) || any(.is_sb_chisq_col(chisq_col))) {
            stop("Satterthwaite pooling is unsupported for SB-FIML; use pooling = 'legacy'.",
                 call. = FALSE)
        }
        return(.pool_global_satterthwaite(
            cluster_results, use_swain = use_swain, chisq_col = chisq_col,
            fit_indices = fit_indices, rmsea_ci = rmsea_ci
        ))
    }
    n_constrained <- .cluster_fit_constraint_count(cluster_results)
    pooled <- pool_cluster_chisq.default(cluster_results, use_swain = use_swain,
                                         chisq_col = chisq_col, fit_indices = fit_indices,
                                         rmsea_ci = rmsea_ci, conf_level = conf_level,
                                         clusters = clusters)

    pooled_chisq_col <- .identify_chisq_col(pooled)

    pooled <- structure(
        pooled,
        class = c("cluster_fit_pooled", "data.frame"),
        n_clusters = pooled$n_clusters,
        chisq_col = pooled_chisq_col,
        df = pooled$df,
        constraint = attr(cluster_results, "constraint"),
        adjust = attr(cluster_results, "adjust"),
        n_constrained = n_constrained
    )
    pooled
}

#' @rdname pool_cluster_chisq
#' @export
pool_cluster_chisq.cluster_lrt <- function(cluster_results, use_swain = TRUE,
                                           chisq_col = NULL, fit_indices = NULL,
                                           rmsea_ci = FALSE, conf_level = 0.90, ...,
                                           clusters = NULL,
                                           pooling = c("legacy", "satterthwaite")) {
    .validate_logical_flag(use_swain, "use_swain")
    pooling <- match.arg(pooling)
    if (pooling != "legacy") {
        stop("Global Satterthwaite pooling is not supported for cluster_lrt objects.",
             call. = FALSE)
    }
    original_ids <- .pool_cluster_ids(cluster_results)
    cluster_results <- .select_cluster_rows(cluster_results, clusters)
    .warn_subset_constrained(original_ids, cluster_results, clusters)
    if (isTRUE(rmsea_ci)) {
        stop("Pooled RMSEA confidence intervals are not supported for cluster_lrt objects.", call. = FALSE)
    }
    if (!is.logical(rmsea_ci) || length(rmsea_ci) != 1L || is.na(rmsea_ci)) {
        stop("`rmsea_ci` must be TRUE or FALSE.", call. = FALSE)
    }
    .validate_fit_indices(fit_indices, cluster_results, for_lrt = TRUE)
    if (!is.null(chisq_col)) {
        stop("`chisq_col` is not supported for cluster_lrt objects; use NULL.")
    }
    if (use_swain && "chisq.diff.swain" %in% names(cluster_results)) {
        chisq_col <- "chisq.diff.swain"
    } else if ("chisq.diff" %in% names(cluster_results)) {
        chisq_col <- "chisq.diff"
    } else {
        stop("No chi-square difference column found in cluster_lrt object.")
    }

    df_col <- "df.diff"
    if (!df_col %in% names(cluster_results)) {
        stop("No degrees of freedom column (", df_col, ") found in cluster_lrt object.")
    }

    valid <- is.finite(cluster_results[[chisq_col]]) & cluster_results[[chisq_col]] >= 0 &
        is.finite(cluster_results[[df_col]]) & cluster_results[[df_col]] > 0

    omitted <- .swain_omitted(cluster_results, chisq_col, df_col, valid)
    if (sum(valid) == 0) {
        if (!is.null(omitted)) {
            stop("No clusters have a valid Swain-corrected difference. ",
                 "Pool the uncorrected statistic with `use_swain = FALSE`.", call. = FALSE)
        }
        stop("No valid clusters available for pooling.")
    }

    J <- sum(valid)
    global_chisq <- sum(cluster_results[[chisq_col]][valid])
    n_constrained <- attr(cluster_results, "n_constrained") %||% 0L
    global_df <- max(0, sum(cluster_results[[df_col]][valid]) - n_constrained)

    n_j_vec <- .pool_legacy_sizes(cluster_results, valid)
    total_n <- if (is.null(n_j_vec)) NA_real_ else sum(n_j_vec)

    rmsea_n <- .pool_effective_n(total_n, J, attr(cluster_results, "likelihood"))

    result_df <- data.frame(
        n_clusters = J,
        chisq.diff.pooled = global_chisq,
        df = global_df,
        scaling.factor = NA_real_,
        p.value = if (global_df > 0) pchisq(global_chisq, df = global_df, lower.tail = FALSE) else NA_real_
    )

    # A difference statistic retains the single-group normalization.
    result_df$rmsea <- if (.pool_n_valid(n_j_vec)) {
        .pooled_rmsea(global_chisq, global_df, rmsea_n)
    } else {
        NA_real_
    }
    result_df$n_total <- total_n
    result_df <- .record_pool_source(
        result_df, cluster_results, chisq_col, use_swain, valid
    )

    if ("rmsea.diff.multigroup" %in% fit_indices) {
        idx <- "rmsea.diff.multigroup"
        issue <- .pooled_lrt_rmsea_issue(cluster_results, chisq_col, valid, n_j_vec)
        if (!nzchar(issue) && !is.finite(result_df$rmsea)) {
            issue <- "Positive effective sample size and usable contributor sample sizes are required."
        }
        result_df[[idx]] <- if (nzchar(issue)) NA_real_ else sqrt(J) * result_df$rmsea
        if (nzchar(issue)) {
            attr(result_df, "fit_index_notes") <- stats::setNames(issue, idx)
        } else {
            attr(result_df, "fit_index_methods") <- stats::setNames(
                "Multigroup RMSEA-D from the unscaled pooled LRT difference", idx
            )
        }
    }

    if (!is.null(omitted)) result_df <- .report_swain_omitted(result_df, omitted)

    structure(
        result_df,
        class = c("cluster_fit_pooled", "data.frame"),
        n_clusters = J,
        chisq_col = "chisq.diff.pooled",
        df = global_df,
        adjust = attr(cluster_results, "adjust"),
        n_constrained = n_constrained
    )
}

.pooled_lrt_rmsea_issue <- function(results, chisq_col, valid, n_j) {
    if (!identical(chisq_col, "chisq.diff")) {
        return("Swain-corrected differences are unsupported; use `use_swain = FALSE` for the uncorrected test.")
    }
    unknown <- "Unverified LRT provenance; recompute with `cluster_lrt()` from the original fitted objects."
    issue <- attr(results, "lrt_rmsea_endpoint_issue", exact = TRUE)
    if (!is.character(issue) || length(issue) != 1L || is.na(issue)) return(unknown)
    if (nzchar(issue)) return(issue)
    if (!isTRUE(attr(results, "n_constrained", exact = TRUE) == 0) ||
        !isTRUE(attr(results, "likelihood", exact = TRUE) %in% c("normal", "wishart"))) {
        return(unknown)
    }
    ids <- .pool_cluster_ids(results)[valid]
    if (!length(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
        return("Multigroup RMSEA-D requires unique, known contributing cluster IDs.")
    }
    checks <- attr(results, "lrt_rmsea_checks", exact = TRUE)
    if (!is.list(checks) || is.null(names(checks))) return(unknown)
    if (!.pool_n_valid(n_j)) return("Usable contributor sample sizes are required.")
    chisq <- results[[chisq_col]][valid]
    df <- results[["df.diff"]][valid]
    for (i in seq_along(ids)) {
        id <- ids[i]
        check <- checks[[id]]
        if (!is.list(check) || !is.character(check$issue) ||
            length(check$issue) != 1L || is.na(check$issue)) return(unknown)
        if (nzchar(check$issue)) return(paste0("Cluster '", id, "': ", check$issue))
        if (!identical(as.numeric(c(chisq[i], df[i], n_j[i])), check$values)) {
            return(paste0("Cluster '", id, "': statistic, df, or sample size differs from the verified LRT."))
        }
    }
    ""
}

#' Print a cluster_fit_pooled object
#'
#' @param x A `cluster_fit_pooled` object.
#' @param digits Number of significant digits for numeric columns.
#' @param ... Unused.
#'
#' @return Invisibly returns `x`.
#' @export
#' @method print cluster_fit_pooled
print.cluster_fit_pooled <- function(x, digits = 3, ...) {
    .reject_unversioned_yuan_result(x)
    chisq_col <- attr(x, "chisq_col", exact = TRUE) %||%
        .identify_chisq_col(x, required = FALSE)
    chisq_source <- attr(x, "chisq_source", exact = TRUE)
    source <- chisq_source %||% chisq_col
    scaled_family <- is.character(source) && length(source) == 1L &&
        startsWith(source, "chisq.scaled")
    present <- function(value) {
        is.numeric(value) && !is.complex(value) && length(value) == 1L && !is.na(value)
    }
    header_parts <- "<cluster_fit_pooled>"
    has_inference <- is.character(chisq_col) && length(chisq_col) == 1L &&
        chisq_col %in% names(x) && present(x[[chisq_col]]) &&
        present(x[["df"]]) && present(x[["p.value"]])
    if (has_inference) {
        header_parts <- sprintf(
            "Pooled chi-square(%g) = %s, p = %s",
            x[["df"]],
            format(x[[chisq_col]], digits = digits, scientific = FALSE),
            format.pval(x[["p.value"]], digits = digits, eps = 10^-digits)
        )
        if (identical(attr(x, "pooling"), "satterthwaite")) {
            header_parts <- paste0(header_parts, " [global Satterthwaite, approximate]")
        }
        p_value_note <- attr(x, "p_value_note")
        if (!is.null(p_value_note)) {
            header_parts <- paste0(header_parts, " [", p_value_note, "]")
        }
    }

    rmsea <- x[["rmsea"]]
    if (has_inference && present(rmsea)) {
        # The pooled RMSEA is computed from the selected statistic. Label the
        # scaled/SB families explicitly so it is not read as lavaan's robust
        # RMSEA, which uses a different (raw-excess) construction.
        rmsea_label <- if (identical(chisq_col, "chisq.diff.pooled")) {
            "RMSEA (LRT difference)"
        } else if (!is.null(attr(x, "rmsea_note", exact = TRUE))) {
            "RMSEA (empirical Yuan 2005 sensitivity)"
        } else if (scaled_family || grepl("sb\\.fiml", chisq_col)) {
            "RMSEA (scaled statistic)"
        } else {
            "RMSEA"
        }
        header_parts <- paste0(header_parts, ", ", rmsea_label, " = ",
                               format(rmsea, digits = digits, scientific = FALSE))
    }
    lower <- x[["rmsea.ci.lower"]]
    upper <- x[["rmsea.ci.upper"]]
    if (has_inference && present(lower) && present(upper)) {
        level <- attr(x, "rmsea_ci_conf_level") %||% NA_real_
        if (present(level) && is.finite(level) && is.finite(lower) && is.finite(upper)) {
            header_parts <- paste0(
                header_parts, ", ", format(100 * level), "% RMSEA CI = [",
                format(lower, digits = digits, scientific = FALSE),
                ", ",
                format(upper, digits = digits, scientific = FALSE), "]"
            )
        }
    }

    # Identify optional fit indices present in the result (NA values shown
    # as "unavailable" in the header; notes are printed after the table).
    index_cols <- intersect(
        c("cfi", "tli", "cfi.robust", "tli.robust", "rmsea.robust", "srmr.rms",
          .yuan2005_index_names, .robust_swain_index_names, .robust_yuan2015_index_names,
          .robust_yuan2017_index_names, "rmsea.diff.multigroup"),
        names(x)
    )
    for (idx in index_cols) {
        val <- x[[idx]]
        if (length(val) == 1L) {
            label <- if (scaled_family && idx %in% c("cfi", "tli")) {
                paste0(idx, " (scaled statistic)")
            } else {
                idx
            }
            header_parts <- paste0(
                header_parts, ", ", label, " = ",
                format(val, digits = digits, scientific = FALSE)
            )
        }
    }

    cat(header_parts, "\n", sep = "")

    formatted <- x
    num_cols <- vapply(formatted, is.numeric, logical(1))
    if (any(num_cols)) {
        num_names <- names(formatted)[num_cols]
        formatted_num <- as.data.frame(Map(
            .format_cluster_fit_column,
            formatted[num_cols],
            num_names,
            MoreArgs = list(digits = digits)
        ), stringsAsFactors = FALSE)
        colnames(formatted_num) <- num_names
        formatted[num_cols] <- formatted_num
    }

    print.data.frame(formatted, row.names = FALSE, quote = FALSE)

    if (!is.null(chisq_source)) {
        cat("\nPooled from `", chisq_source, "`.\n", sep = "")
    }
    if (any(.yuan2005_index_names %in% names(x)) &&
        any(.yuan2005_index_names %in% names(attr(x, "fit_index_methods")))) {
        cat(.yuan2005_index_method, ".\n", sep = "")
    }
    sensitivity <- attr(x, "yuan2005_sensitivity_clusters", exact = TRUE)
    if (length(sensitivity)) {
        cat("Empirical Yuan 2005 sensitivity (retained N), contributing clusters: ",
            paste(sensitivity, collapse = ", "), ".\n", sep = "")
    }
    fallback_note <- attr(x, "swain_fallback_note", exact = TRUE)
    if (!is.null(fallback_note)) cat(fallback_note, "\n", sep = "")
    notes <- attr(x, "fit_index_notes")
    if (!is.null(notes) && length(notes) > 0L) {
        cat("\nFit-index notes:\n")
        for (i in seq_along(notes)) {
            cat(sprintf("  - %s: %s\n", names(notes)[i], notes[i]))
        }
    }
    for (suffix in c("swain", "yuan2005", "yuan2015", "yuan2017", "bartlett")) {
        omitted <- attr(x, paste0(suffix, "_omitted"), exact = TRUE)
        if (!is.null(omitted)) cat("\n", omitted$text, "\n", sep = "")
        saturated <- attr(x, paste0(suffix, "_saturated_clusters"), exact = TRUE)
        if (length(saturated)) {
            cat("\n", .chisq_correction_label(suffix),
                " pooling retained saturated clusters as zero contributions: ",
                paste(saturated, collapse = ", "), ".\n", sep = "")
        }
    }
    pooling_note <- attr(x, "pooling_note")
    if (!is.null(pooling_note)) cat("\nPooling note: ", pooling_note, "\n", sep = "")
    for (key in c("constrained_cohort_note", "cfi_tli_cohort_note")) {
        note <- attr(x, key, exact = TRUE)
        if (!is.null(note)) cat("\n", note, "\n", sep = "")
    }
    ci_note <- attr(x, "rmsea_ci_note")
    if (!is.null(ci_note)) cat("\nRMSEA CI unavailable: ", ci_note, "\n", sep = "")

    invisible(x)
}

#' Identify the chi-square column name in a pooled results data frame
#'
#' Looks for known chi-square columns. Prioritizes:
#' 1. Swain-corrected columns (chisq.scaled.swain, chisq.diff.swain, chisq.swain)
#' 2. Scaled columns (chisq.scaled, chisq.diff.pooled)
#' 3. Unscaled columns (chisq)
#'
#' @param df A data frame from pool_cluster_chisq().
#' @param required Whether an absent chi-square column is an error.
#' @return Character string naming the chi-square column, or `NULL` when
#'   `required = FALSE` and none is found.
#' @keywords internal
.identify_chisq_col <- function(df, required = TRUE) {
    candidates <- c(
        "chisq.sb.fiml.yuan2017", "chisq.sb.fiml.yuan2015", "chisq.sb.fiml.yuan2005",
        "chisq.sb.fiml.swain", "chisq.sb.fiml",
        "chisq.scaled.yuan2017", "chisq.scaled.yuan2015", "chisq.scaled.swain",
        "chisq.scaled.yuan2005", "chisq.scaled.bartlett",
        "chisq.diff.swain", "chisq.swain", "chisq.yuan2005", "chisq.yuan2015", "chisq.bartlett",
        "chisq.scaled", "chisq.diff.pooled",
        "chisq"
    )
    candidates <- candidates[candidates %in% names(df)]
    if (length(candidates) > 0L) {
        return(candidates[1L])
    }

    if (required) stop("Could not identify chi-square column in pooled results.")
    NULL
}

# Compatibility with R < 4.4.0.
if (!exists("%||%", where = asNamespace("base"))) {
    `%||%` <- function(a, b) if (!is.null(a)) a else b
}
