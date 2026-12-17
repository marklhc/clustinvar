# Pool Cluster-Level Chi-Square Statistics into an Omnibus Test

Combines cluster-specific chi-square test statistics into a single
omnibus test, handling both scaled (robust) and unscaled estimators.

## Usage

``` r
pool_cluster_chisq(
  cluster_results,
  use_swain = TRUE,
  chisq_col = NULL,
  fit_indices = NULL,
  rmsea_ci = FALSE,
  conf_level = 0.9,
  ...,
  clusters = NULL,
  pooling = c("legacy", "satterthwaite")
)

# Default S3 method
pool_cluster_chisq(
  cluster_results,
  use_swain = TRUE,
  chisq_col = NULL,
  fit_indices = NULL,
  rmsea_ci = FALSE,
  conf_level = 0.9,
  ...,
  clusters = NULL,
  pooling = c("legacy", "satterthwaite")
)

# S3 method for class 'cluster_fit'
pool_cluster_chisq(
  cluster_results,
  use_swain = TRUE,
  chisq_col = NULL,
  fit_indices = NULL,
  rmsea_ci = FALSE,
  conf_level = 0.9,
  ...,
  clusters = NULL,
  pooling = c("legacy", "satterthwaite")
)

# S3 method for class 'cluster_lrt'
pool_cluster_chisq(
  cluster_results,
  use_swain = TRUE,
  chisq_col = NULL,
  fit_indices = NULL,
  rmsea_ci = FALSE,
  conf_level = 0.9,
  ...,
  clusters = NULL,
  pooling = c("legacy", "satterthwaite")
)
```

## Arguments

- cluster_results:

  A `cluster_fit` or `cluster_lrt` object, or a data frame containing
  per-cluster chi-square and degrees-of-freedom columns.

- use_swain:

  A single `TRUE` or `FALSE`. If `TRUE` (default), pool the
  corresponding `.swain` column for the selected chi-square family when
  present. Degrees of freedom are unaffected by the Swain correction and
  come from the base `df`/`df.scaled` column. If `FALSE`, pool the
  uncorrected base column when present. If `TRUE` but the selected
  `.swain` column is absent, fall back to the uncorrected base column,
  with a warning for SB-FIML results. If `FALSE` and only the corrected
  column exists, `cluster_lrt` pooling errors; `cluster_fit` and plain
  data-frame pooling warn and use the corrected column. If a selected
  `.swain` column is partly usable, unavailable corrections are not
  replaced with base statistics. Omitting clusters that have otherwise
  usable base statistics is reported (see Details). An entirely unusable
  selected `.swain` column is an error.

- chisq_col:

  Character. Name of the base chi-square column to pool from. One of
  `"chisq"` (unscaled ML), `"chisq.scaled"` (e.g., MLR), or
  `"chisq.sb.fiml"` (custom SB-FIML). The corresponding `.swain` column
  is used when available and `use_swain = TRUE`. Use `use_swain = FALSE`
  with `"chisq.yuan2005"` to pool Yuan 2005 or
  `"chisq.sb.fiml.yuan2005"` for its custom SB-FIML sensitivity
  statistic. With `use_swain = FALSE`, select `"chisq.yuan2015"`,
  `"chisq.scaled.yuan2015"`, or `"chisq.sb.fiml.yuan2015"` for verified
  Yuan 2015 statistics. The pooled p-value is nominal; the scaled option
  is heuristic and retains the legacy exclusions for MLMV and MLMVS.
  RMSEA for incomplete FIML and custom SB-FIML is descriptive. Verified,
  finite Yuan 2015 statistics from structurally inadmissible fits are
  included with an extrapolation note. The calibration study excluded
  inadmissible fits and does not validate this extension. Use
  [`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
  before pooling to require structural admissibility. With
  `use_swain = FALSE`, select `"chisq.scaled.yuan2017"` or
  `"chisq.sb.fiml.yuan2017"` for the verified Yuan, Yang, and
  Jiang (2017) `e20` corrected statistics. Pooling sums the corrected
  per-cluster statistics directly and reports a nominal chi-square
  reference tail; it is exploratory and not a calibrated joint test.
  Clusters with unavailable `e20` statistics are omitted and reported,
  and contributors outside the Table 2 calibration ranges are flagged as
  extrapolations. For all corrections, unusable corrected statistics are
  omitted rather than replaced by base statistics. The research-only
  inputs `"chisq.bartlett"`, `"chisq.scaled.yuan2005"`, and
  `"chisq.scaled.bartlett"` also require `use_swain = FALSE`; scaled
  inputs still use the legacy scaled reweighting. Defaults to `NULL`,
  which auto-detects the column from the `chisq_family` attribute
  (backward compatible). Use `"chisq"` to pool the raw ML statistic.

- fit_indices:

  Character or NULL. Optional pooled fit indices to compute. Yuan 2017
  scaled indices (`rmsea.scaled.yuan2017`, `cfi.scaled.yuan2017`) remain
  local per-cluster diagnostics and cannot be pooled. When pooling a
  Yuan 2017-corrected statistic, ordinary target-dependent pooled
  indices return `NA` with a diagnostic; `"srmr.rms"` and the
  experimental target-only `"rmsea.robust.yuan2017"`,
  `"cfi.robust.yuan2017"`, and `"tli.robust.yuan2017"` (Wishart MLM
  only) are supported. Supported names: `"cfi"` and `"tli"` (computed
  from pooled target and baseline totals, honoring the `use_swain`
  selection with a separate, model-specific baseline factor for Swain or
  Yuan 2015), and `"srmr.rms"` (a sample-size-weighted RMS summary of
  per-cluster SRMR). `"rmsea.robust"`, `"cfi.robust"`, and
  `"tli.robust"` are available for the conservative supported provenance
  table; unsupported cases produce `NA` with a diagnostic.
  `"rmsea.robust.swain"` and `"cfi.robust.swain"` are experimental
  options for that same provenance when a Swain-corrected target is
  actually pooled (see Details). `"cfi.yuan2005"` and `"tli.yuan2005"`
  are experimental target-only alternatives for complete/listwise
  ordinary ML fits. `"rmsea.robust.yuan2015"`, `"cfi.robust.yuan2015"`,
  and `"tli.robust.yuan2015"` use the same experimental target-only
  method as the robust-plus-Swain indices, with a Yuan 2015 target
  instead. These indices are heuristic; use a corrected raw or scaled
  target and retain the corresponding robust scaling and baseline
  inputs. `cluster_lrt` objects accept only `"rmsea.diff.multigroup"`
  (multigroup RMSEA-D; see Details).

- rmsea_ci:

  Logical. If `TRUE`, request approximate noncentral- chi-square
  confidence limits for pooled RMSEA. Supported only for configural,
  unscaled standard ML fits with complete continuous data and fitting
  provenance. Supported selections are uncorrected `"chisq"` or
  corrected `"chisq.yuan2005"`/`"chisq.yuan2015"`/`"chisq.bartlett"`,
  with `use_swain = FALSE`. For FIML, limits are available only when
  pooling ordinary `"chisq.yuan2005"` or `"chisq.yuan2015"` and all
  contributors are verified complete before any case removal. No
  interval is validated for incomplete FIML, custom SB-FIML, or Yuan
  2017 pooling. Defaults to `FALSE`.

- conf_level:

  Confidence level for the optional pooled RMSEA interval. Defaults to
  `0.90`.

- ...:

  Additional arguments (not used).

- clusters:

  Optional character or numeric vector of cluster IDs to consider. IDs
  are matched exactly after character conversion; duplicates are ignored
  and input row order is retained. Unknown IDs are an error. A column
  subset that retains the `cluster_fit` or `cluster_lrt` class can use
  retained IDs even without a `cluster` column. A plain data frame
  (including one made with
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)) needs
  an explicit `cluster` column for selection.

- pooling:

  Pooling algorithm: `"legacy"` (default) or experimental
  `"satterthwaite"`. The latter is an MLMVS moment-matched global test
  that sums the per-cluster trace moments and uses a Satterthwaite
  fractional-df reference; it requires configural, independently fitted,
  admissible ML/MLMVS clusters with verified complete continuous data
  and unbounded parameter spaces, unrounded trace components,
  `chisq_col = "chisq.scaled"`, and `use_swain = FALSE`. Its global
  chi-square reference is approximate (see Details).

## Value

A one-row data frame containing:

- `n_clusters`: Number of valid clusters used in pooling

- Chi-square column matching the selected input, or `chisq.diff.pooled`
  for a `cluster_lrt` object.

- `df`: Pooled degrees of freedom

- `scaling.factor`: df-weighted mean scaling factor if using a scaled
  estimator, otherwise `NA` (always `NA` for Yuan 2017 e20 pooling)

- `p.value`: Omnibus p-value from the pooled chi-square test

- `rmsea`: Pooled RMSEA, or `NA` when sample sizes or df are invalid
  (see Details)

- When `rmsea_ci = TRUE`, `rmsea.ci.lower` and `rmsea.ci.upper`; see
  `rmsea_ci_note` for why limits are unavailable.

- `n_total`: Total sample size across valid clusters (from summing
  `n_j`). In legacy pooling, a missing or malformed `n_j` column (not a
  real numeric vector) makes `n_total`, `rmsea`, and size-dependent
  optional indices unavailable without changing the omnibus test.
  SB-FIML pooling requires the `n_j` column to be present.

- Optional columns requested via `fit_indices`: `cfi`, `tli`,
  `cfi.yuan2005`, `tli.yuan2005`, `srmr.rms`, and supported robust
  indices `rmsea.robust`, `cfi.robust`, `tli.robust`,
  `rmsea.robust.swain`, `cfi.robust.swain`, `rmsea.robust.yuan2015`,
  `cfi.robust.yuan2015`, `tli.robust.yuan2015`, `rmsea.robust.yuan2017`,
  `cfi.robust.yuan2017`, and `tli.robust.yuan2017` (unsupported robust
  cases are `NA` with diagnostics). For `cluster_lrt` results, the only
  optional column is `rmsea.diff.multigroup`.

- For `pooling = "satterthwaite"`, the chi-square column is
  `chisq.scaled`, alongside `raw.chisq` (sum of per-cluster raw
  statistics), `df` (global `M1^2 / M2` fractional df), `structural.df`
  (sum of per-cluster model df), `local.effective.df` (sum of
  per-cluster local Satterthwaite df), `scaling.factor` (global
  `M2 / M1` scale), and `M1` / `M2` (the summed trace moments). `rmsea`
  is always `NA` in this mode, and the result carries
  `pooling = "satterthwaite"`, `included_clusters`, and a `pooling_note`
  attribute.

When called on a `cluster_fit` or `cluster_lrt` object, the result has
class `"cluster_fit_pooled"` and metadata attributes.
`included_clusters` identifies omnibus contributors when IDs are
available. Under legacy pooling, `chisq_source` names the per-cluster
column actually used, and `swain_fallback_note` records any fallback to
the other column in the selected family. If any Yuan 2015 contributors
are structurally inadmissible, `yuan2015_inadmissible` records their IDs
and `pooling_note` flags the extrapolation. Source, fallback, and
pooling notes are printed for pooled objects. Source and fallback
attributes are also available for plain data-frame results.
`cfi_tli_included_clusters` identifies the cohort used for ordinary
CFI/TLI when requested and IDs are available; `cfi_tli_cohort_note`
describes any reduction due to the matching requirements.
`constrained_cohort_note` describes changes to the cohort or limits on
verifying its alignment with the reference. When `fit_indices` are
requested, the result also carries `fit_index_methods` (how each index
was computed) and `fit_index_notes` (why an unavailable index is `NA`)
named attributes. If a Swain-corrected column is selected but some
clusters have an invalid or unavailable correction and an otherwise
poolable base statistic, those clusters are omitted from the pooled
cohort and the result carries a `swain_omitted` attribute (the omitted
count, their IDs when available, the remaining count, and the printed
message); a warning names the omitted clusters. When base statistics are
available but no selected Swain-corrected result can be pooled, use
`use_swain = FALSE`. `swain_saturated_clusters` identifies the verified
saturated clusters retained as zero contributions in Swain-corrected
absolute-fit pooling. Yuan 2005 and Yuan 2015 selections use the same
pattern with `yuan2005_omitted`/`yuan2005_saturated_clusters` and
`yuan2015_omitted`/`yuan2015_saturated_clusters`. Yuan 2017 selections
report unavailable corrections in `yuan2017_omitted`; included clusters
outside the Table 2 calibration ranges are listed in
`yuan2017_extrapolated`, with a `pooling_note` flagging the
extrapolation. The pooled Yuan 2017 p-value is nominal and exploratory,
not a calibrated joint test (`p_value_note`).

## Details

For `chisq_col = "chisq.sb.fiml"`, pooling sums the available corrected
statistics directly (no scaling-factor reweighting) and uses the sum of
their degrees of freedom. It is supported only for configural
(`constraint = "none"`) results, or for constraint levels that reuse no
estimated parameters (`n_constrained = 0`): the reused reference
estimates of a constrained fit are not a joint maximum, so subtracting
`n_constrained` would not give a valid reference distribution. The same
restriction applies to data frames that retain the reused parameter
count. RMSEA uses the same multigroup convention as the other test
families: one group per contributing cluster and retained `N` under the
normal likelihood. Pooling is descriptive. The `p.value` and any
Swain-adjusted p-value are nominal reference tail areas, not calibrated
joint tests of configural fit or invariance; the result carries a
`p_value_note` attribute recording this. RMSEA confidence intervals and
matching baseline/robust indices are not available for this family. The
`"chisq.sb.fiml.yuan2005"` variant likewise sums the selected statistics
and is restricted to independent configural fits wherever the constraint
is known. Its reference tail area and descriptive RMSEA are labeled as
empirical sensitivity results using retained sample sizes, even when all
observations are complete.

`"chisq.scaled.yuan2017"` and `"chisq.sb.fiml.yuan2017"` pool the
verified per-cluster Yuan 2017 `e20` corrected statistics by direct
summation, using `df.scaled` or `df` respectively. The pooled
`scaling.factor` is `NA` even for the scaled Wishart family because the
corrected statistics are summed directly. The reference tail area is a
nominal chi-square approximation based on the per-cluster calibration,
not a validated joint test. Every selected row without a usable
correction (for example, inadmissible fits, incomplete SB-FIML retained
data, or an unavailable base statistic) is omitted and reported in
`yuan2017_omitted`, with reason counts in its `reasons` element.
Included clusters outside the Table 2 calibration ranges are listed in
`yuan2017_extrapolated`. Ordinary pooled CFI/TLI and scaled Yuan 2017
indices are not defined for the e20-corrected target, and RMSEA
confidence intervals are unavailable. For Wishart MLM fits only, the
experimental target-only `"rmsea.robust.yuan2017"`,
`"cfi.robust.yuan2017"`, and `"tli.robust.yuan2017"` indices are
available: the target uses the e20 robust excess and the independence
baseline uses raw baseline statistics with their own Satorra-Bentler
scaling factors, matching the pooled Yuan 2015 robust convention. They
are not available for SB-FIML. Pooling requires independent configural
(`constraint = "none"`, `n_constrained = 0`) fits. The input must retain
the corrected statistic, its df column, `n_j`, the base statistic,
scaling factor, factor column, likelihood metadata, and the keyed
`yuan2017_records` attribute; the `admissible` column is checked when
present and may be projected out like Yuan 2015 records.

When per-cluster fits use the Wishart likelihood
(`likelihood = "wishart"` in
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)),
the unscaled `chisq` column holds the (N-1)-based chi-square, which is
the correct reference for testing a single cluster's covariance
structure. Pooling with `chisq_col = "chisq"` produces the (N-1) Wishart
omnibus test. By contrast, `chisq_col = "chisq.scaled"` (or the default
auto-detect for MLR fits) pools the scaled (MLR) omnibus.

Note: with `use_swain = TRUE` (default), each per-cluster chi-square is
shrunk by the Swain factor before summing, so the pooled statistic is
smaller than the corresponding uncorrected statistic. Both versions use
an approximate chi-square reference distribution; disabling Swain
correction does not make the test exact in finite samples.

The chi-square family and the Swain correction are two independent
choices. `chisq_col` selects the base family: `"chisq"` (unscaled/ML,
the (N-1) Wishart statistic under the default likelihood) or
`"chisq.scaled"` (robust, e.g. MLR). `use_swain` then selects, *within
the chosen family*, whether to pool the Swain-corrected column
(`"chisq.swain"` or `"chisq.scaled.swain"`) or the uncorrected base
column. Each family's Swain-corrected column is corrected using that
family's own degrees of freedom (the raw family's `chisq.swain` is
computed from the raw `df`, not the scaled family's scaled-df `c.swain`
factor), so `chisq_col = "chisq"` can pool the raw family under the
fitted likelihood convention even when the active family is scaled. The
raw family is not robust-scaled; it is an ordinary chi-square omnibus
and not a substitute for a robust test. With `use_swain = FALSE` it
pools the uncorrected raw statistics, and with `use_swain = TRUE` the
per-cluster raw-df Swain-corrected `chisq.swain` column. Toggling
`use_swain` does not change the family. Verified saturated configural
ordinary-ML fits contribute zero chi-square and df to Swain-corrected
absolute-fit pooling, with no local Swain factor, p-value, or RMSEA.
Only roundoff of up to 100 times machine epsilon times the number of
observed variables and the effective cluster size is treated as zero.
Retained blocks count toward the pooled cluster count and sample size
and can contribute their matching baseline statistics to CFI/TLI. When
all retained blocks are saturated, pooled p-value and RMSEA are
undefined. Unverified zero-df rows without a correction remain omitted.
Yuan 2005 pooling likewise retains zero-df rows only when a saturated
configural fit was verified and recorded. Unavailable Yuan 2005
corrections are omitted rather than replaced with uncorrected
statistics. If any contributor to ordinary `"chisq.yuan2005"` pooling
used incomplete FIML, both the pooled nominal p-value and descriptive
RMSEA are labeled empirical sensitivity results, including for
configural fits. The attributes `yuan2005_contributor_modes` and
`yuan2005_sensitivity_clusters` identify the actual contributing modes
and sensitivity cluster IDs. Per-cluster Swain calculations can use
fractional MLMVS df; neither that application nor the extension to
robust-adjusted tests has been separately validated. Use MLMVS without
Swain for robust inference. This does not make MLMVS eligible for legacy
scaled pooling.

Pooling requires finite, nonnegative chi-square and df values. Scaled
pooling also requires finite, positive `chisq.scaling.factor` values,
except for saturated clusters with zero chi-square and df. Legacy scaled
pooling, including `"chisq.scaled.yuan2015"`, is unavailable for
scaled-and-shifted (`"MLMV"`) and mean/variance-adjusted (`"MLMVS"`)
tests when identified by stored provenance, robust-test metadata, or
retained lavaan fits. For MLMV, multiplication by the scaling factor
does not recover raw T because of the shift. MLMVS is unshifted and
multiplication does recover raw T, but legacy df-weighted rescaling does
not generally preserve its mean/variance match. For a robust configural
cohort, the exploratory `configural_test` returned by
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
is a different, approximate omnibus: it sums the *independent
per-cluster* corrected (robust) chi-square statistics and evaluates them
against a chi-square reference with the *sum of the per-cluster
reported* degrees of freedom. It is not the legacy df-weighted scaled
pooling performed here (which is unavailable for MLMV/MLMVS) and not a
joint multigroup test. Explicit raw `chisq` pooling is not
robust-scaled. Admissibility diagnostics do not otherwise exclude
clusters; use
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
to apply that filter. `clusters` optionally restricts which input
cluster IDs are considered before these statistic-validity checks, so
the final contributing cohort may be smaller than the requested set.

With `pooling = "satterthwaite"` the per-cluster MLMVS trace moments
(`trace.UGamma` and `trace.UGamma2`) are summed into global moments `M1`
and `M2`; the global scale is `M2 / M1`, the global reference df is
`M1^2 / M2` (Satterthwaite's approximation), and the global statistic is
`sum(raw_statistic) / (M2 / M1)` evaluated against a chi-square
distribution with `M1^2 / M2` fractional df. This is a moment-matched
global test over the independently fitted clusters; it is approximate
and is not a validated finite-sample or joint multigroup procedure. This
mode requires a configural (`constraint = "none"`, `n_constrained = 0`),
independently fitted, admissible ML/MLMVS `cluster_fit` with verified
complete continuous data and unbounded parameter spaces,
`chisq_col = "chisq.scaled"`, `use_swain = FALSE`, and
`rmsea_ci = FALSE`; fit indices, constrained or shifted (MLMV) families,
and LRT inputs are rejected. The unrounded MLMVS components are
extracted at fit time and carried in the `test_components` attribute
even when `return_lavaan = FALSE`, so this mode runs from a stored
object without the retained lavaan fits; every included cluster's
component must have `component_status = "available"` and
`complete_data = TRUE`, or an explicit usable cohort must be selected
with `clusters`.

Multiple-testing adjustment (legacy mode): in `pooling = "legacy"` mode
the `adjust` attribute on the result is forwarded from the input
`cluster_fit` object and records the method (e.g. `"BH"`) used to
produce the per-cluster `.adj` p-value columns at fit time. Each column
is adjusted separately over its nonmissing p-values before any
subsequent selection or filtering; selecting a subset with `clusters`
changes the pooled omnibus statistic and its p-value (computed fresh
over the selected cohort) but does not re-run the per-cluster
multiple-testing adjustment, which remains stored against the original
cohort. The pooled omnibus p-value itself is never
multiple-testing-adjusted. Satterthwaite mode does not forward or carry
an `adjust` attribute.

Pooled CFI/TLI are computed from pooled target and baseline totals over
the same included cluster IDs (not by averaging per-cluster CFI/TLI
values): `CFI = 1 - max(T - D, 0) / max(T - D, T0 - D0, 0)` (CFI is 1
when the denominator is zero) and
`TLI = 1 - ((T - D)/D) / ((T0 - D0)/D0)` (TLI is `NA` when a required df
or the baseline ratio denominator is nonpositive or undefined, and is
not truncated to the interval from 0 to 1). When `use_swain = TRUE` and
the selected statistic is Swain-corrected, target and baseline Swain
factors are computed separately (model-specific: they depend on each
model's df, the cluster sample sizes, and P); the baseline target-model
factor is never reused. `cfi` and `tli` require per-cluster
`baseline.chisq` and `baseline.df` columns (collected by
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
when baseline-relative measures were requested) and `n_j` sample sizes.
Ordinary CFI/TLI require unique, known cluster IDs; when per-cluster
provenance is available, likelihood and robust test family must be
homogeneous across the matched cohort. Missing or incompatible
provenance returns `NA` with a diagnostic. The ordinary CFI/TLI cohort
can be smaller than the omnibus cohort, for example when only some
clusters have usable matching baseline statistics. The omnibus
statistic, df, and sample size are not recomputed on the CFI/TLI cohort.
Raw and scaled target statistics require their respective baseline
pairs. With scaled statistics, the printed summary labels ordinary `cfi`
and `tli` as "scaled statistic" indices, distinct from `cfi.robust` and
`tli.robust`. When only the other family's baseline pair is available,
CFI/TLI are `NA` with a diagnostic; omnibus inference is unchanged.
Ordinary CFI/TLI are also unavailable for Yuan 2005- or
Bartlett-corrected statistics because they do not use the experimental
target-only correction. Instead, `cfi.yuan2005` and `tli.yuan2005`
compare the summed Yuan 2005-corrected targets to the summed uncorrected
ordinary ML independence baselines. Request a baseline-relative
`fit_measures` name such as `"cfi.yuan2005"` in
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
with `small_sample_correction = "yuan2005"`. Select
`chisq_col = "chisq.yuan2005"` or `"chisq"` with `use_swain = FALSE`.
The indices require verified matched corrected targets and baselines for
every selected omnibus contributor; they never silently shrink that
cohort or fall back to a scaled or corrected baseline. If available,
`yuan2005_cfi_tli_included_clusters` records their cluster IDs. They are
not available for incomplete FIML or for SB-FIML. `srmr.rms` is a
sample-size-weighted residual summary,
`sqrt(sum(w_j * srmr_j^2) / sum(w_j))` with `w_j = n_j - 1` under
Wishart and `w_j = n_j` under normal likelihood; it is not automatically
the conventional multilevel SRMR-within and is computed over its own
cohort of clusters with finite, nonnegative SRMR values. Its method
metadata reports the number of contributing clusters and their total
weight.

Robust pooled indices are approximate configural-only indices. For an
included cohort, each raw target/baseline statistic is corrected by its
own mean-bias term `c_j * df_j` (saturated zero-statistic/zero-df blocks
contribute zero bias); robust RMSEA/CFI/TLI use these summed excesses
and each model's own overall scaling factors. Supported provenance is
effective ML with homogeneous original ML/MLM/MLR estimators, one
homogeneous `satorra.bentler`, `yuan.bentler`, or `yuan.bentler.mplus`
test, continuous complete/listwise data, known homogeneous likelihood,
and known `n_constrained = 0`. Other robust paths, constrained fits,
mismatched or unknown provenance, and invalid required scaling factors
return `NA` with diagnostics. The uncorrected robust indices also return
`NA` when the selected statistic is Swain-corrected. When used with
pre-corrected research columns, uncorrected robust indices still use the
raw target rather than the corrected target; when an e20 statistic is
selected, those uncorrected names return `NA` with diagnostics. These
are descriptive approximations, not validated joint multigroup inference
or exact finite-sample corrections. `rmsea.robust` does not need
baseline statistics; robust CFI/TLI do, for the same complete matched
cohort.

Experimental `rmsea.robust.swain` and `cfi.robust.swain` use the exact
Swain omnibus cohort. They require `chisq.swain` or `chisq.scaled.swain`
to be the statistic actually selected; requesting `use_swain = TRUE` is
not enough if pooling falls back to an uncorrected column. The target is
the sum of raw Swain-corrected statistics (for scaled input, each
corrected statistic is multiplied by its own robust scaling factor).
With verified pure scaling, `df.scaled` is the structural df and must
agree with `df` if present. The default scaled
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
measures suffice for RMSEA; separate uncorrected raw target columns are
not required. The mean-bias term remains `sum(c_j * df_j)`, using the
original target degrees of freedom; RMSEA uses the same multigroup
normalization as `rmsea.robust`. For CFI, Swain adjusts only the target:
the baseline uses uncorrected raw chi-square minus its own summed
mean-bias term and must be available for every contributor. Include a
baseline-relative measure such as `"cfi.robust"` in
`cluster_fit(fit_measures = ...)` to collect the baseline inputs. This
does not change ordinary `cfi`, which uses a separate baseline Swain
correction when applicable.

Experimental `rmsea.robust.yuan2017`, `cfi.robust.yuan2017`, and
`tli.robust.yuan2017` apply the same target-only robust convention to
pooled `chisq.scaled.yuan2017` statistics for Wishart MLM fits only.
They require `chisq_col = "chisq.scaled.yuan2017"` with
`use_swain = FALSE`. The target robust excess is
`sum(c_j * (chisq.scaled.yuan2017_j - df.scaled_j))`; baseline CFI/TLI
use uncorrected raw baseline chi-square and its own scaling factor for
every contributor, matching the pooled Yuan 2015 robust convention.
Request `fit_measures = "cfi.robust"` in
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
to retain those baseline inputs. Missing baseline inputs affect only
CFI/TLI; robust RMSEA needs no baseline. These indices require
per-cluster fit provenance (not retained lavaan fits) and are
unavailable for SB-FIML. This pooled definition is target-only and
therefore differs from the local per-cluster `cfi.robust.yuan2017`,
which corrects both target and baseline with e20.

Use these options descriptively, not as calibrated finite-sample
indices. Herzog and Boomsma (2009,
[doi:10.1080/10705510802561279](https://doi.org/10.1080/10705510802561279)
) recommended target-only adjustment for ordinary ML, not for robust
pooled indices. An exploratory six-condition pilot favored target-only
CFI and found mixed results for RMSEA; it does not establish general
calibration.

Pooled inference is unavailable for scalar `constraint = "intercepts"`
because local latent means can absorb shared intercept directions. For
`constraint = "lv.means"`, explicit reference equality or inequality
constraints also prevent verification of the pooled df adjustment.

Pooled df subtracts `n_constrained`, the number of reference parameters
reused across clusters, when this attribute is stored on a `cluster_fit`
object or plain data frame. Inputs marked as constrained require a valid
count. For `cluster_lrt` objects, the corresponding difference in
parameter counts is subtracted, and direct selection of a proper subset
warns when reusing a positive adjustment. Results with reused reference
estimates are approximate because the models are fitted separately
rather than jointly across clusters. Legacy scaled pooling computes the
df-weighted scale from the original per-cluster degrees of freedom, then
subtracts `n_constrained` from the reference df. The resulting
constrained scaled p-value is a nominal chi-square tail area with an
approximate reference distribution, not a calibrated joint test. When
initial fitted output IDs are available, the actual omnibus and ordinary
CFI/TLI contributors are compared with them, including after filtering,
row subsetting, or selecting `clusters`. A changed cohort retains the
original adjustment and warns because the reference was not refitted to
those contributors. For an external reference, its original cohort is
unknown even when all fitted output IDs contribute. Legacy inputs may
lack cohort metadata, limiting this comparison. An explicit `clusters`
selection that reduces the input still warns when reusing a positive
adjustment, including for a plain data frame with no stored initial
cohort.

Pooled RMSEA summarizes approximate model misfit across the included
clusters. It uses the pooled chi-square and adjusted df, rather than an
average of cluster RMSEA values, and accounts for the number of clusters
following the multigroup RMSEA convention. For constrained fits,
interpret it as a descriptive fit index based on estimates from the
reference model. Selecting a scaled chi-square gives scaled RMSEA, which
differs from lavaan's robust RMSEA. The printed summary labels it "RMSEA
(scaled statistic)" so it is not read as the robust index.

The effective sample size is `N - J` under Wishart and `N` under normal
likelihood, where `N` is the total sample size and `J` the number of
included clusters. Plain data frames without a `likelihood` attribute
use `N - J`. RMSEA is `NA` if any included cluster's sample size is
missing, nonfinite, or nonpositive, or if pooled df or effective sample
size is nonpositive. For `cluster_lrt` model comparisons, the printed
"RMSEA (LRT difference)" describes the difference statistic rather than
absolute fit. It uses the same effective sample size convention but
without the cluster-count multiplier. Request
`fit_indices = "rmsea.diff.multigroup"` to also report multigroup
RMSEA-D: the legacy `rmsea` multiplied by `sqrt(J)`, using exactly the
clusters contributing to the pooled LRT. RMSEA-D is computed from the
difference statistic and its df, not by subtracting the two models'
RMSEAs. Unlike
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html),
which uses `N` for both likelihoods, this package uses `N - J` under
Wishart. Neither index changes the statistic, df, or p-value. See the
[`vignette("cluster-fit-details", package = "clustinvar")`](https://marklhc.github.io/clustinvar/articles/cluster-fit-details.md)
for formulas.

Multigroup RMSEA-D requires a verified standard, unscaled ML difference
with no Swain correction to the pooled statistic. Use
`use_swain = FALSE` to select the uncorrected column when Swain
corrections are available. Both endpoint fits must have
`constraint = "none"` and a recorded count of zero reused reference
estimates; a zero difference in counts is not sufficient. Contributing
pairs must have unique known cluster IDs and use a matching normal or
Wishart likelihood, continuous listwise input, one group and level per
fit, and no parameter bounds. Models must be nested as for
[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md);
a lavaan NET warning that indicates non-nesting makes the index
unavailable. Explicit bounds and inequality constraints are unsupported.
The contributing statistics, df, and sample sizes must match the values
recorded by
[`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md).
Unsupported fits, older LRT objects without verification metadata, and
unusable sample sizes give `NA` with a `fit_index_notes` diagnostic. No
confidence interval is provided.

Requesting `rmsea_ci = TRUE` adds `rmsea.ci.lower` and `rmsea.ci.upper`.
They are obtained by inverting the noncentral chi-square distribution
and transforming the noncentrality limits using the pooled RMSEA
normalization. These are approximate limits, not validated for all
designs or finite-sample settings. They are unavailable for scaled,
Swain-corrected, constrained, or provenance-free results. If legacy
provenance lists both standard and Browne residual tests without
identifying their roles, the interval requires retained lavaan fits
verifying that the Browne test was only auxiliary. Requesting an
interval for a `cluster_lrt` object errors because intervals for
difference RMSEA are not supported. If the lower limit reaches the zero
boundary, it is clipped to zero, so exact-fit coverage may exceed the
nominal level. An exactly zero pooled chi-square returns `NA` for both
limits with a diagnostic because noncentrality inversion is undefined.
