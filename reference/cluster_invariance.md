# Invariance analysis across separate cluster fits

Fits measurement-invariance models separately within each cluster, as an
alternative to joint multigroup lavaan estimation. The configural model
estimates the same structure independently in each cluster; metric and
scalar models additionally estimate a cluster-common loading pattern
and, for scalar, common intercept contrasts using the distributed
estimators of
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
and
[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md).

## Usage

``` r
cluster_invariance(
  data = NULL,
  cluster = NULL,
  model = NULL,
  cluster.equal = "none",
  marker = NULL,
  method = c("profile", "md"),
  clusters = NULL,
  max_steps = 10L,
  control = list(),
  return_lavaan = TRUE,
  sample.cov = NULL,
  sample.mean = NULL,
  sample.nobs = NULL,
  sample.cov.rescale = FALSE,
  swain_correction = TRUE,
  adjust = "BH",
  ...,
  estimator = NULL,
  likelihood = NULL,
  small_sample_correction = "swain",
  metric_rmsea_swain = FALSE,
  scalar_rmsea_swain = FALSE,
  cfi_robust = FALSE,
  cfi_robust_swain = FALSE,
  fit_measures = NULL,
  profile_e20 = FALSE
)
```

## Arguments

- data:

  A data frame containing the observed variables and cluster IDs; an
  existing configural
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  object (`constraint = "none"`, with lavaan fits retained via
  `return_lavaan = TRUE` when `cluster.equal` requests metric or scalar
  models; `cluster`, `model`, and the moment arguments must then be
  `NULL`); or `NULL` when supplying the covariance-moment arguments
  (leave `cluster` unspecified and supply `model`).

- cluster:

  Name of the column in `data` identifying cluster membership, or a
  vector matching the rows of `data`. The column or vector must be
  one-dimensional and atomic (factors are supported). Distinct
  non-missing IDs must have distinct, non-empty character keys;
  whitespace is not trimmed.

- model:

  Lavaan model syntax string. The configural stage fits the model as
  supplied; metric and scalar models additionally require a
  single-factor CFA. The lavaan model and data restrictions described in
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  also apply here; in particular, reshape long repeated-measures data to
  wide format before fitting an ordinary repeated-measures CFA.

- cluster.equal:

  Character vector selecting the invariance level: `character(0)` or
  `"none"` (configural), `"loadings"` (metric), or
  `c("loadings", "intercepts")` (scalar). Names follow lavaan's
  `group.equal` vocabulary but are interpreted by this package, because
  passing them to single-cluster fits cannot impose equality across
  clusters. Additional `group.equal` values such as `"residuals"` are
  not yet supported and are rejected with an error.

- marker:

  For metric and scalar models, the observed indicator that normalizes
  the common loading (and intercept) pattern.

- method:

  For metric and scalar models, `"profile"` (default) or `"md"`; see
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md).

- clusters:

  Optional character or numeric vector of cluster IDs to select. With
  raw data or covariance moments, only selected clusters are fitted and
  p-value adjustment uses that cohort. With an existing `cluster_fit`,
  selection subsets the stored results without refitting or recomputing
  their adjustments. Unknown IDs error, and at least two selected
  clusters are required; see
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md).

- max_steps:

  For metric and scalar profile models, maximum scoring updates; see
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md).

- control:

  For metric and scalar profile models, named profile-control list; see
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md).
  `retry_markers` applies only to metric profiles.

- return_lavaan:

  Logical. Retain the per-cluster configural lavaan fits and, for
  profile fits, the final conditional fits. Metric and scalar models
  need the configural fits for estimation. For fresh raw input with
  `profile_e20 = TRUE`, `FALSE` keeps those fits only during estimation
  and does not return them.

- sample.cov, sample.mean, sample.nobs:

  Covariance-moment input in lavaan's style; see
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
  A named covariance matrix or list of matrices per cluster, optional
  means (required for scalar models), and `sample.nobs` (required with
  `sample.cov`): a numeric vector with one sample size per covariance
  matrix, aligned by name when named and by position otherwise.

- sample.cov.rescale:

  Logical passed with lavaan-style moment input; see
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).

- swain_correction, adjust:

  Applied to the configural-stage results; for moment input they are
  passed to
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
  Swain is on by default for fresh ordinary-ML fits and off by default
  for fresh robust fits. Set `swain_correction = TRUE` to add
  per-cluster sensitivity diagnostics for a fresh robust fit. A reused
  `cluster_fit` table is not replaced or readjusted: existing Swain
  columns are preserved even with `FALSE`, and explicit `TRUE` requires
  a stored `chisq.scaled.swain` column for robust fits.

- ...:

  Reserved; additional arguments are not accepted. Use `cluster.equal`,
  not lavaan's `group.equal`, to select the invariance level.

- estimator:

  Optional estimator for raw-data configural fits. `NULL` (ordinary ML)
  preserves the current behavior. Supported robust aliases are `"MLM"`,
  `"MLR"`, `"MLMV"`, and `"MLMVS"`. Robust fitting requires raw
  continuous data with listwise handling; covariance-moment input
  rejects robust estimators. With a stored `cluster_fit` object,
  explicit settings are checked against the selected stored fits and
  never cause a refit.

- likelihood:

  Optional likelihood for raw-data configural fits. `NULL` resolves to
  `"wishart"` for ordinary ML and `"normal"` for robust aliases.
  Ordinary `estimator = "ML"` requires `likelihood = "wishart"`. For
  metric or scalar models fitted from raw data, robust
  `method = "profile"` requires `estimator = "MLM"` and explicit
  `likelihood = "wishart"`. Robust `method = "md"` supports the robust
  aliases listed under `estimator`.

- small_sample_correction:

  Configural-stage correction: `"swain"`, `"none"`, `"yuan"` (alias for
  `"yuan2015"`), `"yuan2015"` (Yuan, Tian, and Yanagihara, 2015),
  `"yuan2005"` (legacy Yuan 2005 correction), or `"yuan2017"` (Yuan,
  Yang, and Jiang, 2017). If omitted, the legacy `swain_correction`
  behavior applies. If both are supplied, `swain_correction` must be
  `TRUE` for `"swain"` and `FALSE` otherwise. For stored input, omission
  or `"none"` preserves the results as stored; a Yuan selector requires
  stored columns and records for that version without refitting or
  readjusting. Explicit `"swain"` follows the legacy `TRUE` behavior.
  Yuan corrections affect configural fit statistics only.

- metric_rmsea_swain:

  Logical. Request the experimental Swain-adjusted absolute robust
  metric RMSEA for a verified MLM Wishart metric profile. Default
  `FALSE`; independent of the configural `swain_correction` setting. See
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
  for eligibility and the point estimate's limits.

- scalar_rmsea_swain:

  Logical. Request the experimental Swain sensitivity estimate of
  absolute robust scalar RMSEA for a verified MLM Wishart scalar
  profile. Default `FALSE`, independent of `swain_correction` and
  `metric_rmsea_swain`. See
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
  for eligibility and the limits of this extrapolation to mean
  restrictions.

- cfi_robust:

  Logical. Request absolute robust CFI for a verified MLM Wishart metric
  or scalar profile. Also request absolute e20 robust CFI when
  `profile_e20 = TRUE`. Default `FALSE`.

- cfi_robust_swain:

  Logical. Request both ordinary robust CFI and a separate experimental
  Swain sensitivity estimate. Default `FALSE`. Independent of the
  configural and absolute RMSEA Swain switches.

- fit_measures:

  Optional character vector of local Yuan 2017 fit indices for
  `$configural`: `rmsea.scaled.yuan2017`, `rmsea.robust.yuan2017`,
  `cfi.scaled.yuan2017`, and `cfi.robust.yuan2017`. Requires
  `small_sample_correction = "yuan2017"` and adds to the default
  configural measures. For stored input, any requested indices must
  already be present.

- profile_e20:

  Logical. Request experimental Yuan, Yang, and Jiang (2017) e20 profile
  diagnostics. Default `FALSE`. Requires a metric or scalar profile;
  available for verified continuous, unweighted, listwise MLM Wishart
  fits with retained configural cases and score-converged, interior
  endpoints. Conditional lavaan fits need not be returned.

## Value

A list of class `cluster_invariance` with elements `call` (the matched
call), `level` (the requested model: `"configural"`, `"metric"`, or
`"scalar"`), `method`, `configural` (the configural
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
object), `configural_test` (the exploratory robust configural test or
its unavailability diagnostics; `NULL` for ordinary ML), and `result` (a
`cluster_metric` or `cluster_scalar` object, or `NULL` for configural
models). Print methods summarize both stages;
[`summary()`](https://rdrr.io/r/base/summary.html) returns the object
unchanged.

## Details

Raw-data input fits the model separately within each cluster (Wishart
likelihood and ordinary ML by default, expected information) with a mean
structure so the same fits support metric and scalar models; no pooled
reference model is estimated, and at least two clusters are required in
every input mode. Covariance-moment input uses the
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
moment interface: supply `sample.cov` (unbiased covariance matrices),
optionally `sample.mean`, and the required `sample.nobs`, with one entry
per cluster. Means are required for scalar models. A previously returned
`configural` result from `cluster_invariance()` (or a compatible
configural
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
object) may be passed as `data` to avoid refitting the configural stage.

For robust estimators (`estimator` in `"MLM"`, `"MLR"`, `"MLMV"`,
`"MLMVS"`), the configural result stores lavaan's raw and corrected
statistics and an exploratory `configural_test`: the sum of the
independent per-cluster corrected statistics and their reported degrees
of freedom, evaluated against a chi-square reference distribution. This
is not a joint multigroup test and not a substitute for the pooled
statistics in
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md).
It is reported only when all selected cluster IDs are unique and
non-missing, every configural fit is admissible, and each fit has
verified continuous, listwise robust-ML provenance. Invalid or
unsupported clusters make the omnibus unavailable; they are not silently
dropped. MLM/Satorra-Bentler and MLR/Yuan-Bentler-Mplus are mean-matched
only; chi-square tails can be miscalibrated even asymptotically. MLMV
scaled/shifted and MLMVS fractional-df tests are first-two-moment
approximations under the supported lavaan convention, not calibrated
p-values. Shifts and fractional degrees of freedom are preserved. An
all-saturated cohort has status `"not_testable"`, statistic and df zero,
and `NA` p-value. Missing structural provenance in legacy no-fit objects
makes this inference unavailable; MLMV additionally requires verifiable
corrected-statistic and shift metadata or a retained fit. Raw/scaled
columns alone without the shift are insufficient. Fresh raw MLMVS fits
also store the unrounded test components used by
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
with `pooling = "satterthwaite"`, even when `return_lavaan = FALSE`.
That separate procedure requires verified complete input for all
selected clusters, not just a listwise fit.

Local Swain diagnostics in `$configural` use the same calculation as
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
They require a verified covariance-only test: with a mean structure, all
observed means must vary freely at fixed covariance. The raw and scaled
statistics each use their own reported df; `c.swain` records the active
family's factor. For MLMV the factor multiplies the already shifted
statistic; for MLMVS it uses the fractional reference df. These are
unvalidated heuristic extensions, not calibrated robust p-values.
Unavailable corrections leave base statistics and admissibility
unchanged. Adjustment (BH by default) is applied separately to each
p-value column, including the `.swain` columns.

Swain does not change `configural_test`, the MD statistic, profile LR
tests, or [`anova()`](https://rdrr.io/r/stats/anova.html). If you
separately pass `$configural` to
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
or
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
with fit thresholds, their usual column-selection rules apply. Use
`use_swain = FALSE` to pool the base statistics where eligible; legacy
scaled pooling still excludes MLMV and MLMVS.

`"yuan"` and `"yuan2015"` add the `.yuan2015` correction family to
`$configural`, including RMSEA. Otherwise eligible structurally
inadmissible fits receive these diagnostics with an extrapolation note:
the calibration study excluded such fits. This does not waive the
admissibility requirement for the metric or scalar comparison. Scaled
corrections are heuristic and leave the robust omnibus unchanged.
`"yuan2005"` adds the legacy `.yuan2005` columns, including
`rmsea.yuan2005`. Fresh fits use the corresponding
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
eligibility rules for ordinary listwise Wishart ML or covariance
moments. Ineligible rows keep their base statistics and admissibility.
Both corrections require ordinary ML for moment inputs; fresh robust
raw-data fits can select Yuan 2015 but not Yuan 2005. Reusing stored
correction diagnostics does not enable fresh FIML fitting.

These corrections affect only `$configural`. To pool corrected fit, pass
`fit$configural` to
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
with `use_swain = FALSE` and `chisq_col = "chisq.yuan2015"` (or
`"chisq.scaled.yuan2015"` where supported) or, for Yuan 2005,
`"chisq.yuan2005"`.

`"yuan2017"` adds the local `e20` Satorra–Bentler correction to
`$configural`. For fresh fits, explicitly specify `estimator = "MLM"`
and `likelihood = "wishart"`. The same eligibility rules and columns as
in
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
apply, including the optional local RMSEA and CFI sensitivity indices
requested through `fit_measures`. The configural omnibus uses the base
statistics; the correction does not enter metric or scalar tests.

Inference assumes independent clusters, regular locally identified
models with interior parameters, and common observed units and origins.
Retained `std.ov = TRUE` is unsupported: cluster-specific
standardization/centering can alter loading ratios and intercept
contrasts. Robust inference requires effective ML, continuous outcomes,
unweighted single-group single-level fits without inequalities or
parameter bounds. A successful `post.check` is not proof of regular
identification or interiority. Listwise inference targets the
complete-case population; missingness and selection of clusters
(especially by fit) can change the target and invalidate nominal
reference probabilities. It is not an automatic full-population
inference. Metric and scalar models support robust estimators with
`method = "md"`. For metric and scalar models, `method = "profile"` also
supports continuous, listwise, unweighted MLM with Wishart likelihood.
It uses the same model-based profile optimizer as ordinary ML and, when
verified, adds a joint Satorra-Bentler (2001) difference test against
configural under `result$profile$likelihood_ratio_scaled`. Both profiles
compute the joint traces from the retained cases and distributed fits,
without a multigroup refit. Scalar profiles also compare against an
internally fitted distributed metric endpoint in
`result$profile$likelihood_ratio_scaled_vs_metric`. If robust scalar MD
covariance is unavailable, the scalar MLM profile can use a
covariance-free start without reporting an MD test. The MLM profile
method provides absolute robust RMSEA and robust RMSEA-D point estimates
in `result$profile$fit_indices`. These results are distinct from the
exploratory `configural_test`; `swain_correction` does not affect the
joint test, the fit indices, or the unscaled profile LR. See
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
and
[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
for eligibility and unavailable-test diagnostics. With
`metric_rmsea_swain = TRUE` for metric profiles or
`scalar_rmsea_swain = TRUE` for scalar profiles, the separate
experimental estimate and its availability are reported in
`result$profile$fit_indices$swain`. For metric or scalar
`method = "profile"`, request `cfi_robust = TRUE` for robust absolute
CFI or `cfi_robust_swain = TRUE` for both ordinary and experimental
Swain CFI. The results and availability diagnostics are in
`result$profile$fit_indices$cfi` and
`result$profile$fit_indices$cfi_swain`, respectively. Both use the same
analytic independence baseline on the selected complete cases. These
requests do not enable either RMSEA sensitivity estimate or the
configural Swain correction. `profile_e20 = TRUE` adds same-cohort
endpoint and nominal comparison diagnostics to
`result$profile$fit_indices$e20` and `result$profile$e20_comparisons`,
respectively. For a metric or scalar profile, the `e20` entry also gives
absolute `rmsea_robust` and, when `cfi_robust = TRUE` is forwarded,
absolute `cfi_robust` when available. These descriptive indices have
separate `e20$rmsea` and optional `e20$cfi` availability diagnostics; a
baseline failure affects only CFI. See
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
and
[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md);
scalar e20 indices remain experimental for mean restrictions. The
`small_sample_correction = "yuan2017"` setting controls the configural
stage only and is not required for these diagnostics.

Robust MD uses the complete delta-method covariance from lavaan's robust
parameter covariance and reports an asymptotic Wald-type equality test.
It does not apply configural scaling factors, shifts, Swain, or
multiple-testing corrections to Q. Robust MD accepts listwise fits or
eligible retained normal-likelihood MLR FIML fits (see
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
for settings). Supply the latter as `cluster_fit` input; the raw-data
interface still uses listwise handling. For retained FIML fits,
`configural_test` remains unavailable separately from the metric or
scalar Wald result.

Metric and scalar estimation uses the distributed estimators documented
in
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
and
[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md):
MD combines cluster estimates with their delta-method covariances
(Wald-type equality test), and profile refits each cluster conditionally
at common coordinates. Each profile's stored LR test compares it with
the configural model. Use
[`anova.cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/anova.cluster_invariance.md)
to compare nested models, including metric versus scalar.

## Examples

``` r
if (FALSE) { # \dontrun{
cfg <- cluster_invariance(dat, cluster = "country", model = model)
metric <- cluster_invariance(cfg$configural,
  cluster.equal = "loadings", marker = "item1")
scalar <- cluster_invariance(dat, cluster = "country", model = model,
  cluster.equal = c("loadings", "intercepts"), marker = "item1")
anova(metric, scalar)
anova(cfg, metric, scalar)
# Covariance-moment input
moment_fit <- cluster_invariance(model = model,
  sample.cov = covariances, sample.mean = means, sample.nobs = sizes,
  cluster.equal = "loadings", marker = "item1")
} # }
```
