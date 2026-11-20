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

  Logical. If `TRUE` (default) and a Swain-corrected column
  (`chisq.swain` / `chisq.scaled.swain`) is present, it is pooled
  instead of the uncorrected base column. Degrees of freedom are
  unaffected by the Swain correction and are always taken from the base
  `df`/`df.scaled` column. If `FALSE`, or if no `.swain` column is
  present, the uncorrected base column is pooled.

- chisq_col:

  Character. Name of the base chi-square column to pool from. One of
  `"chisq"` (unscaled / ML) or `"chisq.scaled"` (robust / MLR). The
  corresponding Swain-corrected column (`"chisq.swain"` or
  `"chisq.scaled.swain"`) is used when `use_swain = TRUE`. Defaults to
  `NULL`, which auto-detects the column from the `chisq_family`
  attribute (backward compatible). Use `"chisq"` to pool the unscaled
  (N-1) Wishart omnibus statistic.

- fit_indices:

  Character or NULL. Optional pooled fit indices to compute. Supported
  names: `"cfi"` and `"tli"` (computed from pooled target and baseline
  totals, honoring the `use_swain` selection with a separate,
  model-specific baseline Swain factor), and `"srmr.rms"` (a
  sample-size-weighted RMS summary of per-cluster SRMR).
  `"rmsea.robust"`, `"cfi.robust"`, and `"tli.robust"` are available for
  the conservative supported provenance table; unsupported cases produce
  `NA` with a diagnostic. Robust-plus-Swain is unsupported.
  `cluster_lrt` objects reject `fit_indices` entirely.

- rmsea_ci:

  Logical. If `TRUE`, request approximate noncentral- chi-square
  confidence limits for pooled RMSEA. Supported only for configural,
  unscaled, uncorrected standard ML fits with complete continuous data
  and fitting provenance. Defaults to `FALSE`.

- conf_level:

  Confidence level for the optional pooled RMSEA interval. Defaults to
  `0.90`.

- ...:

  Additional arguments (not used).

- clusters:

  Optional character or numeric vector of cluster IDs to consider. IDs
  are matched exactly after character conversion; duplicates are ignored
  and input row order is retained. Unknown IDs are an error.

- pooling:

  Pooling algorithm: `"legacy"` (default) or experimental
  `"satterthwaite"`. The latter requires configural, independently
  fitted ML/MLMVS clusters with complete data, unrounded trace
  components, and `use_swain = FALSE`. Its global chi-square reference
  is approximate.

## Value

A one-row data frame containing:

- `n_clusters`: Number of valid clusters used in pooling

- Chi-square column matching the selected input, or `chisq.diff.pooled`
  for a `cluster_lrt` object.

- `df`: Pooled degrees of freedom

- `scaling.factor`: df-weighted mean scaling factor if using a scaled
  estimator, otherwise `NA`

- `p.value`: Omnibus p-value from the pooled chi-square test

- `rmsea`: Pooled RMSEA, or `NA` when sample sizes or df are invalid
  (see Details)

- When `rmsea_ci = TRUE`, `rmsea.ci.lower` and `rmsea.ci.upper`; see
  `rmsea_ci_note` for why limits are unavailable.

- `n_total`: Total sample size across valid clusters (from summing
  `n_j`)

- Optional columns requested via `fit_indices`: `cfi`, `tli`,
  `srmr.rms`, and supported robust indices `rmsea.robust`, `cfi.robust`,
  `tli.robust` (unsupported robust cases are `NA` with diagnostics).

When called on a `cluster_fit` or `cluster_lrt` object, the result has
class `"cluster_fit_pooled"` and metadata attributes. When `fit_indices`
are requested, the result also carries `fit_index_methods` (how each
index was computed) and `fit_index_notes` (why an unavailable index is
`NA`) named attributes.

## Details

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

Pooling requires finite, nonnegative chi-square and df values. Scaled
pooling also requires finite, positive `chisq.scaling.factor` values,
except for saturated clusters with zero chi-square and df. Scaled
pooling is unavailable for scaled-and-shifted (`"MLMV"`) and
mean/variance-adjusted (`"MLMVS"`) tests when identified by stored
provenance, robust-test metadata, or retained lavaan fits. For MLMV,
multiplication by the scaling factor does not recover raw T because of
the shift. MLMVS is unshifted and multiplication does recover raw T, but
legacy df-weighted rescaling does not generally preserve its
mean/variance match. See the exploratory `configural_test` returned by
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md).
Explicit raw `chisq` pooling is unadjusted, not a robust alternative.
Admissibility diagnostics do not otherwise exclude clusters; use
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
to apply that filter. `clusters` optionally restricts which input
cluster IDs are considered before these statistic-validity checks, so
the final contributing cohort may be smaller than the requested set.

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
provenance returns `NA` with a diagnostic. Scaled target statistics
require the matching scaled baseline pair and are never combined with
raw baseline statistics. `srmr.rms` is a sample-size-weighted residual
summary, `sqrt(sum(w_j * srmr_j^2) / sum(w_j))` with `w_j = n_j - 1`
under Wishart and `w_j = n_j` under normal likelihood; it is not
automatically the conventional multilevel SRMR-within and is computed
over its own cohort of clusters with finite, nonnegative SRMR values.
Its method metadata reports the number of contributing clusters and
their total weight.

Robust pooled indices are approximate configural-only indices. For an
included cohort, each raw target/baseline statistic is corrected by its
own mean-bias term `c_j * df_j` (saturated zero-statistic/zero-df blocks
contribute zero bias); robust RMSEA/CFI/TLI use these summed excesses
and each model's own overall scaling factors. Supported provenance is
effective ML with homogeneous original ML/MLM/MLR estimators, one
homogeneous `satorra.bentler`, `yuan.bentler`, or `yuan.bentler.mplus`
test, continuous complete/listwise data, known homogeneous likelihood,
and known `n_constrained = 0`. Other robust paths, constrained fits,
mismatched or unknown provenance, invalid scaling factors, and
robust-plus-Swain selection return `NA` with diagnostics. These are
descriptive approximations, not validated joint multigroup inference or
exact finite-sample corrections. `rmsea.robust` does not need baseline
statistics; robust CFI/TLI do, for the same complete matched cohort.

For constrained `cluster_fit` objects, pooled df subtracts
`n_constrained`, the number of reference parameters reused across
clusters. For `cluster_lrt` objects, the corresponding difference in
parameter counts is subtracted. Results with reused reference estimates
are approximate because the models are fitted separately rather than
jointly across clusters. Selecting a proper subset retains the original
adjustment and warns because reference estimates are not refitted to the
selected clusters.

Pooled RMSEA summarizes approximate model misfit across the included
clusters. It uses the pooled chi-square and adjusted df, rather than an
average of cluster RMSEA values, and accounts for the number of clusters
following the multigroup RMSEA convention. For constrained fits,
interpret it as a descriptive fit index based on estimates from the
reference model. Selecting a scaled chi-square gives scaled RMSEA, which
differs from lavaan's robust RMSEA.

The effective sample size is `N - J` under Wishart and `N` under normal
likelihood, where `N` is the total sample size and `J` the number of
included clusters. Plain data frames without a `likelihood` attribute
use `N - J`. RMSEA is `NA` if any included cluster's sample size is
missing, nonfinite, or nonpositive, or if pooled df or effective sample
size is nonpositive. The RMSEA calculation for `cluster_lrt` model
comparisons is unchanged; it does not include the cluster-count
multiplier. See the
[`vignette("cluster-fit-details", package = "clustinvar")`](https://marklhc.github.io/clustinvar/articles/cluster-fit-details.md)
for formulas.

Requesting `rmsea_ci = TRUE` adds `rmsea.ci.lower` and `rmsea.ci.upper`.
They are obtained by inverting the noncentral chi-square distribution
and transforming the noncentrality limits using the pooled RMSEA
normalization. These are approximate limits, not validated for all
designs or finite-sample settings. They are unavailable for scaled,
Swain-corrected, constrained, or provenance-free results. Requesting an
interval for a `cluster_lrt` object errors because its RMSEA uses a
different normalization. If the lower limit reaches the zero boundary,
it is clipped to zero, so exact-fit coverage may exceed the nominal
level. An exactly zero pooled chi-square returns `NA` for both limits
with a diagnostic because noncentrality inversion is undefined.
