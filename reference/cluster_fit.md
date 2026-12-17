# Evaluate Cluster-Specific Fit with Optional Constraint Levels

This function fits the same model separately within each cluster,
applying different constraint levels to evaluate measurement invariance
across clusters.

## Usage

``` r
# S3 method for class 'data.frame'
cluster_fit(
  x,
  cluster,
  model = NULL,
  fit_function = lavaan::cfa,
  fit_measures = NULL,
  constraint = c("none", "loadings", "intercepts", "lv.means", "lv.variances",
    "residuals", "all"),
  swain_correction = TRUE,
  adjust = "BH",
  return_lavaan = FALSE,
  fit_function_args = list(),
  ...,
  small_sample_correction = "swain"
)

cluster_fit(x = NULL, ...)

# S3 method for class 'lavaan'
cluster_fit(
  x,
  fit_measures = NULL,
  constraint = c("none", "loadings", "intercepts", "lv.means", "lv.variances",
    "residuals", "all"),
  swain_correction = TRUE,
  adjust = "BH",
  return_lavaan = FALSE,
  ...,
  small_sample_correction = "swain"
)

# Default S3 method
cluster_fit(
  x = NULL,
  model = NULL,
  sample.cov = NULL,
  sample.mean = NULL,
  sample.nobs = NULL,
  sample.cov.rescale = FALSE,
  constraint = "none",
  fit_measures = NULL,
  swain_correction = TRUE,
  adjust = "BH",
  return_lavaan = FALSE,
  ...,
  small_sample_correction = "swain"
)
```

## Arguments

- x:

  A fitted `lavaan` object (typically from
  [`lavaan::cfa()`](https://rdrr.io/pkg/lavaan/man/cfa.html) with a
  `cluster` argument for multilevel CFA), a `data.frame`, or `NULL` when
  supplying covariance-moment arguments. A fitted object supplied as `x`
  must contain raw observations. A reference fitted from moments may
  instead be supplied as `model` with real observations in `x`, or the
  moments may be supplied directly through `sample.cov` and
  `sample.nobs`.

- cluster:

  Name of the column in `x` identifying cluster membership, or a vector
  matching the rows of `x`. The column or vector must be one-dimensional
  and atomic (factors are supported; complex IDs are not). Distinct
  non-missing IDs must have distinct character keys. Empty keys and keys
  made entirely of ASCII spaces, tabs, carriage returns, or line feeds
  are rejected. Surrounding whitespace on otherwise valid keys is
  preserved for matching.

- model:

  For data-frame input, a model syntax string, pre-fitted `lavaan`
  reference, or `NULL` when the fitting function infers the model. For
  covariance-moment input, a lavaan model syntax string.

- fit_function:

  The lavaan fitting function to call. Defaults to
  [`lavaan::cfa`](https://rdrr.io/pkg/lavaan/man/cfa.html). Also accepts
  [`lavaan::sem`](https://rdrr.io/pkg/lavaan/man/sem.html),
  [`lavaan::lavaan`](https://rdrr.io/pkg/lavaan/man/lavaan.html), or
  [`lavaan::efa`](https://rdrr.io/pkg/lavaan/man/efa.html) for
  exploratory factor analysis. A custom fitter that returns an ML fit
  must honor the likelihood resolved by `cluster_fit()`.

- fit_measures:

  Character vector of fit measures to extract. If `NULL`, defaults to
  unscaled measures (`chisq`, `df`, `pvalue`, `rmsea`) for standard
  estimators, or scaled measures (`chisq.scaled`, `df.scaled`,
  `pvalue.scaled`, `rmsea.scaled`, `chisq.scaling.factor`) for robust
  (MLR/Yuan-Bentler) estimators. Use explicit measure names, not
  lavaan's `"all"` selector. Names are normalized to lowercase;
  unavailable lavaan measures are returned as numeric `NA` and omitted
  measures are identified in `note`. Request `srmr` here and
  `fit_indices = "srmr.rms"` in
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
  for pooled SRMR. Swain columns are derived from base measures when
  correction is enabled; requesting their names does not enable
  correction or add the base measures. With Yuan 2005 selected, the base
  chi-square, df, and p-value are always included; `rmsea` or
  `rmsea.yuan2005` also requests the base RMSEA. Request `cfi.yuan2005`
  and/or `tli.yuan2005` to collect the ordinary independence baseline
  and compute experimental target-only indices for eligible
  complete/listwise ML fits. Request `cfi` and/or `tli` separately to
  also report the uncorrected indices. Unversioned `.yuan` column names
  are no longer accepted. With `small_sample_correction = "yuan2017"` on
  Wishart MLM fits, request any of `rmsea.scaled.yuan2017`,
  `rmsea.robust.yuan2017`, `cfi.scaled.yuan2017`, and
  `cfi.robust.yuan2017` for local sensitivity diagnostics. The
  corresponding uncorrected indices need not be requested. No Yuan 2017
  fit indices are supported for SB-FIML. To pool the corrected
  statistics, use
  `pool_cluster_chisq(..., chisq_col = "chisq.scaled.yuan2017", use_swain = FALSE)`
  (or `"chisq.sb.fiml.yuan2017"` for SB-FIML); the pooled p-value is
  nominal and exploratory. Yuan 2017 scaled indices remain local and
  cannot be pooled; Wishart MLM pooling also supports experimental
  target-only `rmsea.robust.yuan2017`, `cfi.robust.yuan2017`, and
  `tli.robust.yuan2017` indices.

- constraint:

  A single constraint level: `"none"` (configural: no parameters fixed
  to reference estimates), `"loadings"` (metric: loadings fixed),
  `"intercepts"` (scalar: loadings and observed intercepts fixed,
  cluster-specific latent means allowed), `"lv.means"` (also fixes
  latent means), `"lv.variances"` (metric plus fixed latent variances),
  `"residuals"` (metric plus fixed residual variances), or `"all"`
  (implied covariance fit, with means handled subject to the reference
  restrictions). Supply one level rather than a combination. To estimate
  a common scalar pattern across clusters, use
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  with `cluster.equal = c("loadings", "intercepts")`. Covariance-moment
  input currently supports only `"none"`.

- swain_correction:

  A single `TRUE` or `FALSE`. If `small_sample_correction` is omitted,
  `TRUE` (default) selects Swain and `FALSE` disables correction.
  Swain's (1975) method applies a small-sample correction to chi-square
  statistics for each cluster and adds the corrected values as new
  columns, alongside the always-present uncorrected statistics. For
  unscaled fit measures this adds `chisq.swain`, `pvalue.swain`, and
  `c.swain`; for scaled fit measures it adds `chisq.scaled.swain`,
  `pvalue.scaled.swain`, and `c.swain`. If RMSEA
  (`rmsea`/`rmsea.scaled`) or robust RMSEA (`rmsea.robust`) is
  requested, Swain-corrected versions (`rmsea.swain`,
  `rmsea.scaled.swain`, `rmsea.robust.swain`) are added too. If both raw
  and scaled families are present, each uses its own degrees of freedom;
  `c.swain` records the active (scaled) family's factor. The base
  columns (`chisq`, `chisq.scaled`, etc.) are never overwritten. Outside
  `test = "fiml.sb"`, Swain requires a verified covariance-only test. A
  mean structure is allowed if all observed means can vary freely at
  fixed covariance. If means are restricted or this condition cannot be
  verified, the corrected values are `NA` and `note` explains why; base
  statistics and admissibility are unchanged. Corrected robust RMSEA
  additionally requires a finite base `rmsea.robust` and a test verified
  to use pure scaling with unchanged degrees of freedom.

- adjust:

  `NULL` or a single p-value adjustment method (or unambiguous prefix)
  accepted by
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Default
  is `"BH"` (Benjamini-Hochberg). Set to `"none"` or `NULL` to skip
  adjustment. When applied, adjusted p-values are added as new columns
  with an `.adj` suffix alongside the original p-value columns. Each
  p-value column is adjusted separately over its nonmissing values using
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) without
  an explicit `n`. Missing entries stay missing. Later selection,
  filtering, or reuse of fitted results does not recompute the stored
  adjustments.

- return_lavaan:

  Logical. If `TRUE`, stores the per-cluster fitted lavaan objects as a
  `"lavaan_fits"` attribute on the result. Access via
  [`cluster_lavaan_fits()`](https://marklhc.github.io/clustinvar/reference/cluster_lavaan_fits.md)
  or `attr(x, "lavaan_fits")`. Default is `FALSE`. For covariance input
  this is needed to use the result with
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md),
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md),
  or
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md).

- fit_function_args:

  Named list of additional arguments passed to `fit_function` for each
  cluster fit (e.g., `nfactors` and `rotation` for
  [`lavaan::efa`](https://rdrr.io/pkg/lavaan/man/efa.html)). Also used
  for the pooled reference fit. Arguments in `...` take precedence,
  including when they use a different spelling of the same lavaan
  option. Defaults to an empty list. To select SB-FIML, set
  `test = "fiml.sb"` once, in `...` or in `fit_function_args`. When
  selected in `...`, `fit_function_args` may also explicitly set
  `test = "standard"`, the test used by the underlying lavaan fits.

- ...:

  Additional arguments passed to lavaan for data-frame or fitted- lavaan
  inputs, e.g. `check.gradient = FALSE` or `warn = FALSE`. The
  `likelihood = "normal"` override applies to those methods; Wishart is
  fixed for covariance input. Covariance input also fixes the estimator,
  test, standard errors, and information settings required by the
  invariance estimators. `return_lavaan = TRUE` is needed to retain fits
  for subsequent calls to
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md),
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md),
  or
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md).
  `test = "fiml.sb"` selects the custom SB-FIML correction for raw
  observations (see Details).

- small_sample_correction:

  A single string, named exactly: `"swain"` (default), `"none"`,
  `"yuan"` (an alias for `"yuan2015"`), `"yuan2015"` (Yuan, Tian, and
  Yanagihara, 2015), `"yuan2005"` (legacy Yuan 2005/Herzog–Boomsma
  correction), or `"yuan2017"` (Yuan, Yang, and Jiang, 2017). If both
  selectors are supplied, `swain_correction` must be `TRUE` for
  `"swain"` and `FALSE` otherwise.

- sample.cov:

  A named covariance matrix for one cluster, or a named list of
  covariance matrices for multiple clusters. Matrices should use the
  unbiased `(n - 1)` denominator. With multiple matrices, their names
  become the cluster IDs; unnamed lists receive IDs `"1"`, `"2"`, and so
  on.

- sample.mean:

  Optional named mean vector for one cluster, or a named list of mean
  vectors for multiple clusters. Supply means for every cluster or none.

- sample.nobs:

  Required with `sample.cov`: sample size for one cluster, or a named
  numeric vector of sample sizes corresponding to the covariance
  matrices. Names may be used to align multiple clusters.

- sample.cov.rescale:

  Logical passed with lavaan's sample moments. Defaults to `FALSE`,
  appropriate for unbiased sample covariances and the package's default
  Wishart likelihood. When `TRUE`, lavaan rescales each covariance as
  documented for
  [`lavaan::cfa()`](https://rdrr.io/pkg/lavaan/man/cfa.html).

## Value

A data frame with class `"cluster_fit"` (inherits `"data.frame"`) with
one row per reported cluster containing:

- `cluster`: Cluster ID

- `n_j`: Sample size in that cluster

- Fit measure columns as requested, using lavaan's native (dot-style)
  naming, e.g. `chisq`, `df`, `pvalue`, `rmsea` for unscaled measures.

- When Swain is selected, additional `chisq.swain` /
  `chisq.scaled.swain`, `pvalue.swain` / `pvalue.scaled.swain`,
  `rmsea.swain` / `rmsea.scaled.swain` / `rmsea.robust.swain` (as
  applicable), and `c.swain` columns. When `df <= 0` (saturated cluster
  model), the Swain correction is not applied and `c.swain = NA` for
  that row.

- With `"yuan2005"`, additional `chisq.yuan2005`, `pvalue.yuan2005`, and
  `c.yuan2005` columns, plus `rmsea.yuan2005` when base RMSEA is
  returned. For custom SB-FIML, the corrected columns are
  `chisq.sb.fiml.yuan2005`, `pvalue.sb.fiml.yuan2005`, and
  `rmsea.sb.fiml.yuan2005` (factor `c.yuan2005`). Ineligible corrections
  are `NA` and explained in `note`, without changing the base statistics
  or admissibility. The `yuan2005_info` attribute contains per-cluster
  eligibility and data-mode records.

- With `"yuan2017"`, `chisq.scaled.yuan2017`, `pvalue.scaled.yuan2017`,
  and `c.yuan2017` report the corrected statistic, nominal p-value on
  `df.scaled`, and multiplier of `chisq.scaled`. The `yuan2017_records`
  attribute is keyed by cluster and details eligibility and computation.
  Requested Yuan 2017 fit indices are added as separate columns. With
  `test = "fiml.sb"`, the columns are instead `chisq.sb.fiml.yuan2017`,
  `pvalue.sb.fiml.yuan2017`, and `c.sb.fiml.yuan2017` (the net
  multiplier of `chisq.sb.fiml`). The SB-FIML corrected p-value uses
  `df` and receives the usual cross-cluster adjustment when `adjust` is
  not `"none"` or `NULL`. Ineligible corrections are `NA` with a reason
  in `note`.

- When `adjust` is not `"none"` or `NULL`, adjusted p-value columns with
  an `.adj` suffix (e.g., `pvalue.adj`, `pvalue.scaled.swain.adj`).

- `note`: Any warnings (e.g., `"n_j <= P"`, `"Fit failed"`)

- `admissible`: Logical. `TRUE` if the cluster fit is structurally valid
  (converged, passed lavaan post-fit checks, has a valid scaling factor
  for nonsaturated robust fits, and produced finite chi-square/df when
  those measures are requested). See
  [`vignette("cluster-fit-details", "clustinvar")`](https://marklhc.github.io/clustinvar/articles/cluster-fit-details.md)
  for details.

- `admissibility_note`: Short character string explaining why the
  cluster is inadmissible, or empty if admissible.

## Details

The data-frame method always fits clusters using observations in `x`,
even when `model` is a reference fit from another dataset. Rows with
missing cluster IDs are excluded with a warning; listwise deletion
follows the resolved lavaan missing-data option. Clusters with no usable
observations after missing-data handling have no result row and do not
enter pooling. The `omitted_clusters` attribute records their IDs, and
one warning lists them unless `warn = FALSE` is explicitly supplied.
This includes whole clusters dropped for missing fixed exogenous
variables under ordinary FIML (`missing = "ml"`); the `missing = "ml.x"`
option does not apply that deletion.

The `"yuan"` and `"yuan2015"` options implement the `q - 2p` variant of
Yuan, Tian, and Yanagihara (2015, Table 3,
[doi:10.1007/s11336-013-9386-5](https://doi.org/10.1007/s11336-013-9386-5)
). It multiplies the Wishart statistic by
`(N - (2.381 + 0.367*p + 0.003*(q - 2*p))) / (N - 1)`, where `N` is
retained sample size, `p` is the number of observed variables, and
`q = p*(p + 1)/2 - df` is the verified covariance dimension when `df` is
the structural degrees of freedom of the ordinary test. The correction
requires a converged, verified continuous covariance-only ML-family fit.
Structurally inadmissible fits that otherwise qualify receive the
correction with an extrapolation note, without changing admissibility.
The study excluded inadmissible fits, so this extension is not validated
by the calibration evidence. Ridge-modified covariance and constrained
observed means are unsupported. Freely varying observed means do not
count in `q`. Ineligible rows retain their base results and
admissibility. A zero-df model has no local correction; verified
saturated ordinary configural fits can contribute zero chi-square and
zero df when pooling.

Like Swain, Yuan 2015 adds chi-square, p-value, and available RMSEA
columns with its own suffix (`.yuan2015`), and `c.yuan2015` for the
active family. Each family uses its own df; for MLMV the multiplier is
applied directly to the shifted statistic. For MLMVS, the fractional
reference df is used both to evaluate the scaled statistic and as a
heuristic plug-in in `q = p*(p + 1)/2 - df`; the resulting `q` is not a
structural dimension. Adjusted p-values are added if requested. The
normal-likelihood multiplier uses `N` instead of `N - 1` in the
denominator. Scaled tests are heuristic extensions, not calibrated Yuan
2015 tests. As with Swain, corrected robust RMSEA is unavailable without
finite base `rmsea.robust` and verified pure scaling. Verified complete
FIML uses the normal listwise convention; incomplete FIML and custom
SB-FIML use retained-N sensitivity with nominal p-values and descriptive
RMSEA. Completeness is checked before case deletion. Ordinary FIML
correction is unavailable if original completeness cannot be determined.
Reusing reference estimates is not an independent calibration setting.

`N < max(50, 2*p)` or `p < 6` is flagged in the row note and in one
aggregated warning per fit, but does not by itself suppress the
correction.
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
uses available corrected p-values and RMSEA by default.

The `"yuan2017"` option implements the recommended 20-predictor (`e20`)
empirical correction to the mean-scaled Satorra–Bentler statistic (Yuan,
Yang, and Jiang, 2017, Tables 5 and 7,
[doi:10.1080/00273171.2017.1354759](https://doi.org/10.1080/00273171.2017.1354759)
). Use it with `constraint = "none"`, `estimator = "MLM"`, and
`likelihood = "wishart"`; `cluster_fit()` already defaults to Wishart
for MLM, so `likelihood` may be omitted.
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
instead requires explicit `likelihood = "wishart"` because robust
configural fits default to normal likelihood. Outside the complete-data
SB-FIML extension below, other estimators and tests are ineligible;
other cluster constraints and moment input are unsupported. A compatible
fit that cannot verify the required provenance gets `NA` and a reason in
`note`. A fitted reference supplies its retained raw cases, but its
inherited options are not overridden; set `information = "expected"`
when a multilevel reference does not already use it. It uses the exact
retained observations from a converged, admissible, unweighted,
continuous listwise fit, with expected information and positive model
df. An unrestricted observed-mean structure is allowed. Fixed exogenous
moments, equality and inequality constraints, parameter bounds, and
user-supplied asymptotic covariances are unsupported. The observed
covariance must be nonsingular with `n_j > p`; the covariance of the
casewise products may be rank deficient. Sample conditions outside the
study's size ranges are marked as extrapolations. The published
calibration covers correctly specified CFAs with unidimensional
indicators; path models, free-mean models, and misspecified models are
extrapolations. For `test = "fiml.sb"`, the extension requires complete
retained raw observations for every model variable and a verified,
admissible SB-FIML fit with unrestricted observed means at fixed
covariance. The SB-FIML trace sets its information options internally.
Partially missing retained data yield `NA` corrections with a reason in
`note`; no complete-case substitute is used. This extension uses the
same sandwich spectrum as the base SB-FIML trace, converted to the
Wishart covariance scale by `((N - 1) / N)^2` for the e20 predictors and
the calibrated SB statistic. This conversion assumes a scale-equivariant
model; its use with other models is an extrapolation. The e20 multiplier
of that calibrated statistic uses the normal-likelihood divisor `N`. The
reported net multiplier also includes this covariance-scale conversion.
The underlying SB-FIML result is unchanged. The extension does not apply
to
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md).
The correction assumes independent observations within each cluster and
does not account for serial dependence or missingness mechanisms. The
optional scaled indices use the corrected statistic minus its df. The
robust indices rescale the corrected statistic to the raw ML scale and
subtract df times the original Satorra–Bentler scaling factor. Both
RMSEA variants use retained `N - 1` Wishart normalization. CFI compares
the target with an independence model fit on exactly the same cases;
that model is fit only when a corrected CFI is requested, has its own
`e20` correction, and uses its own df and scaling factor. An unavailable
baseline yields `NA` only for corrected CFI, with a reason in `note`.
These indices are local sensitivity diagnostics, not validated
corrections. The corrected tests can be pooled explicitly with
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
using `use_swain = FALSE` and a nominal reference tail; the local
indices are not pooled. Base fit statistics, admissibility, and RMSEA
cutoffs are unchanged;
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
p-value cutoffs use the corrected p-value when present.

The legacy `"yuan2005"` option supports ordinary continuous ML
covariance tests using listwise observations or Wishart covariance
moments. Yuan 2005 requires independent configural fits
(`constraint = "none"`). The normal and Wishart likelihoods use
effective cluster sizes of N and N minus 1, respectively. The correction
uses the numbers of observed and latent variables in the actual cluster
model; between-level factors in a multilevel reference are not counted.
Mean structures are allowed only when observed means can vary freely at
fixed covariance. Scaled lavaan tests (including MLR with FIML),
inequality constraints, finite bounds on free parameters, and unverified
covariance-only tests receive no Yuan 2005 correction; no other
correction is substituted. To pool Yuan 2005 explicitly, use
`pool_cluster_chisq(result, chisq_col = "chisq.yuan2005", use_swain = FALSE)`.
A verified saturated configural fit can contribute zero to this pooled
statistic, but has no local correction factor, p-value, or RMSEA.

For ordinary normal-ML FIML (`likelihood = "normal", missing = "ml"`),
Yuan 2005 uses the same correction as normal listwise ML when all
modeled observations were complete before deletion and retained. With
incomplete FIML and verified saturated H1 estimation, the same factor
using the retained sample size is an empirical sensitivity analysis, not
a pattern-specific calibration: the p-value is nominal and RMSEA is
descriptive. The same sensitivity calculation can instead be applied to
the custom SB-FIML statistic (`test = "fiml.sb"`); this is not a
Yuan–Bentler robust test. Pool the latter explicitly with
`chisq_col = "chisq.sb.fiml.yuan2005", use_swain = FALSE`.

The experimental `cfi.yuan2005` and `tli.yuan2005` use the Yuan
2005-adjusted target against the uncorrected ordinary ML independence
model fitted to the same observations (or covariance moments). No Yuan
2005 or Bartlett factor is applied to the baseline. These indices
require the verified matching baseline and are not available for
incomplete FIML, custom SB-FIML, or scaled robust statistics. SRMR is
not changed.

Calling `cluster_fit()` on an existing `cluster_fit` object is an error;
use
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
for invariance analysis or
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
to select clusters.

Subsetting a `cluster_fit` result with `[` follows data-frame drop
rules. Subsets that remain data frames retain fit metadata, including
the original reference parameter count and the initial fitted output IDs
(`fitted_cohort`), and align per-cluster metadata to selected rows. A
subset that retains the `cluster_fit` class also retains row IDs even if
the `cluster` column is dropped. A plain data frame needs an explicit
`cluster` column for ID-based selection.

For observation-based input, `reference_source` distinguishes a
reference fitted from the input (`"input"`), the supplied fitted-lavaan
input (`"fitted_reference"`), and a reference supplied separately from
the raw data (`"external"`). The fitted output IDs do not identify the
cohort of an external reference.

For fitted-lavaan input, clusters known to the reference but left with
no usable rows under the resolved missing-data policy remain in the
output with `n_j = 0` and a diagnostic note. If lavaan already discarded
rows when fitting the reference, `reference_prior_row_loss` records the
number discarded (`NA` if unavailable). The warning, unless suppressed
by explicit `warn = FALSE`, reports only the aggregate loss: the
discarded IDs are unknown, as is whether any whole cluster was lost. Use
the original raw data to diagnose which clusters were excluded.

The function extracts the within-level parameter table from the MCFA
model, applies the requested constraint level, and then fits the local
model to each cluster separately.

With `constraint = "all"` and incomplete data fitted by FIML, when mean
restrictions permit the plug-in, observed means come from the saturated
H1 fit. They need not maximize the likelihood at the fixed reference
covariance, so that evaluation need not be a conditional likelihood
optimum.

With `test = "fiml.sb"`, clusters are fitted with the standard ML test,
normal likelihood, FIML (`missing = "ml"`), a mean structure and a
saturated H1. Conflicting explicit settings are rejected. The raw ML
`chisq`, `df`, and `pvalue` are preserved; the custom test adds
`chisq.sb.fiml`, `c.sb.fiml`, `pvalue.sb.fiml`, and `rmsea.sb.fiml`.
Per-cluster SB-FIML RMSEA is `sqrt(max(T - df, 0) / (df * n_j))`, where
`T` is the corrected statistic and `n_j` is that cluster's retained
sample size; the Swain variant substitutes the Swain statistic. When
Swain is requested,
[`fiml_sb()`](https://marklhc.github.io/clustinvar/reference/fiml_sb.md)
computes the empirical adjustment once, using retained `N`; results are
reported as `c.swain` and the `.swain` variants of the custom
chi-square, p-value, and RMSEA. A failed SB-FIML correction is marked
inadmissible with a per-cluster note. An unavailable optional Swain
adjustment is noted without changing admissibility. The saturated H1 EM
step is rerun for partially observed data, which adds computational
cost. The correction is not calibrated for general MAR or serial
dependence. The plug-in `constraint = "all"` and covariance-moment input
are unsupported. With a fitted reference, only observations stored in
that object are available. If the original fit used listwise deletion,
refit the reference on the original raw data with `missing = "ml"`, or
pass the original raw data directly to `cluster_fit()` via the
data-frame method. Fixed reference parameters under other constraint
levels can be used for descriptive fit diagnostics, not nested LRTs or
distributed invariance.

When `fit_measures` includes baseline-relative indices (e.g., `cfi`,
`tli`), the per-cluster target chi-square/df and baseline chi-square/df
statistics are collected automatically from the same per-cluster fits
(lavaan computes the baseline model in the same fit when needed); no
additional model refits are triggered. For robust (scaled) estimators,
the raw and scaled target statistics, their scaling factor, and the
baseline scaled statistics and baseline scaling factor are collected as
well. Requesting a baseline-relative measure while disabling baseline
fitting via `baseline = FALSE` is rejected with an error, because lavaan
would otherwise implicitly compute the independence model during
fit-measure extraction. These baseline columns prepare pooled CFI/TLI
computation in
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
(a later stage); calling
`pool_cluster_chisq(..., fit_indices = c('cfi', ...))` without them
currently errors with guidance on how to collect them.

Per-cluster fitting provenance (the original estimator, robust test
family, likelihood convention, missing-data mode, and categorical
status, taken from the effective per-cluster fits including fallbacks)
is stored as a `"provenance"` attribute on the result. It is retained
regardless of `return_lavaan`, and a conservative eligibility guard
([`.robust_provenance_guard()`](https://marklhc.github.io/clustinvar/reference/dot-robust_provenance_guard.md))
is available for later stages to verify that robust pooled indices
combine statistics from compatible fits.

- **Configural (`"none"`)**: Re-estimates the reference model structure,
  retaining its identification constraints, fixed covariance parameters,
  labels, and observed-intercept restrictions, including ordinal
  identification. Automatically fixed continuous within-level intercepts
  in multilevel references are released for local estimation.

- **Metric (`"loadings"`)**: Fixes loadings to reference estimates.
  Factor variances and covariances are estimated locally where reference
  restrictions allow.

- **Scalar (`"intercepts"`)**: Fixes loadings and observed intercepts to
  reference estimates. Automatically fixed latent means are freed so
  clusters can differ in factor location; explicit fixed-mean
  restrictions are retained.

- **Scalar with equal latent means (`"lv.means"`)**: Also fixes latent
  means to their reference values, using zero if a latent mean is
  absent.

- **Fixed latent variances (`"lv.variances"`)**: Fixes loadings and
  latent variances to reference estimates. Latent covariances and
  residual variances remain locally estimable where reference
  restrictions allow.

- **Fixed residual variances (`"residuals"`)**: Fixes loadings and
  residual (unique) variances to reference estimates. Latent variances
  and covariances remain locally estimable where reference restrictions
  allow.

- **Implied fit (`"all"`)**: Fixes covariance parameters at the
  reference estimates. With unrestricted observed means, it evaluates
  the model at the cluster-specific sample means (saturated H1 means
  under FIML). If mean restrictions prevent that plug-in, it preserves
  fixed intercepts and re-estimates only eligible local intercepts.
  Ordinal models and restrictions linking local intercepts to parameters
  fixed at the reference estimates are not supported at this level.

The levels are not a single ladder: `"lv.variances"` and `"residuals"`
each extend `"loadings"` independently of the scalar levels.

The two scalar constraints require a continuous reference fitted with a
mean structure (`meanstructure = TRUE`) and freely estimated intercepts
for the modeled observed variables. For two-level references, loadings
come from the within level, but observed intercepts and (for
`"lv.means"`) latent means come from the between level, not the
within-level identification zeros. Factors must share the same
indicators and are matched by name or by a unique indicator set.
Transferring an estimated or nonzero latent mean requires a shared
observed marker with a fixed nonzero loading at both levels; its loading
ratio aligns the factor units and signs. A factor with no between-level
counterpart retains a zero mean.

The scalar levels check local identification before reporting fit
statistics. `n_constrained` counts distinct reused reference-free
parameters. Pooled inference is unavailable for `"intercepts"` because
the count includes intercept directions that cluster-specific latent
means can absorb. Pooling `"lv.means"` is also unavailable with explicit
reference equality or inequality constraints, which can change the
effective parameter count.

For robust estimators (e.g., MLR), the function automatically includes
scaled fit measures and their scaling factors so they can be pooled
across clusters.

Per-cluster fits inherit the reference estimator, robust test, and
information options. These settings can differ from a fresh lavaan
call's defaults after changing likelihood. Recognized top-level lavaan
arguments can use dotted or snake-case spellings (e.g., `fixed.x` or
`fixed_x`). Explicit arguments override inherited options regardless of
spelling; use only one spelling in each argument source. Names inside
option lists and names of explicitly declared custom fitter arguments
are not rewritten. Package arguments, such as `sample.cov.rescale` with
moment input, keep their documented spelling.

Chi-square reference distributions and Swain corrections are
approximations; Wishart scaling does not make covariance-model tests
exact in finite samples. Swain correction is intended for continuous
covariance models; its application to robust tests is a heuristic
extension.

When robust RMSEA (`rmsea.robust`) is requested along with scaled
measures, a Swain-corrected *robust* RMSEA is computed using the
per-cluster scaling factor (`chisq.scaling.factor`) in place of `c_hat`.
This is an approximation for `satorra.bentler`/`yuan.bentler.mplus`-type
robust tests; it will not exactly reproduce lavaan's `rmsea.robust` for
`scaled.shifted` tests, which also apply a shift-parameter correction to
`c_hat`.

Multiple-group reference fits are not supported. For multilevel
references, only observed and latent variables in the within-level model
are used. Sampling weights are not supported; omit weight arguments and
use an unweighted reference fit. Raw-input `panel =` preprocessing,
fitted casewise likelihoods (including long-panel lags and random
slopes), external lavaan estimation backends, and data-defined (`:~`)
parameters are not supported. Ordinary wide repeated-measures CFA is
supported: reshape before calling `cluster_fit()` and supply cluster IDs
for the wide rows. A reference already reshaped by lavaan is usable with
matching wide variables in `x` if it otherwise meets the reference
requirements. A custom fitter can consume `panel` or `backend` as its
own explicitly declared arguments; the lavaan objects it returns must
still meet the scope requirements above.

## Examples

``` r
library(lavaan)
#> This is lavaan 0.7-4
#> lavaan is FREE software! Please report any bugs.
demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
# Fit a random-intercepts MCFA model
model <- '
  level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4
'
fit <- lavaan::cfa(
  model,
  data = demo_subset,
  cluster = "cluster"
)
#> Warning: lavaan->lav_model_vcov():  
#>    The variance-covariance matrix of the estimated parameters (vcov) does not 
#>    appear to be positive definite! The smallest eigenvalue (= -5.318029e-03) 
#>    is smaller than zero. This may be a symptom that the model is not 
#>    identified.

# Configural invariance (no constraints)
config_results <- cluster_fit(
  fit,
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE
)

# Metric invariance (loadings fixed to MCFA estimates)
metric_results <- cluster_fit(
  fit,
  constraint = "loadings",
  check.gradient = FALSE,
  warn = FALSE
)
```
