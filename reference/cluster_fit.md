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
  constraint = c("none", "loadings", "lv.variances", "residuals", "all"),
  swain_correction = TRUE,
  adjust = "BH",
  return_lavaan = FALSE,
  fit_function_args = list(),
  ...
)

cluster_fit(x, ...)

# S3 method for class 'lavaan'
cluster_fit(
  x,
  fit_measures = NULL,
  constraint = c("none", "loadings", "lv.variances", "residuals", "all"),
  swain_correction = TRUE,
  adjust = "BH",
  return_lavaan = FALSE,
  ...
)
```

## Arguments

- x:

  A fitted `lavaan` object (typically from
  [`lavaan::cfa()`](https://rdrr.io/pkg/lavaan/man/cfa.html) with a
  `cluster` argument for multilevel CFA), or a `data.frame` when using
  the cluster_fit.data.frame method.

- cluster:

  Name of the column in `x` identifying cluster membership, or a vector
  (or factor) matching the rows of `x`.

- model:

  Model specification string (e.g., lavaan syntax for CFA/SEM), a
  pre-fitted `lavaan` object to use as reference, or `NULL` to let the
  `fit_function` infer the model from data (supported by
  [`lavaan::efa`](https://rdrr.io/pkg/lavaan/man/efa.html)).

- fit_function:

  The lavaan fitting function to call. Defaults to
  [`lavaan::cfa`](https://rdrr.io/pkg/lavaan/man/cfa.html). Also accepts
  [`lavaan::sem`](https://rdrr.io/pkg/lavaan/man/sem.html),
  [`lavaan::lavaan`](https://rdrr.io/pkg/lavaan/man/lavaan.html), or
  [`lavaan::efa`](https://rdrr.io/pkg/lavaan/man/efa.html) for
  exploratory factor analysis.

- fit_measures:

  Character vector of fit measures to extract. If `NULL`, defaults to
  unscaled measures (`chisq`, `df`, `pvalue`, `rmsea`) for standard
  estimators, or scaled measures (`chisq.scaled`, `df.scaled`,
  `pvalue.scaled`, `rmsea.scaled`, `chisq.scaling.factor`) for robust
  (MLR/Yuan-Bentler) estimators.

- constraint:

  One of `"none"` (configural invariance: no constraints), `"loadings"`
  (metric invariance: loadings fixed to MCFA estimates),
  `"lv.variances"` (loadings and latent variances fixed, covariances
  free), `"residuals"` (loadings and residual variances fixed, latent
  covariances free), or `"all"` (implied MCFA fit: use ML estimates
  directly without re-fitting).

- swain_correction:

  Logical. If `TRUE` (default), applies Swain's (1975) small-sample
  correction to chi-square statistics for each cluster and adds the
  corrected values as new columns, alongside the always-present
  uncorrected statistics. For unscaled fit measures this adds
  `chisq.swain`, `pvalue.swain`, and `c.swain`; for scaled fit measures
  it adds `chisq.scaled.swain`, `pvalue.scaled.swain`, and `c.swain`. If
  RMSEA (`rmsea`/`rmsea.scaled`) or robust RMSEA (`rmsea.robust`) is
  requested, Swain-corrected versions (`rmsea.swain`,
  `rmsea.scaled.swain`, `rmsea.robust.swain`) are added too. The base
  columns (`chisq`, `chisq.scaled`, etc.) are never overwritten. If
  `FALSE`, no correction columns are added.

- adjust:

  P-value adjustment method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Default
  is `"BH"` (Benjamini-Hochberg). Set to `"none"` or `NULL` to skip
  adjustment. When applied, adjusted p-values are added as new columns
  with an `.adj` suffix alongside the original p-value columns.

- return_lavaan:

  Logical. If `TRUE`, stores the per-cluster fitted lavaan objects as a
  `"lavaan_fits"` attribute on the result. Access via
  [`cluster_lavaan_fits()`](https://marklhc.github.io/clustinvar/reference/cluster_lavaan_fits.md)
  or `attr(x, "lavaan_fits")`. Default is `FALSE`.

- fit_function_args:

  Named list of additional arguments passed to `fit_function` for each
  cluster fit (e.g., `nfactors` and `rotation` for
  [`lavaan::efa`](https://rdrr.io/pkg/lavaan/man/efa.html)). Also used
  for the pooled reference fit. Arguments in `...` take precedence.
  Defaults to an empty list.

- ...:

  Additional arguments passed to
  [`lavaan::lavaan()`](https://rdrr.io/pkg/lavaan/man/lavaan.html), e.g.
  `check.gradient = FALSE`, `warn = FALSE` for speed. The `likelihood`
  option defaults to `"wishart"`, which uses the unbiased sample
  covariance and an `n_j - 1` chi-square multiplier for continuous ML
  models. Pass `likelihood = "normal"` to use the N-based convention.
  With Wishart, the Swain correction is applied coherently, using
  `n_j - 1` as the effective sample size.

## Value

A data frame with class `"cluster_fit"` (inherits `"data.frame"`) with
one row per cluster containing:

- `cluster`: Cluster ID

- `n_j`: Sample size in that cluster

- Fit measure columns as requested, using lavaan's native (dot-style)
  naming, e.g. `chisq`, `df`, `pvalue`, `rmsea` for unscaled measures.

- When `swain_correction = TRUE`, additional `chisq.swain` /
  `chisq.scaled.swain`, `pvalue.swain` / `pvalue.scaled.swain`,
  `rmsea.swain` / `rmsea.scaled.swain` / `rmsea.robust.swain` (as
  applicable), and `c.swain` columns. When `df <= 0` (saturated cluster
  model), the Swain correction is not applied and `c.swain = NA` for
  that row.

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
follows the resolved lavaan missing-data option.

The function extracts the within-level parameter table from the MCFA
model, applies the requested constraint level, and then fits the local
model to each cluster separately.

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
  and labels. Observed intercepts are estimated locally.

- **Metric (`"loadings"`)**: Fixes loadings to MCFA estimates while
  freeing factor variances/covariances (necessary because the scale is
  fixed by the MCFA loadings).

- **Fixed latent variances (`"lv.variances"`)**: Fixes loadings and
  latent variances to MCFA estimates while freeing latent covariances
  and residual variances.

- **Fixed residuals (`"residuals"`)**: Fixes loadings and residual
  (unique) variances to MCFA estimates while freeing latent
  variances/covariances.

- **Implied fit (`"all"`)**: Does not re-fit; evaluates the model at the
  reference covariance parameters directly using `do.fit = FALSE`. These
  parameters are fixed for local degrees of freedom; observed intercepts
  are set to cluster-specific means when a mean structure is present.

For robust estimators (e.g., MLR), the function automatically includes
scaled fit measures and their scaling factors so they can be pooled
across clusters.

Per-cluster fits inherit the reference estimator, robust test, and
information options. These settings can differ from a fresh lavaan
call's defaults after changing likelihood. Chi-square reference
distributions and Swain corrections are approximations; Wishart scaling
does not make covariance-model tests exact in finite samples. Swain
correction is intended for continuous covariance models; its application
to robust tests is a heuristic extension.

When robust RMSEA (`rmsea.robust`) is requested along with scaled
measures, a Swain-corrected *robust* RMSEA is computed using the
per-cluster scaling factor (`chisq.scaling.factor`) in place of `c_hat`.
This is an approximation for `satorra.bentler`/`yuan.bentler.mplus`-type
robust tests; it will not exactly reproduce lavaan's `rmsea.robust` for
`scaled.shifted` tests, which also apply a shift-parameter correction to
`c_hat`.

Multiple-group reference fits are not supported. For multilevel
references, only observed and latent variables in the within-level model
are used.

## Examples

``` r
library(lavaan)
#> This is lavaan 0.7-3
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
