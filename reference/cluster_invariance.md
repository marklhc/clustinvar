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
  ...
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
  vector (or factor) matching the rows of `data`.

- model:

  Lavaan model syntax string. The configural stage fits the model as
  supplied; metric and scalar models additionally require a
  single-factor CFA.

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

  Optional character or numeric vector of cluster IDs to select.
  Selection is applied to the configural result after the per-cluster
  fits, so it shapes everything returned, including the configural
  table. Unknown IDs error, and at least two selected clusters are
  required; see
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md).

- max_steps:

  For metric and scalar profile models, maximum scoring updates; see
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md).

- control:

  For metric and scalar profile models, named profile-control list; see
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md).

- return_lavaan:

  Logical. Retain the per-cluster configural lavaan fits (required for
  metric and scalar models) and, for profile fits, the final conditional
  fits.

- sample.cov, sample.mean, sample.nobs:

  Covariance-moment input in lavaan's style; see
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
  A named covariance matrix or list of matrices per cluster, optional
  means (required for scalar models), and `sample.nobs` (required with
  `sample.cov`): a named numeric vector of one sample size per
  covariance matrix.

- sample.cov.rescale:

  Logical passed with lavaan-style moment input; see
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).

- swain_correction, adjust:

  Applied to the configural-stage results; for moment input they are
  passed to
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).

- ...:

  Additional arguments reserved for future invariance levels.

## Value

A list of class `cluster_invariance` with elements `level` (the
requested model: `"configural"`, `"metric"`, or `"scalar"`), `method`,
`configural` (the configural
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
object), and, for metric and scalar models, `result` (a `cluster_metric`
or `cluster_scalar` object). Print methods summarize both stages;
[`summary()`](https://rdrr.io/r/base/summary.html) returns the object
unchanged.

## Details

Raw-data input fits the model separately within each cluster (Wishart
likelihood, ordinary ML, expected information) with a mean structure so
the same fits support metric and scalar models; no pooled reference
model is estimated, and at least two clusters are required in every
input mode. Covariance-moment input uses the
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
moment interface: supply `sample.cov` (unbiased covariance matrices),
optionally `sample.mean`, and the required `sample.nobs` as named
entries per cluster. Means are required for scalar models. A previously
returned `configural` result from `cluster_invariance()` (or a
compatible configural
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
object) may be passed as `data` to avoid refitting the configural stage.

Metric and scalar estimation uses the distributed estimators documented
in
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
and
[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md):
MD combines cluster estimates with their delta-method covariances
(Wald-type equality test), and profile refits each cluster conditionally
at common coordinates. LR tests compare the constrained model with the
configural model, not metric versus scalar.

## Examples

``` r
if (FALSE) { # \dontrun{
cfg <- cluster_invariance(dat, cluster = "country", model = model)
metric <- cluster_invariance(cfg$configural,
  cluster.equal = "loadings", marker = "item1")
scalar <- cluster_invariance(dat, cluster = "country", model = model,
  cluster.equal = c("loadings", "intercepts"), marker = "item1")
# Covariance-moment input
moment_fit <- cluster_invariance(model = model,
  sample.cov = covariances, sample.mean = means, sample.nobs = sizes,
  cluster.equal = "loadings", marker = "item1")
} # }
```
