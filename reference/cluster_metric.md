# Estimate common loading ratios across independent cluster fits

Estimates a common single-factor loading pattern from independent
configural fits. The minimum-distance method pools loading ratios and
their complete delta-method covariance matrices. The profile method
starts at that MD estimate and refines it using separate conditional
cluster fits. For a single entry point covering the configural, metric,
and scalar stages, see
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md);
a `cluster_invariance(..., cluster.equal = "none")$configural` result is
a valid `x`. For scalar invariance (common loadings and intercept
contrasts), see
[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md).

## Usage

``` r
cluster_metric(
  x,
  marker,
  method = c("profile", "md"),
  clusters = NULL,
  max_steps = 10L,
  control = list(),
  return_lavaan = FALSE
)
```

## Arguments

- x:

  A configural
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  result with stored lavaan fits.

- marker:

  Observed indicator used to normalize the loading pattern.

- method:

  `"md"` or `"profile"`.

- clusters:

  Optional cluster IDs to select and re-estimate the pattern.

- max_steps:

  Maximum profile scoring updates. Zero is allowed.

- control:

  Named profile-control list: `max_backtracks` (10), `score_tolerance`
  (1e-6), `objective_tolerance` (1e-7), `nuisance_tolerance` (1e-6), and
  `armijo` (1e-4).

- return_lavaan:

  Retain final conditional lavaan fits (profile method only).

## Value

An object of class `cluster_metric`. `common` holds MD and final ratios
and model-based uncertainty; `md` holds Q, degrees of freedom, tail
probabilities, covariance, and descriptive cluster contributions.
`profile` holds optimization status, the per-cluster discrepancy errors
live in `diagnostics$cluster_profile`, and (only after regular score
convergence) an LR test. `trace` records accepted states; `diagnostics`
contains loading summaries, final cluster diagnostics, and rejected
trial reasons. Optional `lavaan_fits` contains conditional fits. Profile
statuses include `finite_step`, `score_converged`, `maximum_steps`,
`objective_stalled`, `line_search_failed`, `nuisance_not_converged`,
`initial_inadmissible`, and `initial_profile_failed`.

Underlying uncorrected ML fits are used even when `x` contains Swain
columns. Poor configural fit makes the metric comparison a conditional
diagnostic. Cluster contributions are not independent local tests.

## Details

The `"md"` method combines independent ratio estimates with their
complete delta-method covariance matrices. Its Q statistic is an
asymptotic Wald-type equality test, not a likelihood-ratio statistic.
The `"profile"` method starts at the MD pattern, refits each cluster
independently with common loadings fixed, and optionally refines the
common ratios by damped expected-information scoring. Finite-step
profile discrepancies are optimization approximations; the
metric-versus-configural likelihood-ratio test is included only at score
convergence. Profile standard errors use the inverse expected efficient
information and are not robust to misspecification.

Both methods require converged, admissible, complete-data, ordinary ML
Wishart configural fits with expected-information standard errors and
stored lavaan objects. Sampling weights, EFA, extra identification
restrictions, and explicit or option-based parameter bounds are not
supported; bounded models are rejected because conditional refits must
preserve model space. All observed variables must be indicators of the
single factor; covariances between the factor and observed variables are
not supported. Use `constraint = "none"`, `se = "standard"`,
`information = "expected"`, `store.vcov = TRUE`, and
`return_lavaan = TRUE` when creating the input. This method is distinct
from `cluster_fit(..., constraint = "loadings")`, which fixes loadings
to a previously fitted multilevel reference.

## Examples

``` r
if (FALSE) { # \dontrun{
cfg <- cluster_fit(dat, cluster = "country", model = model,
  constraint = "none", estimator = "ML", likelihood = "wishart",
  se = "standard", information = "expected", store.vcov = TRUE,
  return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL)
md <- cluster_metric(cfg, marker = "item1", method = "md")
profiled <- cluster_metric(cfg, marker = "item1", method = "profile")
} # }
```
