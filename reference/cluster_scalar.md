# Estimate common loading ratios and intercept contrasts across clusters

Estimates scalar invariance for independent single-factor configural
fits. The minimum-distance (MD) method pools the full covariance of
loading-ratio and intercept-contrast estimates. The profile method
starts from that MD estimate and refines it using separate conditional
cluster fits. For loadings only, see
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md);
for a single entry point covering the configural, metric, and scalar
stages, see
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md).

## Usage

``` r
cluster_scalar(
  x,
  marker,
  method = c("profile", "md"),
  clusters = NULL,
  max_steps = 10L,
  control = list(),
  return_lavaan = FALSE,
  configural_diagnostics = NULL
)
```

## Arguments

- x:

  A configural
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  result with stored lavaan fits.

- marker:

  Observed indicator used to normalize loadings and intercepts.

- method:

  `"md"` or `"profile"`.

- clusters:

  Optional cluster IDs to select and re-estimate the pattern.

- max_steps:

  Maximum profile scoring updates. Zero is allowed.

- control:

  Named profile-control list; see
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md).

- return_lavaan:

  Retain final conditional lavaan fits (profile only).

- configural_diagnostics:

  `NULL` (default) or `"yuan"`. To report stored Yuan diagnostics for
  the selected clusters, supply configural input from
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  or the `$configural` component of
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  with `small_sample_correction = "yuan"` and `return_lavaan = TRUE`.
  The selected rows must have stored Yuan columns and records from
  ordinary ML, not scaled tests. This does not compute a correction,
  readjust p-values, or change MD or profile inference.

## Value

An object of class `cluster_scalar`. `common` contains MD and final
estimates and model-based uncertainty; `md` contains Q, degrees of
freedom, tail probabilities, covariance, and descriptive contributions.
`profile` contains optimization diagnostics and (at score convergence) a
configural-versus-scalar likelihood-ratio test. Negative LR differences
within a small machine-precision tolerance scaled by the underlying
sample size are treated as zero; a more negative difference gives a
`likelihood_ratio_note` instead of a test. The profile's
`likelihood_ratio` entry is `NULL` when the test is unavailable. `trace`
records accepted states. Optional `lavaan_fits` contains conditional
fits. With `configural_diagnostics = "yuan"`,
`diagnostics$configural_yuan` is the selected `cluster_fit` table, with
stored Yuan records and adjusted p-values preserved, but without the
retained configural lavaan fits. Profile statuses include `finite_step`,
`score_converged`, `maximum_steps`, `objective_stalled`,
`line_search_failed`, `nuisance_not_converged`, `initial_inadmissible`,
and `initial_profile_failed`.

## Details

The common coordinates are the loading ratios `lambda_i/lambda_marker`
and intercept contrasts `nu_i - (lambda_i/lambda_marker) * nu_marker`
for each non-marker indicator. This uses marker-loading-one,
marker-intercept-zero identification; cluster-specific factor means
remain free. MD uses the full delta-method covariance of all
coordinates. The profile method independently refits each cluster at
common loadings and intercepts and refines the coordinates by damped
expected-information scoring. A likelihood-ratio test against configural
fits is reported only after score convergence. Profiling verifies a
near-zero gradient and the full Wishart discrepancy (covariance and
means) at each configural endpoint, and rejects forced convergence.

Requires converged, admissible configural fits with stored covariance
matrices. The `"profile"` method requires ordinary ML Wishart fits with
expected-information standard errors. The `"md"` method additionally
supports the continuous-data robust ML aliases `"MLM"`, `"MLR"`,
`"MLMV"`, and `"MLMVS"`, using the full joint loading/intercept
delta-method covariance including the loading-intercept cross-blocks.
The resulting Q statistic is an asymptotic Wald/minimum-distance
equality test against the configural model, not scalar versus metric and
not a scaled likelihood-ratio test; no configural scaling factor, shift,
Swain correction, or multiple-testing adjustment is applied to Q. A mean
structure with freely estimated observed intercepts and factor means
fixed to zero is required. Sampling weights, bounds, EFA, additional
equality restrictions, and unsupported model structures are rejected.
The procedure estimates a cluster-common scalar pattern; it does not
impose equal latent means or variances. Regular local identification,
interior parameters, independent clusters, and common observed
units/origins are assumed; `std.ov = TRUE` is rejected. Robust fits
require effective ML, continuous outcomes, and unweighted single-group
single-level structure. MD accepts listwise fits or retained MLR fits
with normal-likelihood FIML and observed-Hessian, first-order HC0
Huber–White covariance. See
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
for the FIML fit settings and assumptions. Do not mix listwise and FIML
fits. Complete-case and cluster selection can change the inferential
target; `post.check` is not proof of regularity. See
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
for these assumptions in detail.

## Examples

``` r
if (FALSE) { # \dontrun{
cfg <- cluster_fit(dat, cluster = "country", model = model,
  constraint = "none", estimator = "ML", likelihood = "wishart",
  meanstructure = TRUE, se = "standard", information = "expected",
  store.vcov = TRUE, return_lavaan = TRUE,
  swain_correction = FALSE, adjust = NULL)
scalar <- cluster_scalar(cfg, marker = "item1")
} # }
```
