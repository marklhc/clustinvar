# Estimate common loading ratios and intercept contrasts across clusters

Estimates scalar invariance for independent single-factor configural
fits. The minimum-distance (MD) method pools the full covariance of
loading-ratio and intercept-contrast estimates. The profile method
starts from that MD estimate when available and refines it using
separate conditional cluster fits. For loadings only, see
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
  configural_diagnostics = NULL,
  scalar_rmsea_swain = FALSE,
  cfi_robust = FALSE,
  cfi_robust_swain = FALSE,
  profile_e20 = FALSE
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

  Maximum scoring updates for the nominal profile. Zero is allowed.
  Verified MLM inference may separately polish the robust endpoints.

- control:

  Named profile-control list; see
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md).

- return_lavaan:

  Retain final conditional lavaan fits (profile only).

- configural_diagnostics:

  `NULL` (default), `"yuan"` or `"yuan2015"` for Yuan, Tian, and
  Yanagihara (2015), or `"yuan2005"` for legacy Yuan 2005 diagnostics.
  These selectors include the corresponding stored diagnostics for the
  selected clusters. Supply results from
  [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
  or `$configural` from
  [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
  with the matching `small_sample_correction` and
  `return_lavaan = TRUE`. The diagnostics preserve stored p-values and
  do not affect inference.

- scalar_rmsea_swain:

  Logical. Request a separate experimental Swain sensitivity estimate
  for absolute robust scalar RMSEA in a verified MLM Wishart profile.
  Default `FALSE`, independent of configural or metric Swain settings.

- cfi_robust:

  Logical. Request absolute robust CFI for a verified MLM Wishart metric
  or scalar profile. Also request absolute e20 robust CFI when
  `profile_e20 = TRUE`. Default `FALSE`.

- cfi_robust_swain:

  Logical. Request both ordinary robust CFI and a separate experimental
  Swain sensitivity estimate. Default `FALSE`. Independent of the
  configural and absolute RMSEA Swain switches.

- profile_e20:

  Logical. Request experimental Yuan, Yang, and Jiang (2017) e20 profile
  diagnostics. Default `FALSE`. Requires a metric or scalar profile;
  available for verified continuous, unweighted, listwise MLM Wishart
  fits with retained configural cases and score-converged, interior
  endpoints. Conditional lavaan fits need not be returned.

## Value

An object of class `cluster_scalar`. `common` contains MD and final
estimates and model-based uncertainty; `md` contains Q, degrees of
freedom, tail probabilities, covariance, and descriptive contributions,
or `status = "unavailable"` and a `note` when an MLM profile uses the
covariance-free start. `common$source` describes the start. `profile`
contains optimization diagnostics and (at score convergence) a
configural-versus-scalar likelihood-ratio test. Negative LR differences
within a small machine-precision tolerance scaled by the underlying
sample size are treated as zero; a more negative difference gives a
`likelihood_ratio_note` instead of a test. The profile's
`likelihood_ratio` entry is `NULL` when the test is unavailable. With
MLM, its tail areas are `nominal_p_value` and `nominal_log_p_value`. For
MLM, `profile$likelihood_ratio_scaled` compares scalar against
configural, and `profile$likelihood_ratio_scaled_vs_metric` compares
scalar against metric. Each names the `reference` and `target` and
reports `status = "ok"` with `method`, `statistic`, `df`, `p_value`,
`log_p_value`, `scaling_factor`, `joint_reference_chisq`, and
`joint_scalar_chisq`, `reference_trace`, and `scalar_trace`, or
`status = "unavailable"` with a `reason`. `profile$robust_endpoints`
records the successful scalar and metric endpoints' coordinates,
objective weights, and convergence diagnostics. `profile$fit_indices`
contains its own `status` and the absolute scalar `rmsea_robust` when
available. Its `vs_configural` and `vs_metric` entries each give a
`status` with `rmsea_diff_robust` or a `reason`. A failed reference
endpoint or comparison does not suppress the absolute fit or the other
comparison. If requested, `profile$fit_indices$swain` reports
`status = "ok"`, `rmsea_robust`, `correction_factor`, `df_local`, and
`effective_n`, or `status = "unavailable"` with a `reason`. The
experimental estimate only requires the verified scalar endpoint, not a
valid difference test. Requested `fit_indices$cfi` and
`fit_indices$cfi_swain` entries use the same value and diagnostic fields
as the metric profile. An unavailable baseline affects only CFI. With
`profile_e20 = TRUE`, `profile$fit_indices$e20$rmsea_robust` and
optionally `$cfi_robust` hold the corresponding descriptive indices when
available. The `e20$rmsea` and optional `e20$cfi` entries give
availability and provenance as in
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md).
`trace` records accepted states. Optional `lavaan_fits` contains
conditional fits. With `configural_diagnostics = "yuan2005"`,
`diagnostics$configural_yuan2005` is the selected Yuan 2005 configural
table; `"yuan"` or `"yuan2015"` instead returns
`diagnostics$configural_yuan2015` with the Yuan 2015 columns. Both
tables have stored records and adjusted p-values preserved, but without
the retained configural lavaan fits. Profile statuses include
`finite_step`, `score_converged`, `maximum_steps`, `objective_stalled`,
`line_search_failed`, `nuisance_not_converged`, `initial_inadmissible`,
and `initial_profile_failed`.

## Details

With `profile_e20 = TRUE`, scalar e20 uses the full mean–covariance
residual spectrum, including its cross-covariances, with common ratios
and contrasts held fixed. This is an experimental extension to mean
restrictions. The package fits the metric reference internally on the
same cohort and takes the difference of the corrected sums at the
certified n-weighted scalar and metric endpoints. See
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
for the structure of `profile$fit_indices$e20`, the strict cohort rule,
and the nominal tail. The comparison is stored in
`profile$e20_comparisons$vs_metric`; it is not an LR test and does not
change standard inference. Absolute e20 RMSEA and, if
`cfi_robust = TRUE`, absolute e20 CFI use the joint scalar trace and df
and the uncorrected same-case independence baseline for CFI. Like the
scalar e20 endpoint itself, these descriptive indices extrapolate to
mean restrictions.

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
means) at each configural endpoint, and rejects forced convergence. For
a marker with a large common offset, the solver changes its internal
coordinates to avoid numerical ill-conditioning. Estimates, uncertainty,
and retained fits still use the original observed origin.

Requires converged, admissible configural fits. The `"profile"` method
requires ordinary ML or MLM Wishart fits with listwise handling. MD
requires a usable parameter covariance in every selected cluster. When
this requirement fails for an MLM profile, the starting coordinates are
componentwise medians of the available configural loading ratios and
intercept contrasts. The full selected cohort is still fitted; no MD
test or MD uncertainty is reported. This includes cohorts that differ
only in retained SE settings with otherwise compatible MLM tests.
Ordinary ML profiles still require MD. The `"md"` method additionally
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

With MLM, the distributed optimizer still uses the ML Wishart
discrepancy, and its profile uncertainty remains model-based. The
nominal profile uses `n_j - 1` objective weights and its unscaled LR has
only nominal tails. For joint Satorra-Bentler (2001) inference, the
scalar endpoint and a separate internal metric endpoint are found by
distributed profiling with the `n_j` objective weights used by lavaan's
multigroup optimizer. Their reported Wishart discrepancies still use
`n_j - 1` weights. No multigroup refit or separate user metric profile
is required. The scalar trace projects out cluster-specific nuisance
directions before combining the information for the shared ratios and
contrasts. It uses default structured expected information and the full
verified empirical Gamma of the exact retained complete cases, including
the cross-covariance of the observed means and covariances. Custom
`nacov` is unsupported. Relaxing `control` does not relax the robust
endpoint checks. A comparison can be unavailable even when the scalar
endpoint and its absolute index are valid, including when a positive-df
reference model triggers lavaan's zero-statistic scaling override.

Robust absolute RMSEA subtracts the scalar trace of `U Gamma` from the
unscaled scalar discrepancy. Robust RMSEA-D subtracts the difference of
the joint traces from the unscaled discrepancy difference for the named
reference model; it is not a difference of endpoint RMSEAs. Truncate the
resulting excess at zero, multiply by the number of groups `J`, divide
by `(N - J) * df`, and take the square root. `N` counts the exact
complete cases, and `df` is the endpoint or difference degrees of
freedom, respectively. The Wishart RMSEA-D denominator differs from the
`N` used in
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html).
No intervals are computed.

With `scalar_rmsea_swain = TRUE`, the experimental estimate multiplies
only the unscaled joint scalar discrepancy by the Swain factor before
subtracting the unchanged scalar robust trace. The factor uses the
indicator count, joint scalar degrees of freedom divided by `J`
(including the mean restrictions), and the harmonic mean of `n_j - 1`
for the retained complete-case group sizes `n_j`. The absolute RMSEA
denominator remains `(N - J) * df` using the full scalar endpoint `df`.
This extrapolates the covariance-only Swain algebra to a joint
mean-covariance test. It has no scalar simulation validation; the metric
pilots do not establish better bias or calibration for scalar models. It
does not change the unadjusted RMSEA, either RMSEA-D, any test, or any
p-value.

Robust CFI uses the absolute scalar endpoint and the same analytic
independence baseline as the metric profile on the same cases (see
[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)).
It does not require either nested comparison to succeed. Experimental
Swain CFI changes only the scalar target discrepancy, using the same
factor and eligibility as experimental absolute scalar RMSEA, with the
same unvalidated extrapolation to mean restrictions. Both traces and the
independence baseline are unchanged.

## Examples

``` r
if (FALSE) { # \dontrun{
cfg <- cluster_fit(dat, cluster = "country", model = model,
  constraint = "none", estimator = "ML", likelihood = "wishart",
  meanstructure = TRUE, se = "standard", information = "expected",
  store.vcov = TRUE, return_lavaan = TRUE,
  swain_correction = FALSE, adjust = NULL)
scalar <- cluster_scalar(cfg, marker = "item1")
cfg_mlm <- cluster_fit(dat, cluster = "country", model = model,
  constraint = "none", estimator = "MLM", likelihood = "wishart",
  meanstructure = TRUE, return_lavaan = TRUE)
e20 <- cluster_scalar(cfg_mlm, marker = "item1", profile_e20 = TRUE,
  cfi_robust = TRUE)$profile$fit_indices$e20
e20[c("rmsea_robust", "cfi_robust")]
} # }
```
