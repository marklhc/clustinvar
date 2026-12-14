# Estimate common loading ratios across independent cluster fits

Estimates a common single-factor loading pattern from independent
configural fits. The minimum-distance method pools loading ratios and
their complete delta-method covariance matrices. The profile method
starts at that MD estimate when available and refines it using separate
conditional cluster fits. For a single entry point covering the
configural, metric, and scalar stages, see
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
  return_lavaan = FALSE,
  admissibility = c("require", "allow"),
  configural_diagnostics = NULL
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
  `armijo` (1e-4). For metric profiles only, `retry_markers` is an
  ordered character vector of alternative indicator names (empty by
  default). Each retry uses that marker's MD pattern but refits in the
  requested marker's coordinates. Under `admissibility = "allow"`, a
  variance-only configural failure can supply a covariance-free median
  start for the sensitivity profile; MD inference remains unavailable.

- return_lavaan:

  Retain final conditional lavaan fits (profile method only).

- admissibility:

  Profile-only policy. `"require"` (default) requires admissible
  interior configural and conditional fits. `"allow"` permits
  nonpositive variances for an unrestricted sensitivity analysis, but
  does not bypass unrelated row or lavaan post-check failures.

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

An object of class `cluster_metric`. `common` holds MD and final ratios
and model-based uncertainty; `md` holds Q, degrees of freedom, tail
probabilities, covariance, and descriptive cluster contributions. If MD
is unavailable in a profile, `md$status` is `"unavailable"`, `md$note`
explains why, and no MD test is reported. `profile` holds optimization
status and an `attempts` log (starting patterns, termination, accepted
updates, and final discrepancies). `profile$likelihood_ratio` holds the
regular LR under `"require"`. Under `"allow"`, only
`profile$likelihood_ratio_unrestricted` is populated on success; it
records affected clusters by endpoint, the nonpositive variance
estimates, and nominal chi-square sensitivity tail areas, not a regular
test. Negative LR differences within a small machine-precision tolerance
scaled by the underlying sample size are treated as zero; a more
negative difference gives a `likelihood_ratio_note` instead of a test.
`trace` records accepted states; `diagnostics` contains loading
summaries, final cluster diagnostics, and rejected trial reasons.
Optional `lavaan_fits` contains conditional fits. With
`configural_diagnostics = "yuan"`, `diagnostics$configural_yuan` is the
selected `cluster_fit` table, with stored Yuan records and adjusted
p-values preserved, but without the retained configural lavaan fits.
Profile statuses include `finite_step`, `score_converged`,
`maximum_steps`, `objective_stalled`, `line_search_failed`,
`nuisance_not_converged`, `initial_inadmissible`,
`initial_profile_failed`, and `no_usable_start`.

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

Both methods require converged configural fits with stored lavaan
objects. Profiles require ordinary continuous ML/Wishart with the
standard test, finite discrepancies, and positive-definite implied
observed covariances under either policy. Both policies reject forced
configural convergence and verify a near-zero configural optimizer
gradient, even when the MD covariance is unavailable. Conditional
nuisance stationarity and profile-score convergence are also required.
No variance bounds are added. Under `"allow"`, a failed lavaan
post-check must be attributable to a negative variance. The residual and
latent covariance matrices must be positive semidefinite after replacing
only their negative diagonal entries with zero for this diagnostic; the
fitted estimates are unchanged. Use the same explicit `clusters` for
side-by-side policy comparisons; neither policy silently drops clusters
or replaces the configural denominator.

MD requires admissible configural fits with usable parameter covariance
(ordinary ML/Wishart with expected-information standard errors). If MD
is unavailable in a profile, the initial pattern is the componentwise
median of usable requested-marker configural ratios, which does not
change the fitting cohort. Alternative starts use the alternate marker's
MD pattern when available. Under `admissibility = "allow"`, a
variance-only configural failure withholds the MD covariance but permits
a covariance-free median start for the sensitivity profile; MD inference
remains unavailable. Alternative starts are otherwise skipped if no
start is available or if their requested-marker loading is numerically
zero. Retries stop at the first reportable LR, not the smallest
statistic or p-value. They do not change the requested-marker MD result.
The `"md"` method also supports the continuous-data robust ML aliases
`"MLM"`, `"MLR"`, `"MLMV"`, and `"MLMVS"`, using the complete
delta-method covariance built from lavaan's robust parameter covariance.
The resulting Q statistic remains an asymptotic Wald/minimum-distance
equality test; it is not a scaled likelihood-ratio test, and no
configural scaling factor, shift, Swain correction, or multiple-testing
adjustment is applied to Q. Sampling weights, EFA, extra identification
restrictions, and explicit or option-based parameter bounds are not
supported; bounded models are rejected because conditional refits must
preserve model space. All observed variables must be indicators of the
single factor; covariances between the factor and observed variables are
not supported. Regular local identification, interior parameters,
independent clusters, and common observed units/origins are assumed;
`std.ov = TRUE` is rejected. Listwise handling targets complete cases.
Missingness and cluster selection, especially selection by fit, may
alter the target and reference probabilities. Robust fits must be
effective ML, continuous, unweighted, single-group and single-level. A
successful `post.check` does not establish regularity. See
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
for the inference assumptions and support boundary. For ordinary ML use
`constraint = "none"`, `se = "standard"`, `information = "expected"`,
`store.vcov = TRUE`, and `return_lavaan = TRUE` when creating the input.
For robust MD retain the estimator-specific robust standard errors and
information settings (for example, `se = "robust.huber.white"` and
`information = "observed"` for `"MLR"`, or `se = "robust.sem"` and
`information = "expected"` for `"MLM"`) together with
`store.vcov = TRUE` and `return_lavaan = TRUE`. This method is distinct
from `cluster_fit(..., constraint = "loadings")`, which fixes loadings
to a previously fitted multilevel reference.

Robust MD ordinarily uses listwise handling. It also accepts retained
continuous-indicator MLR fits using normal-likelihood FIML
(`missing = "ml"` or `"fiml"`), with observed-Hessian, first-order HC0
Huber–White covariance. For example, fit with
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
using `constraint = "none"`, `estimator = "MLR"`,
`likelihood = "normal"`, `missing = "fiml"`, `meanstructure = TRUE`,
`se = "robust.huber.white"`, `information = "observed"`,
`store.vcov = TRUE`, `return_lavaan = TRUE`, and
`swain_correction = FALSE`. Do not mix FIML and listwise fits among the
selected clusters. Other FIML estimators, missing-data modes, and the
separate `test = "fiml.sb"` are not supported. FIML inference assumes
ignorable missingness (MCAR or MAR under the modeled likelihood); robust
covariance does not correct bias from a misspecified likelihood or MNAR.
Only profile fitting uses retained sample moments.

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
