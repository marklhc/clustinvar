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
  configural_diagnostics = NULL,
  metric_rmsea_swain = FALSE,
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

  Observed indicator used to normalize the loading pattern.

- method:

  `"md"` or `"profile"`.

- clusters:

  Optional cluster IDs to select and re-estimate the pattern.

- max_steps:

  Maximum scoring updates for the nominal profile. Zero is allowed.
  Verified MLM inference may separately polish its robust endpoint.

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

- metric_rmsea_swain:

  Logical. Request the experimental Swain-adjusted absolute robust
  metric RMSEA for a verified MLM Wishart profile. Default `FALSE`. This
  is independent of any configural Swain correction.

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

An object of class `cluster_metric`. `common` holds MD and final ratios
and model-based uncertainty; `md` holds Q, degrees of freedom, tail
probabilities, covariance, and descriptive cluster contributions. If MD
is unavailable in a profile, `md$status` is `"unavailable"`, `md$note`
explains why, and no MD test is reported. `profile` holds optimization
status and an `attempts` log (starting patterns, termination, accepted
updates, and final discrepancies). `profile$likelihood_ratio` holds the
unscaled LR under `"require"`. With MLM its tail areas are
`nominal_p_value` and `nominal_log_p_value`. With MLM,
`profile$likelihood_ratio_scaled` separately reports `status = "ok"`,
`method`, `statistic`, `df`, `p_value`, `log_p_value`, `scaling_factor`,
`joint_configural_chisq`, `joint_metric_chisq`, `configural_trace`,
`metric_trace`, and `endpoint` provenance (weights, ratios, and
convergence diagnostics), or `status = "unavailable"` with a `reason`.
The joint discrepancies are computed without a multigroup refit and can
differ from the corresponding nominal profile discrepancies. For MLM
profiles, `profile$fit_indices` contains `status = "ok"` with
`rmsea_robust` (absolute metric fit) and, when available, a top-level
`rmsea_diff_robust` (metric versus configural). The `vs_configural`
entry always reports that comparison, with `status = "ok"` and
`rmsea_diff_robust`, or `status = "unavailable"` and a `reason`; a
failed comparison does not suppress absolute indices from a verified
target. An unavailable target gives `status = "unavailable"` with a
`reason`, and `vs_configural` carries the same diagnostic. Zero after
truncation is an estimate, not an unavailable result. With
`metric_rmsea_swain = TRUE`, `profile$fit_indices$swain` reports
`status = "ok"`, `rmsea_robust`, `correction_factor`, `df_local`, and
`effective_n` or `status = "unavailable"` and a `reason`, without
affecting the unadjusted estimates. Requested CFI results are in
`profile$fit_indices$cfi` and, for the experimental estimate,
`profile$fit_indices$cfi_swain`. Each reports `status = "ok"`,
`cfi_robust`, `weak_baseline`, the unclipped target and baseline
excesses, the clipped denominator, and target/baseline discrepancies,
degrees of freedom and traces, with baseline provenance. The Swain entry
also reports `correction_factor`, `df_local` and `effective_n`.
Unavailable CFI entries instead give `status = "unavailable"` and a
`reason`; a baseline failure does not affect RMSEA or tests. With
`profile_e20 = TRUE`, `profile$fit_indices$e20$rmsea_robust` and, if
`cfi_robust = TRUE`, `profile$fit_indices$e20$cfi_robust` give the
absolute e20 values when available. The `e20$rmsea` and (if requested)
`e20$cfi` entries record `status = "ok"` with the value and joint target
provenance, or `status = "unavailable"` with a `reason`.
`e20$cfi$baseline` separately records baseline availability and, on
success, the raw independence discrepancy, trace, and df. `fit_indices`
is absent for `method = "md"` and for ordinary ML without an optional
fit-index request. Under `"allow"`, only the unscaled
`profile$likelihood_ratio_unrestricted` test is populated on success; it
records affected clusters by endpoint, the nonpositive variance
estimates, and nominal chi-square sensitivity tail areas, not a regular
test. Negative LR differences within a small machine-precision tolerance
scaled by the underlying sample size are treated as zero; a more
negative difference gives a `likelihood_ratio_note` instead of a test.
`trace` records accepted states; `diagnostics` contains loading
summaries, final cluster diagnostics, and rejected trial reasons.
Optional `lavaan_fits` contains conditional fits. With
`configural_diagnostics = "yuan2005"`, `diagnostics$configural_yuan2005`
is the selected Yuan 2005 configural table; `"yuan"` or `"yuan2015"`
instead returns `diagnostics$configural_yuan2015` with the Yuan 2015
columns. Both tables have stored records and adjusted p-values
preserved, but without the retained configural lavaan fits. Profile
statuses include `finite_step`, `score_converged`, `maximum_steps`,
`objective_stalled`, `line_search_failed`, `nuisance_not_converged`,
`initial_inadmissible`, `initial_profile_failed`, and `no_usable_start`.

Underlying uncorrected discrepancies are used even when `x` contains
Swain columns. Poor configural fit makes the metric comparison a
conditional diagnostic. Cluster contributions are not independent local
tests.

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

With `profile_e20 = TRUE`, the metric correction uses a covariance
residual spectrum with the common loading ratios held fixed at the
certified n-weighted endpoint. The same-cohort configural correction is
computed independently of `small_sample_correction`.
`profile$fit_indices$e20` contains the absolute sum of corrected
conditional statistics, the joint and summed conditional degrees of
freedom, a `per_cluster` table (including df, factors, and extrapolation
notes), and the corresponding `reference` summary.
`profile$e20_comparisons$vs_configural` reports both sums, their signed
difference (`statistic`), joint profile difference `df`, and a nominal
chi-square upper tail (`nominal_p_value`, `NA` if the difference is
negative). This difference is a sensitivity diagnostic, not an LR test;
the joint SB, LR, MD, and
[`anova()`](https://rdrr.io/r/stats/anova.html) results are unchanged.
Any unavailable correction makes the comparison unavailable. `issues`
identifies cluster-specific failures at their source endpoint; a blocked
joint computation is reported separately in `reason`. Both endpoints use
the same retained cases and clusters. If a retained fit disagrees with
the available configural sample sizes or base test statistics, e20 is
unavailable. To use fewer clusters, specify `clusters` and refit the
comparison rather than dropping any contributions.

Absolute e20 RMSEA and CFI are descriptive sensitivity indices. Each
corrected conditional chi-square statistic is multiplied by its original
conditional SB scaling factor to return it to the raw Wishart scale. The
sum is reduced by the unchanged joint MLM target trace. RMSEA uses the
joint target df and the sum of retained cluster sizes minus one per
cluster. CFI compares the target excess to the unchanged, same-case
independence baseline excess with the usual nonnegative clipping and
weak-baseline rule. A baseline failure affects only CFI; a missing
target correction makes both e20 indices unavailable without changing
the cohort. An unavailable comparison reference does not suppress the
absolute indices. No e20 RMSEA difference, confidence intervals, or
tests are added.

Both methods require converged configural fits with stored lavaan
objects. Profiles require continuous ordinary ML or MLM with Wishart
likelihood, listwise observations, and the standard test. They require
finite discrepancies and positive-definite implied observed covariances
under either policy. Both policies reject forced configural convergence
and verify a near-zero configural optimizer gradient, even when the MD
covariance is unavailable. Conditional nuisance stationarity and
profile-score convergence are also required. No variance bounds are
added. Under `"allow"`, a failed lavaan post-check must be attributable
to a negative variance. The residual and latent covariance matrices must
be positive semidefinite after replacing only their negative diagonal
entries with zero for this diagnostic; the fitted estimates are
unchanged. Use the same explicit `clusters` for side-by-side policy
comparisons; neither policy silently drops clusters or replaces the
configural denominator.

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

With MLM, available MD covariance is robust but the profile optimizer
and profile uncertainty remain model-based. The unscaled LR has only
nominal chi-square tail areas. Its estimates, nominal LR, and returned
conditional fits use the Wishart `n_j - 1` objective weights. The
separate joint Satorra-Bentler (2001) difference test does not fit a
multigroup model. For this test, the metric endpoint is verified or
further optimized by distributed profiling with `n_j` objective weights,
matching lavaan's multigroup optimizer. Its reported Wishart discrepancy
still uses `n_j - 1`. Each cluster's covariance nuisance directions are
projected out before combining the loading information and robust moment
contributions; the test is not a combination of individually scaled
chi-squares. It uses default structured expected information and
verifies empirical Gamma from the exact retained complete cases. Custom
`nacov` is not supported. The robust comparison is withheld for
unrestricted profiles, unverifiable inputs or endpoints, or invalid
scaling. It is also withheld when lavaan's zero-statistic override for a
positive-df configural model would discard a nonzero endpoint trace.
Relaxing `control` does not relax the robust inference checks. None of
these requirements invalidate an otherwise available profile estimate or
nominal LR.

The same distributed endpoints and traces provide point estimates of
absolute robust metric RMSEA and robust RMSEA-D for adding the loading
constraints. For absolute fit, the estimate is
`sqrt(J * max(T - trace, 0) / ((N - J) * df))`, where `T` is the joint
unscaled metric discrepancy, `trace` is its robust trace of `U Gamma`,
and `df` is its model degrees of freedom. For RMSEA-D, use the metric
minus configural differences in `T`, `trace`, and `df`; do not subtract
endpoint RMSEAs. `N` counts the exact complete cases across the `J`
selected clusters. The Wishart normalization `N - J` agrees with
lavaan's absolute robust RMSEA under Wishart likelihood, but differs
from the `N` used for the RMSEA-D column in
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html).
These trace-corrected estimates are not RMSEAs obtained by treating a
scaled statistic as an ordinary chi-square. They have no intervals and
do not change any test or p-value.

With `metric_rmsea_swain = TRUE`, an additional experimental point
estimate applies the single-group Swain factor with `p` indicators,
possibly fractional local degrees of freedom `df / J`, and harmonic
effective sample size `1 / mean(1 / (n_j - 1))` across the exact
complete-case group sizes `n_j`. It multiplies only the raw joint metric
discrepancy `T` before subtracting the unchanged robust trace. This
requires a verified MLM Wishart metric profile with no mean structure or
with independently unrestricted observed means at fixed covariance in
every group. It does not adjust robust RMSEA-D, confidence intervals,
tests, or p-values. Limited covariance-only simulations of
four-indicator models with 3 or 30 groups motivated this heuristic; they
do not establish general bias reduction or reliable thresholds. The
correction can produce additional zero estimates even when population
misfit is nonzero.

Robust CFI compares the verified target endpoint with a same-case
independence baseline. The baseline allows variances and, when modeled,
means to vary freely by cluster. Its joint discrepancy is the sum of
`(n_j - 1) * -log(det(cor(S_j)))`, with `S_j` the Wishart sample
covariance, and its degrees of freedom are `J * p * (p - 1) / 2`. The
baseline trace sums the verified empirical Gamma diagonal entries for
off-diagonal covariance moments, divided by the corresponding sample
variance products. No additional fits are needed.

Write `e` and `e0` for discrepancy minus robust trace at the target and
baseline. Robust CFI is `1 - max(e, 0) / max(e, e0, 0)`, with a value of
one when both clipped quantities are zero. A nonpositive baseline excess
is flagged as weak: the clipped CFI then cannot distinguish degrees of
relative fit. The package always uses the verified traces; lavaan
instead subtracts ordinary degrees of freedom at both endpoints if
either scaling factor is exactly one. The experimental Swain CFI
multiplies only the target discrepancy by the same factor used for
experimental absolute metric RMSEA, with the same eligibility rules.
Both traces and the entire independence baseline are unchanged. Neither
CFI changes any estimate or test.

## Examples

``` r
if (FALSE) { # \dontrun{
cfg <- cluster_fit(dat, cluster = "country", model = model,
  constraint = "none", estimator = "ML", likelihood = "wishart",
  se = "standard", information = "expected", store.vcov = TRUE,
  return_lavaan = TRUE, swain_correction = FALSE, adjust = NULL)
md <- cluster_metric(cfg, marker = "item1", method = "md")
profiled <- cluster_metric(cfg, marker = "item1", method = "profile")
cfg_mlm <- cluster_fit(dat, cluster = "country", model = model,
  constraint = "none", estimator = "MLM", likelihood = "wishart",
  return_lavaan = TRUE)
e20 <- cluster_metric(cfg_mlm, marker = "item1", profile_e20 = TRUE,
  cfi_robust = TRUE)$profile$fit_indices$e20
e20[c("rmsea_robust", "cfi_robust")]
} # }
```
