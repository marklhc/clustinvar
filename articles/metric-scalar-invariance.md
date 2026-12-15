# Metric and Scalar Invariance Across Countries

## The independent-cluster workflow

`clustinvar` has two workflows. The [main
vignette](https://marklhc.github.io/clustinvar/articles/clustinvar.md)
starts from a fitted multilevel reference model and evaluates it within
each cluster. This vignette uses the other one: each cluster is fitted
**separately**, and the invariance conclusions come from comparing those
independent fits.

This example uses unweighted, complete-case sample moments of five
political trust items from 28 countries in the European Social Survey
(ESS) Round 4 (edition 4.5). The model follows Ruelens, Meuleman, and
Nicaise (2018); see
[`?ess4_trust_moments`](https://marklhc.github.io/clustinvar/reference/ess4_trust_moments.md)
for sample and source details. This is an illustration, not a
survey-weighted analysis.

## Step 1: Fit each country’s configural model

Configural invariance means the same factor structure in every country —
one trust factor, the same five items — with factor loadings free to
differ. Each country supplies an unbiased covariance matrix, item means,
and sample size.
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
accepts these in the same form as lavaan’s `sample.cov`, `sample.mean`,
and `sample.nobs` arguments; `model` is still required. You need at
least two countries, and moment input for scalar models must include
means. Retain the configural fits (`return_lavaan = TRUE`) for later
metric or scalar tests.

``` r

library(clustinvar)
library(lavaan)

model <- '
  trust =~ trstprl + trstlgl + trstplc + trstplt + trstprt
  trstlgl ~~ trstplc
  trstplt ~~ trstprt
'
configural_fit <- cluster_invariance(
  model = model,
  sample.cov = lapply(ess4_trust_moments, `[[`, "covariance"),
  sample.mean = lapply(ess4_trust_moments, `[[`, "mean"),
  sample.nobs = vapply(ess4_trust_moments, `[[`, numeric(1), "n"),
  sample.cov.rescale = FALSE, return_lavaan = TRUE,
  swain_correction = FALSE, adjust = NULL
)
configural <- configural_fit$configural
table(admissible = configural$admissible)
#> admissible
#> TRUE 
#>   28
summary(configural$chisq)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   0.461  10.538  14.845  18.612  22.519  78.761
```

How to read this: `admissible = TRUE` means the country’s fit produced a
valid solution (converged, no Heywood cases or negative variances).
Admissibility is about successful estimation, not about fit quality.
Inadmissible fits can still return numerical statistics; inspect their
diagnostics rather than treating those values as valid inference.
`summary(configural$chisq)` shows how the per-country chi-square values
vary. Examine country fit before interpreting invariance tests: poor
configural fit in several countries limits what the invariance tests can
say.

## Step 2: Metric and scalar invariance

Metric invariance adds equality of factor loadings across countries:
each item’s slope on the factor is the same everywhere. Scalar
invariance adds equality of item intercepts, allowing comparison of
latent means under the model.

Two things to keep in mind:

- The built-in profile likelihood-ratio tests use the **configural**
  model as the baseline. The scalar profile test therefore assesses
  loading and intercept equality jointly.
- The tests are likelihood-ratio comparisons, reported only after the
  profile reaches `"score_converged"`, the configural and conditional
  endpoints pass their checks, and the discrepancy difference is valid.
  Metric profiles also require valid global expected information. If
  `profile$likelihood_ratio` is `NULL`, read
  `profile$likelihood_ratio_note` before tabulating a test.

Both models use `trstprl` (trust in parliament) to set the factor scale,
and factor variances may differ across countries. Metric models estimate
country-specific item intercepts and fix factor means to zero; scalar
models instead allow country factor means to differ. Passing the stored
`configural` result, as below, avoids refitting it; calls based on raw
data or moment input refit the configural stage for the requested
`cluster.equal` level.

``` r

metric_fit <- cluster_invariance(configural, cluster.equal = "loadings",
  marker = "trstprl")
scalar_fit <- cluster_invariance(configural,
  cluster.equal = c("loadings", "intercepts"), marker = "trstprl",
  max_steps = 30)
metric <- metric_fit$result
scalar <- scalar_fit$result
# "score_converged": the optimizer found little room for further improvement.
# This does not tell us whether the model fits well.
c(metric = metric$profile$status, scalar = scalar$profile$status)
#>            metric            scalar 
#> "score_converged" "score_converged"

# Each loading is relative to trust in parliament (trstprl), fixed at 1.
# For example, trstlgl is the relative loading for trust in the legal system.
round(metric$common$final, 3)
#> trstlgl trstplc trstplt trstprt 
#>   0.829   0.649   0.852   0.796

# ratio_trstlgl is the legal-system loading relative to parliament.
# intercept_trstlgl is its shared intercept on the scale where the
# parliament item's intercept is fixed at 0.
round(scalar$common$final, 3)
#>     ratio_trstlgl     ratio_trstplc     ratio_trstplt     ratio_trstprt 
#>             0.887             0.741             0.854             0.810 
#> intercept_trstlgl intercept_trstplc intercept_trstplt intercept_trstprt 
#>             1.111             2.458            -0.190             0.032
```

Check `profile$likelihood_ratio` directly; if it is `NULL`, read
`profile$likelihood_ratio_note` for the reason. `common$final` holds the
shared parameter estimates (the common loadings for metric; common
loadings and intercept contrasts for scalar). Scalar `intercept_` values
are contrasts relative to the marker, whose intercept is set to zero.

To test whether equal intercepts worsen fit after imposing equal
loadings, pass the full fits to
[`anova()`](https://rdrr.io/r/stats/anova.html):

``` r

incremental <- stats::anova(metric_fit, scalar_fit)
incremental
#> Cluster invariance likelihood-ratio tests (ML Wishart)
#> 
#>         Df   Chisq Chisq diff Df diff Pr(>Chisq)    
#> metric 192  2092.3                                  
#> scalar 300 11398.0     9305.7     108  < 2.2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

`stats::anova(configural_fit, metric_fit, scalar_fit)` reports both
sequential comparisons: metric versus configural and scalar versus
metric. Use the same data and countries for all fits. The comparison
requires converged, admissible ML Wishart profiles.

If a metric profile stalls, `control = list(retry_markers = ...)` tries
alternative starts without changing the requested marker, the fitted
cohort, or the requested-marker MD test. If a variance-only configural
failure is diagnosed and you want a sensitivity analysis, call
`cluster_metric(..., admissibility = "allow")` directly, using the same
selected clusters for both policies. The unrestricted profile’s
`likelihood_ratio_unrestricted` is reported only when it passes its
checks, with nominal reference tails rather than as a regular LR.
Retrying does not restore missing MD inference.

## Compare with multigroup lavaan

As a check, we fit the same three models to the same country moments
with lavaan’s joint multigroup estimation, using Wishart likelihood and
no covariance rescaling. The joint fits are a comparison; they are not
used to estimate the `clustinvar` results.

``` r

covariances <- lapply(ess4_trust_moments, `[[`, "covariance")
means <- lapply(ess4_trust_moments, `[[`, "mean")
sizes <- vapply(ess4_trust_moments, `[[`, numeric(1), "n")

joint_fit <- function(equal = character()) cfa(
  model, sample.cov = covariances, sample.mean = means, sample.nobs = sizes,
  sample.cov.rescale = FALSE, likelihood = "wishart", meanstructure = TRUE,
  group.equal = equal
)
joint_configural <- joint_fit()
joint_metric <- joint_fit("loadings")
joint_scalar <- joint_fit(c("loadings", "intercepts"))

config_chisq <- unname(fitMeasures(joint_configural, "chisq"))
metric_chisq <- unname(fitMeasures(joint_metric, "chisq"))
scalar_chisq <- unname(fitMeasures(joint_scalar, "chisq"))
data.frame(
  comparison = c("Metric vs configural", "Scalar vs configural", "Scalar vs metric"),
  clustinvar = c(metric$profile$likelihood_ratio$statistic,
                 scalar$profile$likelihood_ratio$statistic,
                 incremental["scalar", "Chisq diff"]),
  lavaan = c(metric_chisq - config_chisq, scalar_chisq - config_chisq,
             scalar_chisq - metric_chisq),
  df = c(metric$profile$likelihood_ratio$df, scalar$profile$likelihood_ratio$df,
         incremental["scalar", "Df diff"])
)
#>             comparison clustinvar    lavaan  df
#> 1 Metric vs configural   1571.194  1571.194 108
#> 2 Scalar vs configural  10876.864 10876.864 216
#> 3     Scalar vs metric   9305.671  9305.671 108
```

Both models also offer `method = "md"` for the initial minimum-distance
estimate and its approximate equality test (`result$md`). These analyses
use ordinary ML for continuous complete data; poor configural fit limits
the interpretation of invariance, and numerical agreement does not
establish small-sample calibration.

## Robust estimators

When fitting from raw continuous data,
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
uses listwise deletion with the robust ML aliases (`"MLM"`, `"MLR"`,
`"MLMV"`, and `"MLMVS"`). These aliases do not apply to the moment-based
example above. The normal likelihood is the default. Swain is off by
default for these aliases; set `swain_correction = TRUE` to compare the
base and Swain-adjusted per-cluster diagnostics in `$configural`. As in
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md),
Swain requires a verified covariance-only test (any observed means must
be unrestricted at fixed covariance). It multiplies the reported
statistic using its own reference df, including the already shifted MLMV
statistic and the fractional MLMVS df. This is an unvalidated
sensitivity analysis, not a calibration of robust p-values. Reusing a
configural fit preserves its stored columns and adjustments.

With raw data,
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
returns a `configural_test`: an exploratory omnibus formed by summing
the independent per-cluster robust statistics and their reported degrees
of freedom, without Swain. It is not a joint multigroup test, and its
tails are approximations, not calibrated joint p-values: the MLM/SB and
MLR sums are mean-matched only (their chi-square tails may be
miscalibrated even asymptotically), and the MLMV scaled/shifted and
MLMVS fractional-df sums are first-two-moment approximations under the
supported lavaan convention. Ordinary ML fits return
`configural_test = NULL`; the exploratory omnibus is specific to robust
fits. Check `configural_test$status`: an unsupported or inadmissible
cluster makes the omnibus unavailable rather than being silently
dropped.

Metric and scalar robust models support `method = "md"`, which
propagates lavaan’s robust parameter covariance through the same
delta-method transformations. Among robust estimators,
`method = "profile"` supports only continuous listwise unweighted MLM
with Wishart likelihood. Its unscaled likelihood-ratio tail areas are
nominal. The separate Satorra–Bentler metric test and robust RMSEA
diagnostics use the exact retained complete cases and a distributed
trace calculation, without fitting a multigroup model. The robust
endpoint uses cluster size as its objective weight to match lavaan, but
the reported discrepancy uses cluster size minus one; the nominal
profile uses cluster size minus one for both. Scalar also computes its
trace without a multigroup refit, using the full empirical covariance of
the means and covariances and fitting its metric reference internally.
If scalar MLM minimum-distance covariance is unavailable, the profile
can start from median configural ratios and contrasts without dropping
clusters or reporting an MD test.

A few requirements shape what is eligible: independent clusters;
unweighted, single-group, single-level fits with effective ML; and
continuous outcomes. `std.ov = TRUE` is unsupported because
cluster-specific observed standardization or centering changes the
loading-ratio or intercept-contrast target. The methods assume regular
local identification, interior parameters, common observed units and
origins, and no bounds or inequalities; a successful `post.check` does
not establish regularity. Listwise inference targets the complete cases,
not automatically the full population; missingness and cluster
selection, particularly selection on fit, can change the target and the
reference distribution. Cohorts that cannot be verified are reported as
unavailable rather than assumed eligible: all-saturated cohorts return
`not_testable` (zero statistic/df, `NA` p-value), and some MLMV results
need a retained fit or verifiable corrected-statistic metadata. Legacy
scaled pooling does not apply to MLMV or MLMVS; for uncorrected pooling,
`use_swain = FALSE` uses the uncorrected base statistic for the selected
family (for example, `chisq.scaled`), but that is not a robust
alternative to a calibrated test. For eligible complete-data MLMVS fits,
global Satterthwaite pooling is a separate experimental option. It
requires every selected cluster to be admissible with an unbounded
parameter space, and it matches moments after summing the raw
discrepancies, rather than summing the locally corrected statistics as
`configural_test` does. The necessary components are stored even if the
lavaan fits are not retained.

To run the following examples, supply your own raw-data frame `dat` with
a `country` column and the observed items named in `model`. The ESS
sample moments used above cannot serve as `dat`.

``` r

cfg <- cluster_invariance(dat, cluster = "country", model = model,
  estimator = "MLM")
cfg$configural_test

cfg_mlr <- cluster_invariance(dat, cluster = "country", model = model,
  estimator = "MLR", swain_correction = TRUE)
cfg_mlr$configural[c("cluster", "pvalue.scaled", "pvalue.scaled.swain")]

cfg_mlmvs <- cluster_invariance(dat, cluster = "country", model = model,
  estimator = "MLMVS", return_lavaan = FALSE)
pool_cluster_chisq(cfg_mlmvs$configural, pooling = "satterthwaite",
  use_swain = FALSE)

metric <- cluster_invariance(dat, cluster = "country", model = model,
  cluster.equal = "loadings", marker = "trstprl", method = "md",
  estimator = "MLM")
metric$result$md
```

The robust `md` statistics (Q) are asymptotic Wald/minimum-distance
equality tests; they are not scaled likelihood-ratio tests, and no
configural scaling factor, shift, Swain correction, or multiple-testing
adjustment is applied to Q. The ESS example above uses covariance
moments, so it remains ordinary ML.

### MLR with missing data

For metric or scalar MD with FIML, first fit each cluster with
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
and retain the fits. Use normal-likelihood MLR with its default
observed-Hessian Huber–White covariance. All selected fits must be
admissible and use the same missing-data handling. For scalar MD,
include a mean structure.

``` r

cfg_fiml <- cluster_fit(dat, cluster = "country", model = model,
  constraint = "none", estimator = "MLR", likelihood = "normal",
  missing = "fiml", meanstructure = TRUE,
  se = "robust.huber.white", information = "observed", return_lavaan = TRUE,
  store.vcov = TRUE, swain_correction = FALSE)

scalar_fiml <- cluster_invariance(cfg_fiml,
  cluster.equal = c("loadings", "intercepts"), marker = "trstprl",
  method = "md")
scalar_fiml$result$md
```

Use `cluster.equal = "loadings"` for metric MD. The configural omnibus
remains unavailable with FIML. The Wald test uses the FIML estimates and
their robust covariance; that covariance does not correct bias from a
misspecified missing-data model.

## Validation status

The robust methods have been verified with deterministic test cases (R
4.6.2, lavaan 0.7.3) that check the parameter transformations and
integration with the tested lavaan version across the four robust
aliases and both likelihoods. For MLR with FIML, deterministic checks
also reconstruct the sandwich covariance and both Wald statistics under
MCAR and MAR, and verify agreement with listwise MLR on complete data.
These checks do not establish agreement across lavaan versions or
reference-tail calibration. The robust omnibus and Wald tests remain
approximations.
