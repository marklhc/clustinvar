# Metric and Scalar Invariance Across Countries

Do five political trust items measure the same factor across countries?
This example uses unweighted, complete-case sample moments from 28
countries in the European Social Survey (ESS), Round 4, edition 4.5. The
model follows Ruelens, Meuleman, and Nicaise (2018). See
[`?ess4_trust_moments`](https://marklhc.github.io/clustinvar/reference/ess4_trust_moments.md)
for the sample and source details. This is an illustration, not a
survey-weighted analysis.

## Fit the configural models

Each country supplies an unbiased covariance matrix, item means, and
sample size.
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
accepts these summaries in the same form as lavaan’s `sample.cov`,
`sample.mean`, and `sample.nobs` arguments; `model` is still required.
Examine country fit before interpreting invariance tests.

``` r

library(clustinvar)
library(lavaan)

model <- '
  trust =~ trstprl + trstlgl + trstplc + trstplt + trstprt
  trstlgl ~~ trstplc
  trstplt ~~ trstprt
'
configural <- cluster_invariance(
  model = model,
  sample.cov = lapply(ess4_trust_moments, `[[`, "covariance"),
  sample.mean = lapply(ess4_trust_moments, `[[`, "mean"),
  sample.nobs = vapply(ess4_trust_moments, `[[`, numeric(1), "n"),
  sample.cov.rescale = FALSE, return_lavaan = TRUE,
  swain_correction = FALSE, adjust = NULL
)$configural
table(admissible = configural$admissible)
#> admissible
#> TRUE 
#>   28
summary(configural$chisq)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   0.461  10.538  14.845  18.612  22.519  78.761
```

## Metric and scalar invariance

Metric invariance asks whether the loading pattern is common; scalar
invariance adds common item intercepts. Both models use `trstprl` (trust
in parliament) to set the factor scale. Country factor means and
variances may differ. Calls based on raw data or moment input refit the
configural stage for the requested `cluster.equal` level; passing the
stored `configural` result avoids the repeated refits.

``` r

metric <- cluster_invariance(configural, cluster.equal = "loadings",
  marker = "trstprl")$result
scalar <- cluster_invariance(configural,
  cluster.equal = c("loadings", "intercepts"), marker = "trstprl",
  max_steps = 30)$result
c(metric = metric$profile$status, scalar = scalar$profile$status)
#>            metric            scalar 
#> "score_converged" "score_converged"
round(metric$common$final, 3)
#> trstlgl trstplc trstplt trstprt 
#>   0.829   0.649   0.852   0.796
round(scalar$common$final, 3)
#>     ratio_trstlgl     ratio_trstplc     ratio_trstplt     ratio_trstprt 
#>             0.887             0.741             0.854             0.810 
#> intercept_trstlgl intercept_trstplc intercept_trstplt intercept_trstprt 
#>             1.111             2.458            -0.190             0.032
```

Scalar `intercept_` values are contrasts relative to the marker, whose
intercept is set to zero. The likelihood-ratio tests are available when
the profile status is `"score_converged"` and the final conditional
state is admissible. Each compares its constrained model with the
configural model; the scalar test is **not** scalar versus metric.

## Compare with multigroup lavaan

We fit the same models to the same country moments, using Wishart
likelihood and no covariance rescaling. The joint fits are a comparison;
they are not used to estimate the `clustinvar` results.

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
data.frame(
  comparison = c("Metric vs configural", "Scalar vs configural"),
  clustinvar = c(metric$profile$likelihood_ratio$statistic,
                 scalar$profile$likelihood_ratio$statistic),
  lavaan = c(unname(fitMeasures(joint_metric, "chisq")) - config_chisq,
             unname(fitMeasures(joint_scalar, "chisq")) - config_chisq),
  df = c(metric$profile$likelihood_ratio$df, scalar$profile$likelihood_ratio$df)
)
#>             comparison clustinvar    lavaan  df
#> 1 Metric vs configural   1571.194  1571.194 108
#> 2 Scalar vs configural  10876.864 10876.864 216
```

Both models also offer `method = "md"` for the initial minimum-distance
estimate and its approximate equality test (`result$md`). These analyses
use ordinary ML for continuous complete data; poor configural fit limits
the interpretation of invariance, and numerical agreement does not
establish small-sample calibration.

## Robust estimators

Robust ML aliases (`"MLM"`, `"MLR"`, `"MLMV"`, and `"MLMVS"`) require
raw continuous data with listwise handling.
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
stores lavaan’s raw and corrected statistics and returns a
`configural_test`: an exploratory omnibus formed by summing the
independent per-cluster corrected statistics and their reported degrees
of freedom. It is not a joint multigroup test. Metric and scalar robust
models use `method = "md"`, which propagates lavaan’s robust parameter
covariance through the same delta-method transformations. The profile
method remains ordinary-ML Wishart machinery and rejects robust input.

MLM/SB and MLR/YB-Mplus sums are mean-matched only: their chi-square
tails may be miscalibrated even asymptotically. MLMV scaled/shifted and
MLMVS fractional-df sums are first-two-moment approximations under the
supported lavaan convention, not calibrated p-values. Shifts and
fractional df are retained. All-saturated cohorts are `not_testable`
(zero statistic/df, `NA` p). MLMV needs a retained fit or verifiable
corrected-statistic/shift metadata. Legacy no-fit objects lacking
structural provenance return unavailable rather than assuming
eligibility.

These methods assume independent clusters, regular local identification,
interior parameters, and common observed units/origins. `std.ov = TRUE`
is unsupported: cluster-specific observed standardization/centering
changes the loading-ratio or intercept-contrast target. Robust paths
require effective ML, continuous outcomes, listwise handling, unweighted
single-group single-level fits without inequalities/bounds. `post.check`
is not proof of regularity. Listwise inference targets complete cases,
not automatically the full population; missingness and cluster
selection, particularly selection on fit, can change the target and the
reference distribution. Legacy scaled pooling blocks both MLMV
(multiplication by c ignores its shift) and MLMVS (unshifted, so
multiplication recovers raw T, but df-weighted rescaling need not
preserve the moment match). Explicit raw pooling is not a robust
alternative. Use `use_swain = FALSE` to pool the uncorrected raw
statistic.

For eligible complete-data MLMVS fits, global Satterthwaite pooling is a
separate experimental option. It requires every selected cluster to be
admissible with an unbounded parameter space. It matches moments after
summing the raw discrepancies, rather than summing the locally corrected
statistics as `configural_test` does. The necessary components are
stored even if the lavaan fits are not retained.

``` r

cfg <- cluster_invariance(dat, cluster = "country", model = model,
  estimator = "MLM")
cfg$configural_test

cfg_mlmvs <- cluster_invariance(dat, cluster = "country", model = model,
  estimator = "MLMVS", return_lavaan = FALSE)
pool_cluster_chisq(cfg_mlmvs$configural, pooling = "satterthwaite",
  use_swain = FALSE)

metric <- cluster_invariance(dat, cluster = "country", model = model,
  cluster.equal = "loadings", marker = "item1", method = "md",
  estimator = "MLM")
metric$result$md
```

The robust Q statistics are asymptotic Wald/minimum-distance equality
tests; they are not scaled likelihood-ratio tests, and no configural
scaling factor, shift, Swain correction, or multiple-testing adjustment
is applied to Q. The ESS example above uses covariance moments, so it
remains ordinary ML.

### Validation scope and deferred research

The methodology-review regressions were verified with R 4.6.2 and lavaan
0.7.3. They check all four robust aliases under normal and Wishart
likelihoods, actual observed standardization with varying residual
variances, nonzero MLMV shift identities and retained/no-fit parity,
all-saturated cohorts, a free-marker scalar covariance against central
numerical differences, and a same-likelihood robust-versus-model
covariance contrast. These verify transformations and lavaan
integration, not independently lavaan’s sandwich or rejection-rate
calibration.

Before broader inferential claims, the following research validation is
deferred:

1.  Derive an independent MLR Huber–White case-score/bread oracle and a
    separate robust-SEM covariance/mean-moment sandwich oracle. Specify
    divisor, likelihood, nuisance-mean and identification conventions;
    compare full and transformed covariance blocks on deterministic
    skewed data, including a free marker and loading/intercept
    cross-blocks. Reusing lavaan’s `vcov` on both sides is not
    independent sandwich validation.
2.  Repeat the deterministic suite against an earlier supported lavaan
    release and the current release, recording effective options, test
    metadata, shifts, fractional df and free-index contracts for all
    eight alias/likelihood pairs. No version-pair validation has been
    completed here. Incompatibilities should narrow support or return
    unavailable, not silently relabel statistics.
3.  Pre-specify a larger calibration study over unequal cluster
    sizes/counts, skew/heavy tails, correct/misspecified models, local
    alternatives, weak versus regular interior identification, and
    missingness/selection. Report Monte Carlo uncertainty, failures,
    selection rates, null rejection and interval coverage separately for
    MD and each configural family. Existing small exploratory
    simulations establish neither finite-sample nor general asymptotic
    tail calibration.
