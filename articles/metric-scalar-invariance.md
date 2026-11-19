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
