# clustinvar

The **clustinvar** package provides tools for evaluating measurement
invariance at the cluster level in multilevel confirmatory factor
analysis (MCFA). While MCFA gives an overall test of fit, it pools
across clusters and can mask poor fit in individual clusters. This
package fits the same model separately within each cluster, applies
small-sample corrections, and pools chi-square statistics into an
omnibus test.

## Installation

You can install the development version from GitHub:

``` r

# install.packages("pak")
pak::pak("marklhc/clustinvar")
```

## Features

| Function | What it does |
|----|----|
| [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md) | Fits reference models separately within each cluster under configural, metric, scalar, equal latent means, fixed latent variances, fixed residuals, or implied-fit constraints; also accepts lavaan-style `sample.cov`/`sample.mean`/`sample.nobs` moment input |
| [`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md) | Single entry point for separate-cluster invariance: runs the configural stage and, via `cluster.equal`, the distributed metric and scalar analyses |
| [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md) | Pools per-cluster chi-square statistics into a single omnibus test, with support for both standard (ML) and robust (MLR) estimators |
| [`cluster_lrt()`](https://marklhc.github.io/clustinvar/reference/cluster_lrt.md) | Performs cluster-level likelihood ratio tests comparing two nested models |

Additional capabilities:

- **Swain correction** for small-sample chi-square adjustment (default
  on)
- **Multiple-testing p-value adjustment** across clusters using the
  Benjamini-Hochberg method
- **Scaled estimator support** — automatic handling of MLR/Yuan-Bentler
  scaling factors
- **Per-cluster lavaan objects** stored as attributes for downstream
  inspection

## Example

The example below uses `lavaan`’s built-in two-level dataset to evaluate
cluster-specific fit at the configural and metric levels.

### Setup

``` r

library(lavaan)
library(clustinvar)

data(Demo.twolevel)
demo_data <- Demo.twolevel[Demo.twolevel$cluster <= 10, ]

model <- '
  level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4
'
```

### Fit Overall MCFA Model

``` r

fit <- cfa(model, data = demo_data, cluster = "cluster")
#> Warning: lavaan->lav_model_vcov():  
#>    The variance-covariance matrix of the estimated parameters (vcov) does not 
#>    appear to be positive definite! The smallest eigenvalue (= -1.913016e-03) 
#>    is smaller than zero. This may be a symptom that the model is not 
#>    identified.
fitMeasures(fit, c("chisq", "df", "pvalue", "rmsea"))
#>  chisq     df pvalue  rmsea
#>  1.210  2.000  0.546  0.000
```

### Configural Fit (No Constraints)

The model is re-estimated within each cluster, retaining identification
constraints and any original fixed parameters. This tests whether the
factor structure holds within each cluster.

``` r

config_fit <- cluster_fit(
  fit,
  fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi", "srmr"),
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE
)

head(config_fit)
#> <cluster_fit> 6 clusters, constraint = 'none', likelihood = wishart (N-1)
#>  cluster n_j  chisq df rmsea   cfi   srmr baseline.chisq baseline.df
#>        1   5  0.253  2 0.000 1.000 0.0708           4.94           6
#>        2  10  2.744  2 0.203 0.932 0.1122          16.98           6
#>        3  15  0.281  2 0.000 1.000 0.0142          31.33           6
#>        4  20     NA NA    NA    NA     NA             NA          NA
#>        5   5 10.564  2 1.035 0.000 0.2180          13.67           6
#>        6  10  0.448  2 0.000 1.000 0.0621          13.62           6
#>  chisq.swain c.swain rmsea.swain  pvalue pvalue.adj pvalue.swain
#>        0.121   0.478      0.0000 0.88120     0.8812       0.9413
#>        2.108   0.768      0.0775 0.25359     0.4541       0.3485
#>        0.239   0.851      0.0000 0.86885     0.8812       0.8872
#>           NA      NA          NA      NA         NA           NA
#>        5.055   0.478      0.6179 0.00508     0.0229       0.0799
#>        0.344   0.768      0.0000 0.79936     0.8812       0.8419
#>  pvalue.swain.adj admissible
#>             0.941      FALSE
#>             0.599      FALSE
#>             0.941       TRUE
#>                NA      FALSE
#>             0.181      FALSE
#>             0.941      FALSE
#>                                     admissibility_note
#>  Post-check failed (negative variance or Heywood case)
#>  Post-check failed (negative variance or Heywood case)
#>
#>                                             Fit failed
#>  Post-check failed (negative variance or Heywood case)
#>  Post-check failed (negative variance or Heywood case)
#>                                                                        note
#>
#>
#>
#>  Fit failed, did not converge, or produced an invalid robust scaling factor
#>
#>
```

### Metric Fit (Fixed Loadings)

Factor loadings are fixed to the MCFA estimates, testing whether the
measurement scale is comparable across clusters.

``` r

metric_fit <- cluster_fit(
  fit,
  fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi", "srmr"),
  constraint = "loadings",
  check.gradient = FALSE,
  warn = FALSE
)

head(metric_fit)
#> <cluster_fit> 6 clusters, constraint = 'loadings', likelihood = wishart (N-1)
#>  cluster n_j chisq df rmsea   cfi   srmr baseline.chisq baseline.df chisq.swain
#>        1   5  4.00  5 0.000 1.000 0.2425           4.94           6       2.112
#>        2  10  7.92  5 0.255 0.734 0.3962          16.98           6       6.258
#>        3  15  0.94  5 0.000 1.000 0.0823          31.33           6       0.813
#>        4  20  4.95  5 0.000 1.000 0.1228           6.98           6       4.455
#>        5   5 13.66  5 0.658 0.000 0.3181          13.67           6       7.209
#>        6  10  2.49  5 0.000 1.000 0.1942          13.62           6       1.964
#>  c.swain rmsea.swain pvalue pvalue.adj pvalue.swain pvalue.swain.adj admissible
#>    0.528       0.000 0.5489     0.7302        0.833            0.949      FALSE
#>    0.790       0.167 0.1607     0.4016        0.282            0.571      FALSE
#>    0.865       0.000 0.9673     0.9673        0.976            0.976       TRUE
#>    0.901       0.000 0.4224     0.7039        0.486            0.810       TRUE
#>    0.528       0.332 0.0179     0.0895        0.206            0.571       TRUE
#>    0.790       0.000 0.7787     0.8652        0.854            0.949      FALSE
#>                                     admissibility_note note
#>  Post-check failed (negative variance or Heywood case)
#>  Post-check failed (negative variance or Heywood case)
#>
#>
#>
#>  Post-check failed (negative variance or Heywood case)
```

### Pool Chi-Square Statistics

Combine per-cluster chi-squares into an omnibus test. The result also
reports pooled RMSEA, which summarizes approximate misfit using the
pooled chi-square, degrees of freedom, and number of clusters. Lower
values indicate closer fit; inspect cluster-specific results to see
where misfit occurs.

``` r

pool_cluster_chisq(config_fit)
#> Pooled chi-square(18) = 27.9, p = 0.0641, RMSEA = 0.24
#>  n_clusters chisq.swain df scaling.factor p.value rmsea n_total
#>           9        27.9 18             NA  0.0641  0.24      95
```

## Constraint Levels

[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
supports seven constraint levels:

| Level | Constraints | Typical use |
|----|----|----|
| `"none"` | Configural — original free parameters re-estimated | Does the factor structure hold in each cluster? |
| `"loadings"` | Metric — loadings fixed to MCFA estimates | Are factor loadings generalizable across clusters? |
| `"intercepts"` | Scalar — loadings and observed intercepts fixed; factor means can vary | Do clusters share the same measurement scale and origin? |
| `"lv.means"` | Scalar + latent means fixed | Are factor locations also equal across clusters? |
| `"lv.variances"` | Metric + latent variances fixed | Is the latent variance invariant beyond metric invariance? |
| `"residuals"` | Metric + residual variances fixed | Are indicator unique variances equal across clusters? |
| `"all"` | Implied fit — reference covariance, means subject to reference restrictions | Does the assumed homogeneity of covariance hold? |

Supply one `constraint` level; `"intercepts"` already includes the
loading constraint. To estimate a common scalar pattern across clusters,
use `cluster_invariance(cluster.equal = c("loadings", "intercepts"))`.
`"lv.variances"` and `"residuals"` each extend `"loadings"`
independently of the scalar levels.

The scalar levels require a continuous reference with a mean structure
and freely estimated observed intercepts. In a two-level reference,
intercepts come from the between level and estimated or nonzero latent
means are aligned using a shared fixed marker. Pooled inference is
unavailable for `"intercepts"`, and for `"lv.means"` when the reference
has explicit equality or inequality constraints.

Continuous ML fits default to the Wishart (N−1) convention; use
`likelihood = "normal"` for N-based statistics. Swain correction adds
`.swain` columns alongside the base statistics. Both test references are
approximate in finite samples. Use
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
to exclude inadmissible fits explicitly; pooling otherwise uses all
clusters with usable test statistics.

[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
chooses the chi-square family (`chisq_col`) and the Swain correction
(`use_swain`) independently: each family carries its own Swain-corrected
column, corrected with that family’s own degrees of freedom, so the raw
(unscaled/Wishart) family can be pooled under the fitted likelihood
convention. The raw family is not a robust-scaled test. The per-cluster
multiple-testing adjustment (default Benjamini-Hochberg) is applied over
the cohort present at fit time; selecting a subset of clusters for
pooling recomputes the pooled omnibus p-value over that subset but does
not re-run the per-cluster adjustment, which stays stored against the
original cohort. An experimental `pooling = "satterthwaite"` mode offers
an MLMVS moment-matched global omnibus for independently fitted
configural clusters; it is approximate and requires admissible,
unbounded fits with complete continuous data and `use_swain = FALSE`.

For continuous data with missing values, `cluster_fit(test = "fiml.sb")`
adds a Satorra–Bentler FIML statistic alongside the raw ML results. For
configural fits, `pool_cluster_chisq(..., chisq_col = "chisq.sb.fiml")`
sums the corrected statistics; its p-value is a nominal reference tail
area, not a calibrated joint test. See the [ESM
vignette](https://marklhc.github.io/clustinvar/vignettes/example-esm.Rmd)
for a worked example and missing-data caveats.

## Loading-ratio minimum distance

[`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md)
uses minimum distance (MD) to estimate common single-factor loading
ratios. It pools complete delta-method covariance matrices and reports
an asymptotic equality statistic with `(P - 1) * (J - 1)` degrees of
freedom for `P` indicators and `J` clusters. When preparing ordinary ML
input directly with
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md),
retain the independent configural fits and their covariances with
`se = "standard"`, `information = "expected"`, `store.vcov = TRUE`, and
`return_lavaan = TRUE`. The earlier `config_fit` example does not retain
these. Robust MD instead uses lavaan’s robust parameter covariance.

This quadratic MD statistic is distinct from a likelihood-ratio test and
from `cluster_fit(..., constraint = "loadings")`, which fixes loadings
to estimates from a reference multilevel fit. `method = "profile"` is
available for ordinary ML and for MLM with Wishart likelihood. It starts
from the MD ratios and refines them by profiling cluster nuisance
parameters. The conventional metric-versus-configural LR test is
reported only after score convergence. Under MLM, it also reports joint
Satorra-Bentler scaled comparisons and robust RMSEA, RMSEA-D, and
optional CFI point estimates. Interpret metric results conditionally
when configural fit is poor.

[`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md)
extends this to scalar invariance by jointly estimating common loading
ratios and intercept contrasts.
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
handles the configural, metric, and scalar stages; see the [28-country
worked
example](https://marklhc.github.io/clustinvar/vignettes/metric-scalar-invariance.Rmd)
and set `method = "md"` in the metric call to use minimum distance
without profile refinement.
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
accepts either raw data (`data`/`cluster`/`model`) or covariance-moment
input (`sample.cov`/`sample.mean`/`sample.nobs`). With `clusters`, only
selected clusters are fitted and included in the p-value adjustment.
Selecting from stored configural fits does not refit them or recompute
their adjustments. With a robust estimator the configural result also
carries an exploratory `configural_test` — the sum of the independent
per-cluster corrected (robust) chi-square statistics against the sum of
their reported degrees of freedom. That is an approximate omnibus, not a
joint multigroup test and not the legacy df-weighted scaled pooling in
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md).

## Data

The package includes four bundled datasets:

- `sim_res` — Simulation results for pooled omnibus
  measurement-invariance tests, comparing the normal (N-based) and
  Wishart (N-1-based) likelihoods at the configural and metric
  invariance levels, with and without Swain correction, across 10 or 50
  clusters with balanced and unbalanced sizes.
- `sim_res_mlr` — Monte Carlo evaluation of the scaled (MLR /
  Yuan-Bentler Mplus) omnibus procedure, the robust analogue of
  `sim_res`, pooled on `chisq.scaled`; reports null rejection rates and
  configural robust-RMSEA means.
- `sim_res_ordinal` — Ordinal-score robustness study (four- and
  five-category thresholded responses) summarizing rejection rates for
  ML/MLR fits across likelihood, constraint, Swain, cohort-policy, and
  scope combinations.
- `ess4_trust_moments` — Country-level means, unbiased sample covariance
  matrices, and sample sizes for five political trust items from 28
  European Social Survey Round 4 countries, used in the metric/scalar
  invariance vignette.

## References

- Ryu, E., & West, S. G. (2009). Level-specific evaluation of model fit
  in multilevel structural equation modeling. *Structural Equation
  Modeling, 16*(4), 583-601.
- Swain, A. J. (1975). Analysis of parametric structures for variance
  matrices. Unpublished doctoral dissertation, Department of Statistics,
  University of Adelaide, Australia.
