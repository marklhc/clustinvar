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
| [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md) | Fits MCFA models separately within each cluster at five constraint levels: configural, metric, fixed latent variances, fixed residuals, and implied fit |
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
summary(fit, fit.measures = TRUE)
#> lavaan 0.7-2 ended normally after 18 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        22
#> 
#>   Number of observations                           115
#>   Number of clusters [cluster]                      10
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                 1.210
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.546
#> 
#> Model Test Baseline Model:
#> 
#>   Test statistic                               136.062
#>   Degrees of freedom                                12
#>   P-value                                        0.000
#> 
#> User Model versus Baseline Model:
#> 
#>   Comparative Fit Index (CFI)                    1.000
#>   Tucker-Lewis Index (TLI)                       1.038
#> 
#> Loglikelihood and Information Criteria:
#> 
#>   Loglikelihood user model (H0)               -734.729
#>   Loglikelihood unrestricted model (H1)       -734.125
#>                                                       
#>   Akaike (AIC)                                1513.459
#>   Bayesian (BIC)                              1573.848
#>   Sample-size adjusted Bayesian (SABIC)       1504.310
#> 
#> Root Mean Square Error of Approximation:
#> 
#>   RMSEA                                          0.000
#>   90 Percent confidence interval - lower         0.000
#>   90 Percent confidence interval - upper         0.159
#>   P-value H_0: RMSEA <= 0.050                    0.632
#>   P-value H_0: RMSEA >= 0.080                    0.264
#> 
#> Standardized Root Mean Square Residual (corr metric):
#> 
#>   SRMR (within covariance matrix)                0.020
#>   SRMR (between covariance matrix)               0.000
#> 
#> Goodness of Fit Index:
#> 
#>   Goodness of Fit Index (GFI)                    1.000
#>   90 Percent confidence interval - lower         0.975
#>   90 Percent confidence interval - upper         1.000
#> 
#> Level-specific Fit Measures (other level saturated):
#> 
#>                                                 Within     Between
#>   Test statistic                                 1.210       0.000
#>   Degrees of freedom                                 2           0
#>   P-value                                        0.546          NA
#>   Comparative Fit Index (CFI)                    1.000       1.000
#>   Tucker-Lewis Index (TLI)                       1.022       1.000
#>   RMSEA                                          0.000       0.000
#>   SRMR                                           0.020       0.000
#> 
#> Parameter Estimates:
#> 
#>   Standard errors                             Standard
#>   Information                                 Observed
#>   Observed information based on                Hessian
#> 
#> 
#> Level 1 [within]:
#> 
#> Latent Variables:
#>                    Estimate  Std.Err  z-value  P(>|z|)
#>   fw =~                                               
#>     y1                1.000                           
#>     y2                1.136    0.179    6.344    0.000
#>     y3                0.824    0.135    6.089    0.000
#>     y4                0.466    0.127    3.656    0.000
#> 
#> Variances:
#>                    Estimate  Std.Err  z-value  P(>|z|)
#>    .y1                0.960    0.179    5.365    0.000
#>    .y2                0.464    0.175    2.659    0.008
#>    .y3                0.881    0.150    5.893    0.000
#>    .y4                1.123    0.162    6.937    0.000
#>     fw                0.995    0.264    3.762    0.000
#> 
#> 
#> Level 2 [cluster]:
#> 
#> Covariances:
#>                    Estimate  Std.Err  z-value  P(>|z|)
#>  .y1 ~~                                               
#>    .y2                0.613    0.395    1.551    0.121
#>    .y3                0.847    0.463    1.828    0.068
#>    .y4               -0.025    0.359   -0.070    0.944
#>  .y2 ~~                                               
#>    .y3                0.326    0.298    1.096    0.273
#>    .y4               -0.023    0.281   -0.083    0.934
#>  .y3 ~~                                               
#>    .y4               -0.185    0.384   -0.481    0.630
#> 
#> Intercepts:
#>                    Estimate  Std.Err  z-value  P(>|z|)
#>    .y1               -0.073    0.385   -0.188    0.851
#>    .y2               -0.091    0.269   -0.339    0.734
#>    .y3               -0.436    0.284   -1.535    0.125
#>    .y4                0.388    0.287    1.348    0.178
#> 
#> Variances:
#>                    Estimate  Std.Err  z-value  P(>|z|)
#>    .y1                1.268    0.656    1.932    0.053
#>    .y2                0.529    0.325    1.629    0.103
#>    .y3                0.639    0.388    1.646    0.100
#>    .y4                0.682    0.426    1.601    0.109
```

### Configural Fit (No Constraints)

Each parameter is freely estimated within each cluster. This tests
whether the basic factor structure holds in every cluster.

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
#>  cluster n_j  chisq df rmsea   cfi   srmr chisq.swain c.swain rmsea.swain
#>        1   5  0.253  2 0.000 1.000 0.0708       0.121   0.478      0.0000
#>        2  10  2.744  2 0.203 0.932 0.1122       2.108   0.768      0.0775
#>        3  15  0.281  2 0.000 1.000 0.0142       0.239   0.851      0.0000
#>        4  20  1.003  2 0.000 1.000 0.0670       0.893   0.890      0.0000
#>        5   5 10.564  2 1.035 0.000 0.2180       5.055   0.478      0.6179
#>        6  10  0.448  2 0.000 1.000 0.0621       0.344   0.768      0.0000
#>   pvalue pvalue.adj pvalue.swain pvalue.swain.adj admissible
#>  0.88120     0.8812       0.9413            0.941      FALSE
#>  0.25359     0.5045       0.3485            0.666      FALSE
#>  0.86885     0.8812       0.8872            0.941       TRUE
#>  0.60547     0.8650       0.6398            0.914      FALSE
#>  0.00508     0.0254       0.0799            0.201      FALSE
#>  0.79936     0.8812       0.8419            0.941      FALSE
#>                                     admissibility_note note
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)     
#>                                                            
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)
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
#>  cluster n_j chisq df rmsea   cfi   srmr chisq.swain c.swain rmsea.swain pvalue
#>        1   5  4.00  5 0.000 1.000 0.2425       2.112   0.528       0.000 0.5489
#>        2  10  7.92  5 0.255 0.734 0.3962       6.258   0.790       0.167 0.1607
#>        3  15  0.94  5 0.000 1.000 0.0823       0.813   0.865       0.000 0.9673
#>        4  20  4.95  5 0.000 1.000 0.1228       4.455   0.901       0.000 0.4224
#>        5   5 13.66  5 0.658 0.000 0.3181       7.209   0.528       0.332 0.0179
#>        6  10  2.49  5 0.000 1.000 0.1942       1.964   0.790       0.000 0.7787
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible
#>      0.7302        0.833            0.949      FALSE
#>      0.4016        0.282            0.571      FALSE
#>      0.9673        0.976            0.976       TRUE
#>      0.7039        0.486            0.810       TRUE
#>      0.0895        0.206            0.571       TRUE
#>      0.8652        0.854            0.949      FALSE
#>                                     admissibility_note note
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)     
#>                                                            
#>                                                            
#>                                                            
#>  Post-check failed (negative variance or Heywood case)
```

### Pool Chi-Square Statistics

Combine per-cluster chi-squares into an omnibus test. The pooled result
also reports a pooled RMSEA.

``` r

pool_cluster_chisq(config_fit)
#> Pooled chi-square(20) = 28.8, p = 0.0925, RMSEA = 0.0646
#>  n_clusters chisq.swain df scaling.factor p.value  rmsea n_total
#>          10        28.8 20             NA  0.0925 0.0646     115
```

## Constraint Levels

[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
supports five constraint levels, arranged from least to most
restrictive:

| Level | Constraints | Typical use |
|----|----|----|
| `"none"` | Configural — all parameters free | Does the factor structure hold in each cluster? |
| `"loadings"` | Metric — loadings fixed to MCFA estimates | Are factor loadings generalizable across clusters? |
| `"lv.variances"` | Metric + latent variances fixed | Is the latent variance invariant beyond metric invariance? |
| `"residuals"` | Metric + residual variances fixed | Are indicator unique variances equal across clusters? |
| `"all"` | Implied fit — no re-fitting, uses overall solution | Does the assumed homogeneity of covariance hold? |

## Data

The package includes one bundled dataset:

- `sim_res` — Simulation results for pooled omnibus
  measurement-invariance tests, comparing the normal (N-based) and
  Wishart (N-1-based) likelihoods at the configural and metric
  invariance levels, with and without Swain correction, across 10 or 50
  clusters with balanced and unbalanced sizes.

## References

- Ryu, E., & West, S. G. (2009). Level-specific evaluation of model fit
  in multilevel structural equation modeling. *Structural Equation
  Modeling, 16*(4), 583-601.
- Swain, A. J. (1975). Analysis of parametric structures for variance
  matrices. Unpublished doctoral dissertation, Department of Statistics,
  University of Adelaide, Australia.
