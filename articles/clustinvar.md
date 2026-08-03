# Cluster-Level Measurement Invariance with clustinvar

## Introduction

Multilevel confirmatory factor analysis (MCFA) is a common approach for
evaluating measurement invariance across clusters (e.g., schools,
clinics, time points). While MCFA provides an overall test of fit, and
lavaan has provided level-specific fit as discussed in Ryu & West (2009)
since version 0.7-2, it does not test whether the chosen model fits well
across all clusters. Indeed, the within-level fit only evaluates the
model fit after pooling across clusters, which may mask poor fit in some
clusters (or all clusters when the misfit in some clusters is offset by
misfit in others in a different direction).

The **clustinvar** package provides two main functions:

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md):
  Fits the same MCFA model separately within each cluster, supporting
  five constraint levels: configural (`"none"`), metric (`"loadings"`),
  equal latent variances + loadings (`"lv.variances"`), equal
  residual/unique variances + loadings (`"residuals"`), and homogeneity
  of implied covariance (`"all"`).
- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md):
  Combines per-cluster chi-square statistics into a single omnibus test,
  handling both standard and robust (e.g., MLR/Yuan-Bentler) estimators.

Because the cluster size can be small, the package, by default, also
uses a Swain correction for small sample sizes to adjust the chi-square
statistic, as well as the RMSEA fit index. Currently, the correction
does not apply to other fit indices.

## Setup

``` r

library(lavaan)
library(clustinvar)

# Use the built-in Demo.twolevel dataset
data(Demo.twolevel)
```

## Step 1: Fit an Overall MCFA Model

First, fit a random-intercepts CFA model using
[`lavaan::cfa()`](https://rdrr.io/pkg/lavaan/man/cfa.html) with the
`cluster` argument.

``` r

# Use a subset with fewer clusters for faster computation
demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 10, ]

model <- '
  level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4
'

fit <- cfa(
  model,
  data = demo_subset,
  cluster = "cluster"
)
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

## Step 2: Evaluate Cluster-Specific Fit

### Configural Invariance (No Constraints)

By default, the Swain correction for small sample is applied to the
chi-square statistic.

``` r

config_results <- cluster_fit(
  fit,
  fit_measures = c("chisq", "df", "pvalue", "rmsea", "cfi", "srmr"),
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE
)

head(config_results)
#> <cluster_fit> 6 clusters, constraint = 'none'
#>  cluster n_j chisq.swain df rmsea.swain   cfi   srmr c.swain pvalue.swain
#>        1   5       0.184  2       0.000 1.000 0.0708   0.583       0.9120
#>        2  10       2.413  2       0.144 0.918 0.1122   0.791       0.2993
#>        3  15       0.259  2       0.000 1.000 0.0142   0.861       0.8784
#>        4  20       0.945  2       0.000 1.000 0.0669   0.896       0.6234
#>        5   5       7.696  2       0.755 0.000 0.2180   0.583       0.0213
#>        6  10       0.394  2       0.000 1.000 0.0621   0.791       0.8213
#>  pvalue.swain.adj note
#>             0.912     
#>             0.583     
#>             0.912     
#>             0.891     
#>             0.107     
#>             0.912
```

The returned data frame contains: - `cluster`: Cluster identifier -
`n_j`: Sample size in that cluster - Fit measure columns (e.g., `chisq`,
`df`, `pvalue`) - `note`: Warnings (e.g., `"n_j <= P"` for clusters too
small to estimate the model)

### Metric Invariance (Loadings Fixed)

``` r

metric_results <- cluster_fit(
  fit,
  fit_measures = c("chisq", "df", "pvalue", "rmsea", "srmr"),
  constraint = "loadings",
  check.gradient = FALSE,
  warn = FALSE
)

head(metric_results)
#> <cluster_fit> 6 clusters, constraint = 'loadings'
#>  cluster n_j chisq.swain df rmsea.swain   srmr c.swain pvalue.swain
#>        1   5        3.11  5       0.000 0.2425   0.622       0.6826
#>        2  10        7.14  5       0.207 0.3962   0.811       0.2106
#>        3  15        0.88  5       0.000 0.0823   0.874       0.9716
#>        4  20        4.72  5       0.000 0.1228   0.906       0.4516
#>        5   5       10.62  5       0.474 0.3181   0.622       0.0594
#>        6  10        2.24  5       0.000 0.1942   0.811       0.8151
#>  pvalue.swain.adj note
#>             0.853     
#>             0.507     
#>             0.972     
#>             0.753     
#>             0.198     
#>             0.906
```

### Equal Loadings and Equal Latent Variances

This constraint level fixes both factor loadings and latent variances to
the MCFA estimates, while allowing latent covariances and residual
variances to vary freely across clusters. This is useful for testing
whether the variance of the latent factor is invariant across clusters,
beyond metric invariance.

``` r

lv_variance_results <- cluster_fit(
  fit,
  fit_measures = c("chisq", "df", "pvalue", "rmsea", "srmr"),
  constraint = "lv.variances",
  check.gradient = FALSE,
  warn = FALSE
)

head(lv_variance_results)
#> <cluster_fit> 6 clusters, constraint = 'lv.variances'
#>  cluster n_j chisq.swain df rmsea.swain  srmr c.swain pvalue.swain
#>        1   5        9.96  6       0.364 3.248   0.637       0.1262
#>        2  10        7.24  6       0.144 0.460   0.818       0.2990
#>        3  15        3.45  6       0.000 0.264   0.879       0.7511
#>        4  20       10.91  6       0.202 0.574   0.909       0.0913
#>        5   5       15.15  6       0.552 3.824   0.637       0.0191
#>        6  10        2.33  6       0.000 0.265   0.818       0.8874
#>  pvalue.swain.adj note
#>            0.2524     
#>            0.4271     
#>            0.8345     
#>            0.2283     
#>            0.0955     
#>            0.8874
```

### Equal Loadings and Equal Residual Variances

This constraint level fixes both factor loadings and residual (unique)
variances to the MCFA estimates, while allowing latent variances and
covariances to vary freely across clusters. This is useful for testing
whether the unique variance of each indicator is invariant across
clusters.

``` r

residuals_results <- cluster_fit(
  fit,
  fit_measures = c("chisq", "df", "pvalue", "rmsea", "srmr"),
  constraint = "residuals",
  check.gradient = FALSE,
  warn = FALSE
)

head(residuals_results)
#> <cluster_fit> 6 clusters, constraint = 'residuals'
#>  cluster n_j chisq.swain df rmsea.swain  srmr c.swain pvalue.swain
#>        1   5       12.84  9       0.292 2.871   0.689        0.170
#>        2  10       13.92  9       0.234 0.404   0.844        0.125
#>        3  15        8.10  9       0.000 0.122   0.896        0.524
#>        4  20        7.01  9       0.000 0.221   0.922        0.636
#>        5   5       14.30  9       0.343 0.793   0.689        0.112
#>        6  10        6.96  9       0.000 0.128   0.844        0.642
#>  pvalue.swain.adj note
#>             0.283     
#>             0.250     
#>             0.713     
#>             0.713     
#>             0.250     
#>             0.713
```

### Homogeneity of Covariance

The MCFA model, without random loadings, random latent variances, or
random unique variances, places a very strong assumption that the
covariance structure is homogeneous across clusters. This is achieved
when the loadings, latent variances (and covariances), and unique
variances (and covariances) are constrained to be equal across clusters.
The `constraint = "all"` option evaluates the implied fit of the overall
model to each cluster.

``` r

homogeneity_results <- cluster_fit(
  fit,
  fit_measures = c("chisq", "df", "pvalue", "rmsea", "srmr"),
  constraint = "all",
  check.gradient = FALSE,
  warn = FALSE
)

head(homogeneity_results)
#> <cluster_fit> 6 clusters, constraint = 'all'
#>  cluster n_j chisq.swain df rmsea.swain  srmr c.swain pvalue.swain
#>        1   5        17.6  2       1.250 5.105   0.583      < 0.001
#>        2  10        21.4  2       0.986 0.606   0.791      < 0.001
#>        3  15        53.3  2       1.308 0.612   0.861      < 0.001
#>        4  20        93.9  2       1.515 0.782   0.896      < 0.001
#>        5   5        26.7  2       1.572 3.560   0.583      < 0.001
#>        6  10        11.4  2       0.686 0.415   0.791      0.00333
#>  pvalue.swain.adj note
#>           < 0.001     
#>           < 0.001     
#>           < 0.001     
#>           < 0.001     
#>           < 0.001     
#>           0.00333
```

This assumption does not really hold in our data:

``` r

# Only a couple of clusters with rmsea < 0.80
subset(homogeneity_results, rmsea.swain < 0.80)
#> <cluster_fit> 2 clusters, constraint = ''
#>  cluster n_j chisq.swain df rmsea.swain  srmr c.swain pvalue.swain
#>        6  10        11.4  2       0.686 0.415   0.791      0.00333
#>        8  20        17.1  2       0.614 0.200   0.896      < 0.001
#>  pvalue.swain.adj note
#>           0.00333     
#>           < 0.001
```

## Step 3: Pool Chi-Square Statistics

For robust estimators (e.g., MLR with `test = "yuan.bentler"`), the
per-cluster chi-square statistics are scaled. The
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
function handles both scaled and unscaled cases.

### Unscaled Estimator Example

If you used a standard maximum likelihood estimator, pooling is
straightforward:

``` r

pool_cluster_chisq(config_results)
#> Pooled chi-square(20) = 36.7, p = 0.0126, RMSEA = 0.0893
#>  n_clusters chisq.swain df scaling.factor p.value  rmsea n_total
#>          10        36.7 20             NA  0.0126 0.0893     115
```

### Scaled Estimator Example

For MLR (robust) fits, the function automatically back-calculates
unadjusted chi-squares and reconstructs a global scaled statistic:

``` r

# First, re-fit with MLR estimator (using the same subset for speed)
fit_robust <- cfa(
  model,
  data = demo_subset,
  cluster = "cluster",
  estimator = "MLR"
)
#> Warning: lavaan->lav_model_vcov():  
#>    The variance-covariance matrix of the estimated parameters (vcov) does not 
#>    appear to be positive definite! The smallest eigenvalue (= -1.329995e-15) 
#>    is smaller than zero. This may be a symptom that the model is not 
#>    identified.

# Fit cluster models (will return chisq.scaled and chisq.scaling.factor)
scaled_results <- cluster_fit(
  fit_robust,
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE
)

head(scaled_results)
#> <cluster_fit> 6 clusters, constraint = 'none'
#>  cluster n_j chisq.scaled.swain df.scaled rmsea.scaled.swain
#>        1   5              0.397         2              0.000
#>        2  10              2.849         2              0.206
#>        3  15              0.570         2              0.000
#>        4  20                 NA        NA                 NA
#>        5   5             14.029         2              1.097
#>        6  10              0.352         2              0.000
#>  chisq.scaling.factor c.swain pvalue.scaled.swain pvalue.scaled.swain.adj
#>                 0.464   0.583               0.820                 0.83856
#>                 0.847   0.791               0.241                 0.43319
#>                 0.455   0.861               0.752                 0.83856
#>                    NA      NA                  NA                      NA
#>                 0.549   0.583              <0.001                 0.00404
#>                 1.118   0.791               0.839                 0.83856
#>                                        note
#>                                            
#>                                            
#>                                            
#>  Fit failed (Singular information matrices)
#>                                            
#> 

# Pool the scaled chi-squares
omnibus_result <- pool_cluster_chisq(scaled_results)
print(omnibus_result)
#> Pooled chi-square(18) = 50.2, p = <0.001, RMSEA = 0.184
#>  n_clusters chisq.scaled.swain df scaling.factor p.value rmsea n_total
#>           9               50.2 18          0.712  <0.001 0.184      95
```

The output includes:

- `n_clusters`: Number of valid clusters used in pooling
- `chisq.scaled`: Pooled (omnibus) scaled chi-square statistic
- `df`: Total degrees of freedom (summed across clusters)
- `scaling.factor`: Mean scaling factor across clusters
- `p.value`: Omnibus p-value

## Notes on Constraint Levels

| Constraint | What it means | Use case |
|----|----|----|
| `"none"` | Configural invariance: each cluster estimate freely | Initial exploration of cluster-level fit |
| `"loadings"` | Metric invariance: loadings fixed to MCFA estimates | Test whether factor loadings generalize across clusters |
| `"lv.variances"` | Loadings and latent variances fixed, covariances free | Test latent variance equality beyond metric invariance |
| `"residuals"` | Loadings and residual variances fixed, latents free | Test indicator unique variance equality across clusters |
| `"all"` | Implied fit: no re-fitting, uses ML estimates directly | Evaluate implied fit at the overall solution |

## References

- Ryu, E., & West, S. G. (2009). Level-specific evaluation of model fit
  in multilevel structural equation modeling. Structural equation
  modeling, 16(4), 583-601.
