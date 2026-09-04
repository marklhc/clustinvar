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

For details on the reasoning behind `clustinvar`’s algorithmic choices
and the statistical formulas used (Swain correction, pooled chi-square
reconstruction, pooled RMSEA), see the [How clustinvar Computes
Cluster-Specific
Fit](https://marklhc.github.io/clustinvar/articles/cluster-fit-details.md)
vignette.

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
#>  cluster n_j  chisq df rmsea   cfi   srmr chisq.swain c.swain rmsea.swain
#>        1   5  0.316  2 0.000 1.000 0.0708       0.184   0.583       0.000
#>        2  10  3.049  2 0.229 0.918 0.1122       2.413   0.791       0.144
#>        3  15  0.301  2 0.000 1.000 0.0142       0.259   0.861       0.000
#>        4  20  1.055  2 0.000 1.000 0.0669       0.945   0.896       0.000
#>        5   5 13.205  2 1.059 0.000 0.2180       7.696   0.583       0.755
#>        6  10  0.498  2 0.000 1.000 0.0621       0.394   0.791       0.000
#>   pvalue pvalue.adj pvalue.swain pvalue.swain.adj admissible
#>  0.85378    0.86017       0.9120            0.912      FALSE
#>  0.21773    0.43547       0.2993            0.583      FALSE
#>  0.86017    0.86017       0.8784            0.912       TRUE
#>  0.59006    0.84295       0.6234            0.891      FALSE
#>  0.00136    0.00678       0.0213            0.107      FALSE
#>  0.77971    0.86017       0.8213            0.912      FALSE
#>                                     admissibility_note note
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)     
#>                                                            
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)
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
#>  cluster n_j chisq df  rmsea   srmr chisq.swain c.swain rmsea.swain  pvalue
#>        1   5  5.00  5 0.0127 0.2425        3.11   0.622       0.000 0.41538
#>        2  10  8.80  5 0.2757 0.3962        7.14   0.811       0.207 0.11727
#>        3  15  1.01  5 0.0000 0.0823        0.88   0.874       0.000 0.96200
#>        4  20  5.21  5 0.0456 0.1228        4.72   0.906       0.000 0.39108
#>        5   5 17.08  5 0.6951 0.3181       10.62   0.622       0.474 0.00435
#>        6  10  2.76  5 0.0000 0.1942        2.24   0.811       0.000 0.73670
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible
#>      0.5934       0.6826            0.853      FALSE
#>      0.2932       0.2106            0.507      FALSE
#>      0.9620       0.9716            0.972       TRUE
#>      0.5934       0.4516            0.753       TRUE
#>      0.0218       0.0594            0.198       TRUE
#>      0.8186       0.8151            0.906      FALSE
#>                                     admissibility_note note
#>  Post-check failed (negative variance or Heywood case)     
#>  Post-check failed (negative variance or Heywood case)     
#>                                                            
#>                                                            
#>                                                            
#>  Post-check failed (negative variance or Heywood case)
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
#>  cluster n_j chisq df rmsea  srmr chisq.swain c.swain rmsea.swain pvalue
#>        1   5 15.65  6 0.567 3.248        9.96   0.637       0.364 0.0158
#>        2  10  8.85  6 0.218 0.460        7.24   0.818       0.144 0.1822
#>        3  15  3.92  6 0.000 0.264        3.45   0.879       0.000 0.6873
#>        4  20 12.00  6 0.224 0.574       10.91   0.909       0.202 0.0621
#>        5   5 23.80  6 0.770 3.824       15.15   0.637       0.552 <0.001
#>        6  10  2.84  6 0.000 0.265        2.33   0.818       0.000 0.8284
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible
#>     0.05255       0.1262           0.2524       TRUE
#>     0.26025       0.2990           0.4271      FALSE
#>     0.76368       0.7511           0.8345       TRUE
#>     0.12411       0.0913           0.2283       TRUE
#>     0.00284       0.0191           0.0955       TRUE
#>     0.82842       0.8874           0.8874      FALSE
#>                                     admissibility_note note
#>                                                            
#>  Post-check failed (negative variance or Heywood case)     
#>                                                            
#>                                                            
#>                                                            
#>  Post-check failed (negative variance or Heywood case)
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
#>  cluster n_j chisq df  rmsea  srmr chisq.swain c.swain rmsea.swain pvalue
#>        1   5 18.64  9 0.4629 2.871       12.84   0.689       0.292 0.0284
#>        2  10 16.49  9 0.2884 0.404       13.92   0.844       0.234 0.0574
#>        3  15  9.04  9 0.0169 0.122        8.10   0.896       0.000 0.4337
#>        4  20  7.60  9 0.0000 0.221        7.01   0.922       0.000 0.5749
#>        5   5 20.76  9 0.5113 0.793       14.30   0.689       0.343 0.0137
#>        6  10  8.24  9 0.0000 0.128        6.96   0.844       0.000 0.5104
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>      0.0710        0.170            0.283       TRUE                        
#>      0.1147        0.125            0.250       TRUE                        
#>      0.6159        0.524            0.713       TRUE                        
#>      0.6159        0.636            0.713       TRUE                        
#>      0.0687        0.112            0.250       TRUE                        
#>      0.6159        0.642            0.713       TRUE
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
#>  cluster n_j chisq df rmsea  srmr chisq.swain c.swain rmsea.swain  pvalue
#>        1   5 20.82  2 1.372 5.066       12.13   0.583       1.007 < 0.001
#>        2  10 17.00  2 0.866 0.563       13.46   0.791       0.757 < 0.001
#>        3  15 11.84  2 0.573 0.252       10.20   0.861       0.523 0.00268
#>        4  20 13.07  2 0.526 0.599       11.71   0.896       0.493 0.00145
#>        5   5 25.23  2 1.524 3.480       14.70   0.583       1.127 < 0.001
#>        6  10  9.54  2 0.614 0.372        7.55   0.791       0.527 0.00846
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>     < 0.001      0.00232          0.00387       TRUE                        
#>     < 0.001      0.00120          0.00239       TRUE                        
#>     0.00335      0.00611          0.00763       TRUE                        
#>     0.00207      0.00287          0.00410       TRUE                        
#>     < 0.001      < 0.001          0.00191       TRUE                        
#>     0.00940      0.02290          0.02545       TRUE
```

This assumption does not really hold in our data:

``` r

# Only a couple of clusters with rmsea < 0.80
subset(homogeneity_results, rmsea.swain < 0.80)
#> <cluster_fit> 7 clusters, constraint = ''
#>  cluster n_j chisq df rmsea  srmr chisq.swain c.swain rmsea.swain  pvalue
#>        2  10 17.00  2 0.866 0.563       13.46   0.791       0.757 < 0.001
#>        3  15 11.84  2 0.573 0.252       10.20   0.861       0.523 0.00268
#>        4  20 13.07  2 0.526 0.599       11.71   0.896       0.493 0.00145
#>        6  10  9.54  2 0.614 0.372        7.55   0.791       0.527 0.00846
#>        7  15 18.73  2 0.747 0.476       16.12   0.861       0.686 < 0.001
#>        8  20 16.03  2 0.592 0.188       14.36   0.896       0.556 < 0.001
#>       10  10  7.93  2 0.544 0.228        6.27   0.791       0.462 0.01900
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>     < 0.001      0.00120          0.00239       TRUE                        
#>     0.00335      0.00611          0.00763       TRUE                        
#>     0.00207      0.00287          0.00410       TRUE                        
#>     0.00940      0.02290          0.02545       TRUE                        
#>     < 0.001      < 0.001          0.00158       TRUE                        
#>     < 0.001      < 0.001          0.00191       TRUE                        
#>     0.01900      0.04343          0.04343       TRUE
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

For constrained fits (`constraint != "none"`), the pooled degrees of
freedom are adjusted downward to account for parameters that were
estimated once in the pooled reference model and then reused across all
clusters. Specifically, `pooled_df = sum(cluster_df) - q`, where `q` is
the number of distinct within-level free parameters fixed to pooled
estimates (e.g., factor loadings under metric invariance). This
correction ensures the omnibus test reflects that those parameters were
not fixed constants but rather estimated from the data. The adjusted
`p.value` and `rmsea` are recomputed using the corrected degrees of
freedom. See the [technical
vignette](https://marklhc.github.io/clustinvar/articles/cluster-fit-details.md)
for details on the adjustment.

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
#>  cluster n_j chisq.scaled df.scaled rmsea.scaled chisq.scaling.factor
#>        1   5        0.682         2        0.000                0.464
#>        2  10        3.600         2        0.283                0.847
#>        3  15        0.663         2        0.000                0.455
#>        4  20           NA        NA           NA                   NA
#>        5   5       24.072         2        1.486                0.549
#>        6  10        0.445         2        0.000                1.118
#>  chisq.scaled.swain c.swain rmsea.scaled.swain pvalue.scaled pvalue.scaled.adj
#>               0.397   0.583              0.000         0.711             0.801
#>               2.849   0.791              0.206         0.165             0.298
#>               0.570   0.861              0.000         0.718             0.801
#>                  NA      NA                 NA            NA                NA
#>              14.029   0.583              1.097        <0.001            <0.001
#>               0.352   0.791              0.000         0.801             0.801
#>  pvalue.scaled.swain pvalue.scaled.swain.adj admissible
#>                0.820                 0.83856      FALSE
#>                0.241                 0.43319      FALSE
#>                0.752                 0.83856       TRUE
#>                   NA                      NA      FALSE
#>               <0.001                 0.00404      FALSE
#>                0.839                 0.83856      FALSE
#>                                     admissibility_note
#>  Post-check failed (negative variance or Heywood case)
#>  Post-check failed (negative variance or Heywood case)
#>                                                       
#>                                             Fit failed
#>  Post-check failed (negative variance or Heywood case)
#>  Post-check failed (negative variance or Heywood case)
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
- `df`: Total degrees of freedom (summed across clusters, adjusted
  downward by `n_constrained` for constrained fits)
- `scaling.factor`: Mean scaling factor across clusters
- `p.value`: Omnibus p-value
- `n_constrained`: Number of pooled parameters subtracted from df
  (stored as attribute; 0 for `"none"`)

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
