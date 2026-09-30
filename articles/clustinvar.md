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

The chi-square statistics are based on the Wishart (N−1) reference
distribution by default, which is the appropriate null for a single
cluster’s covariance matrix. Use `likelihood = "normal"` in
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
to switch to the standard N-based values.

For robust (MLR) references, the per-cluster *robust* chi-square
(`chisq.scaled`) under the Wishart likelihood is an approximation
(within a few percent of a genuine
`cfa(estimator = "MLR", likelihood = "wishart")` fit), because each
per-cluster fit is a single-level ML model inheriting the reference’s
robust test. The *unscaled* (N−1) chi-square and the Swain-corrected
values are exact and are the recommended basis for invariance testing.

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
#> <cluster_fit> 6 clusters, constraint = 'none', likelihood = wishart (N-1)
#>  cluster n_j  chisq df rmsea   cfi   srmr chisq.swain c.swain rmsea.swain
#>        1   5  0.253  2 0.000 1.000 0.0708       0.121   0.478      0.0000
#>        2  10  2.744  2 0.203 0.932 0.1122       2.108   0.768      0.0775
#>        3  15  0.281  2 0.000 1.000 0.0142       0.239   0.851      0.0000
#>        4  20  1.002  2 0.000 1.000 0.0669       0.892   0.890      0.0000
#>        5   5 10.564  2 1.035 0.000 0.2180       5.055   0.478      0.6179
#>        6  10  0.448  2 0.000 1.000 0.0621       0.344   0.768      0.0000
#>   pvalue pvalue.adj pvalue.swain pvalue.swain.adj admissible
#>  0.88120     0.8812       0.9413            0.941      FALSE
#>  0.25359     0.5045       0.3485            0.666      FALSE
#>  0.86885     0.8812       0.8872            0.941       TRUE
#>  0.60584     0.8655       0.6401            0.914      FALSE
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
#> <cluster_fit> 6 clusters, constraint = 'loadings', likelihood = wishart (N-1)
#>  cluster n_j chisq df rmsea   srmr chisq.swain c.swain rmsea.swain pvalue
#>        1   5  4.00  5 0.000 0.2425       2.112   0.528       0.000 0.5489
#>        2  10  7.92  5 0.255 0.3962       6.258   0.790       0.167 0.1607
#>        3  15  0.94  5 0.000 0.0823       0.813   0.865       0.000 0.9673
#>        4  20  4.95  5 0.000 0.1228       4.455   0.901       0.000 0.4224
#>        5   5 13.66  5 0.658 0.3181       7.209   0.528       0.332 0.0179
#>        6  10  2.49  5 0.000 0.1942       1.964   0.790       0.000 0.7787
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
#> <cluster_fit> 6 clusters, constraint = 'lv.variances', likelihood = wishart (N-1)
#>  cluster n_j chisq df rmsea  srmr chisq.swain c.swain rmsea.swain pvalue
#>        1   5 12.52  6 0.521 3.248        6.83   0.546      0.1864 0.0513
#>        2  10  7.97  6 0.191 0.460        6.36   0.798      0.0814 0.2407
#>        3  15  3.66  6 0.000 0.264        3.19   0.870      0.0000 0.7226
#>        4  20 11.40  6 0.218 0.574       10.31   0.904      0.1944 0.0769
#>        5   5 19.04  6 0.737 3.824       10.39   0.546      0.4279 0.0041
#>        6  10  2.56  6 0.000 0.265        2.04   0.798      0.0000 0.8620
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible
#>      0.1537        0.336            0.549       TRUE
#>      0.3438        0.384            0.549      FALSE
#>      0.8029        0.785            0.873       TRUE
#>      0.1537        0.112            0.281       TRUE
#>      0.0205        0.109            0.281       TRUE
#>      0.8620        0.916            0.916      FALSE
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
#> <cluster_fit> 6 clusters, constraint = 'residuals', likelihood = wishart (N-1)
#>  cluster n_j chisq df rmsea  srmr chisq.swain c.swain rmsea.swain pvalue
#>        1   5 14.91  9 0.405 2.871        9.11   0.611      0.0563 0.0933
#>        2  10 14.84  9 0.268 0.404       12.27   0.827      0.2011 0.0954
#>        3  15  8.44  9 0.000 0.122        7.50   0.889      0.0000 0.4909
#>        4  20  7.22  9 0.000 0.221        6.63   0.918      0.0000 0.6142
#>        5   5 16.61  9 0.460 0.793       10.15   0.611      0.1788 0.0552
#>        6  10  7.41  9 0.000 0.128        6.13   0.827      0.0000 0.5941
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>       0.179        0.427            0.711       TRUE                        
#>       0.179        0.198            0.496       TRUE                        
#>       0.682        0.585            0.802       TRUE                        
#>       0.682        0.676            0.802       TRUE                        
#>       0.179        0.338            0.677       TRUE                        
#>       0.682        0.727            0.802       TRUE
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
#> <cluster_fit> 6 clusters, constraint = 'all', likelihood = wishart (N-1)
#>  cluster n_j chisq df rmsea  srmr chisq.swain c.swain rmsea.swain  pvalue
#>        1   5 16.65  2 1.353 5.066        7.97   0.478       0.864 < 0.001
#>        2  10 15.30  2 0.860 0.563       11.76   0.768       0.736 < 0.001
#>        3  15 11.05  2 0.569 0.252        9.41   0.851       0.514 0.00398
#>        4  20 12.42  2 0.524 0.599       11.05   0.890       0.488 0.00201
#>        5   5 20.18  2 1.507 3.480        9.66   0.478       0.978 < 0.001
#>        6  10  8.59  2 0.605 0.372        6.60   0.768       0.505 0.01364
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>     < 0.001      0.01861          0.02326       TRUE                        
#>     < 0.001      0.00280          0.00700       TRUE                        
#>     0.00497      0.00906          0.01295       TRUE                        
#>     0.00287      0.00398          0.00796       TRUE                        
#>     < 0.001      0.00800          0.01295       TRUE                        
#>     0.01515      0.03691          0.04101       TRUE
```

This assumption does not really hold in our data:

``` r

# Only a couple of clusters with rmsea < 0.80
subset(homogeneity_results, rmsea.swain < 0.80)
#> 
#>  cluster n_j chisq df rmsea  srmr chisq.swain c.swain rmsea.swain  pvalue
#>        2  10 15.30  2 0.860 0.563       11.76   0.768       0.736 < 0.001
#>        3  15 11.05  2 0.569 0.252        9.41   0.851       0.514 0.00398
#>        4  20 12.42  2 0.524 0.599       11.05   0.890       0.488 0.00201
#>        6  10  8.59  2 0.605 0.372        6.60   0.768       0.505 0.01364
#>        7  15 17.48  2 0.744 0.476       14.87   0.851       0.678 < 0.001
#>        8  20 15.23  2 0.590 0.188       13.56   0.890       0.551 < 0.001
#>       10  10  7.13  2 0.534 0.228        5.48   0.768       0.440 0.02824
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>     < 0.001      0.00280          0.00700       TRUE                        
#>     0.00497      0.00906          0.01295       TRUE                        
#>     0.00287      0.00398          0.00796       TRUE                        
#>     0.01515      0.03691          0.04101       TRUE                        
#>     < 0.001      < 0.001          0.00294       TRUE                        
#>     < 0.001      0.00114          0.00379       TRUE                        
#>     0.02824      0.06456          0.06456       TRUE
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
#> Pooled chi-square(20) = 28.8, p = 0.0926, RMSEA = 0.0646
#>  n_clusters chisq.swain df scaling.factor p.value  rmsea n_total
#>          10        28.8 20             NA  0.0926 0.0646     115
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
#> <cluster_fit> 6 clusters, constraint = 'none', likelihood = wishart (N-1)
#>  cluster n_j chisq.scaled df.scaled rmsea.scaled chisq.scaling.factor
#>        1   5        0.545         2        0.000                0.464
#>        2  10        3.240         2        0.262                0.847
#>        3  15        0.618         2        0.000                0.455
#>        4  20           NA        NA           NA                   NA
#>        5   5       19.258         2        1.469                0.549
#>        6  10        0.400         2        0.000                1.118
#>  chisq.scaled.swain c.swain rmsea.scaled.swain pvalue.scaled pvalue.scaled.adj
#>               0.261   0.478              0.000         0.761             0.819
#>               2.489   0.768              0.165         0.198             0.356
#>               0.526   0.851              0.000         0.734             0.819
#>                  NA      NA                 NA            NA                NA
#>               9.214   0.478              0.950        <0.001            <0.001
#>               0.308   0.768              0.000         0.819             0.819
#>  pvalue.scaled.swain pvalue.scaled.swain.adj admissible
#>              0.87769                  0.8777      FALSE
#>              0.28812                  0.5186      FALSE
#>              0.76865                  0.8777       TRUE
#>                   NA                      NA      FALSE
#>              0.00998                  0.0353      FALSE
#>              0.85743                  0.8777      FALSE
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
#> Pooled chi-square(18) = 39.1, p = 0.00275, RMSEA = 0.154
#>  n_clusters chisq.scaled.swain df scaling.factor p.value rmsea n_total
#>           9               39.1 18          0.712 0.00275 0.154      95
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
