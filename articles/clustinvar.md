# Cluster-Level Measurement Invariance with clustinvar

## Introduction

Multilevel confirmatory factor analysis (MCFA) is a common approach for
evaluating measurement invariance across clusters (e.g., schools,
clinics, time points). MCFA provides an overall test of fit, but that
test does not show whether the model fits each cluster well. Pooled
covariance information can obscure cluster differences, so examining
cluster-specific results can be useful.

This vignette focuses on two functions for evaluating cluster-specific
fit with an MCFA reference:

- [`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md):
  Fits the same MCFA model separately within each cluster, supporting
  five constraint levels: configural (`"none"`), metric (`"loadings"`),
  equal latent variances + loadings (`"lv.variances"`), equal
  residual/unique variances + loadings (`"residuals"`), and homogeneity
  of implied covariance (`"all"`).
- [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md):
  Combines usable per-cluster chi-square statistics into an omnibus
  summary for standard and robust (e.g., MLR/Yuan-Bentler) estimators.

For configural, metric, or scalar invariance without an MCFA reference,
see the [metric and scalar invariance
vignette](https://marklhc.github.io/clustinvar/articles/metric-scalar-invariance.md),
which uses
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
to fit clusters separately.

Because cluster sizes can be small,
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
adds Swain-corrected chi-square, p-value, and RMSEA columns by default.
Optional pooled CFI/TLI can also use separately corrected target and
baseline statistics. Swain correction is an approximation, including for
robust tests.

For continuous ML models, the default Wishart convention uses unbiased
sample covariances and an N−1 chi-square multiplier. Use
`likelihood = "normal"` to switch to the N-based convention. The
chi-square reference distribution remains approximate in finite samples.

Robust fits inherit estimator, test, and information settings from the
reference model. Their results may differ from a fresh lavaan call using
different information defaults. Swain correction is a small-sample
approximation, including for unscaled tests.

Use `clusters` in
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md),
[`pool_cluster_mi()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_mi.md),
or
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
to select cluster IDs from an existing result. IDs are matched exactly,
not treated as row numbers. Pooling may use fewer clusters than
requested when statistics or modification indices are unavailable.
Selection does not refit the reference model; constrained subset pooling
retains the original reference estimates and df adjustment.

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
#> lavaan 0.7-3 ended normally after 18 iterations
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
#>  cluster n_j chisq df rmsea   cfi   srmr baseline.chisq baseline.df chisq.swain
#>        1   5 0.253  2     0     1 0.0708           4.94           6       0.121
#>        2  10  2.74  2 0.203 0.932  0.112             17           6        2.11
#>        3  15 0.281  2     0     1 0.0142           31.3           6       0.239
#>        4  20    NA NA    NA    NA     NA             NA          NA          NA
#>        5   5  10.6  2  1.03     0  0.218           13.7           6        5.05
#>        6  10 0.448  2     0     1 0.0621           13.6           6       0.344
#>  c.swain rmsea.swain  pvalue pvalue.adj pvalue.swain pvalue.swain.adj
#>    0.478           0 0.88120     0.8812       0.9413            0.941
#>    0.768      0.0775 0.25359     0.4541       0.3485            0.599
#>    0.851           0 0.86885     0.8812       0.8872            0.941
#>       NA          NA      NA         NA           NA               NA
#>    0.478       0.618 0.00508     0.0229       0.0799            0.181
#>    0.768           0 0.79936     0.8812       0.8419            0.941
#>  admissible                                    admissibility_note
#>       FALSE Post-check failed (negative variance or Heywood case)
#>       FALSE Post-check failed (negative variance or Heywood case)
#>        TRUE                                                      
#>       FALSE                                            Fit failed
#>       FALSE Post-check failed (negative variance or Heywood case)
#>       FALSE Post-check failed (negative variance or Heywood case)
#>                                                                        note
#>                                                                            
#>                                                                            
#>                                                                            
#>  Fit failed, did not converge, or produced an invalid robust scaling factor
#>                                                                            
#> 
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
#>        1   5     4  5     0  0.242        2.11   0.528           0 0.5489
#>        2  10  7.92  5 0.255  0.396        6.26    0.79       0.167 0.1607
#>        3  15  0.94  5     0 0.0823       0.813   0.865           0 0.9673
#>        4  20  4.95  5     0  0.123        4.46   0.901           0 0.4224
#>        5   5  13.7  5 0.658  0.318        7.21   0.528       0.332 0.0179
#>        6  10  2.49  5     0  0.194        1.96    0.79           0 0.7787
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
#>  cluster n_j chisq df rmsea  srmr chisq.swain c.swain rmsea.swain  pvalue
#>        1   5  11.8  6 0.492   2.6        6.44   0.546       0.136 0.06656
#>        2  10  7.92  6 0.189 0.404        6.32   0.798      0.0773 0.24390
#>        3  15  4.29  6     0 0.281        3.73    0.87           0 0.63741
#>        4  20  10.9  6 0.208 0.539         9.9   0.904       0.185 0.09001
#>        5   5  18.6  6 0.724  3.03        10.1   0.546       0.415 0.00496
#>        6  10  2.49  6     0 0.213        1.99   0.798           0 0.86942
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible
#>      0.1664        0.376            0.554       TRUE
#>      0.3484        0.388            0.554      FALSE
#>      0.7082        0.713            0.824       TRUE
#>      0.1800        0.129            0.322       TRUE
#>      0.0248        0.119            0.322       TRUE
#>      0.8694        0.921            0.921      FALSE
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
#>        1   5  14.2  9 0.382  2.45        8.71   0.611           0 0.1138
#>        2  10  14.9  9 0.271 0.381        12.4   0.827       0.204 0.0925
#>        3  15  8.38  9     0 0.114        7.45   0.889           0 0.4966
#>        4  20  7.57  9     0 0.217        6.95   0.918           0 0.5780
#>        5   5  16.2  9 0.446 0.711        9.87   0.611       0.156 0.0638
#>        6  10  7.15  9     0 0.128        5.92   0.827           0 0.6211
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>       0.197        0.465            0.744       TRUE                        
#>       0.197        0.194            0.484       TRUE                        
#>       0.621        0.591            0.744       TRUE                        
#>       0.621        0.642            0.744       TRUE                        
#>       0.197        0.361            0.722       TRUE                        
#>       0.621        0.748            0.748       TRUE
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
#>  cluster n_j chisq df rmsea  srmr chisq.swain c.swain rmsea.swain pvalue
#>        1   5  15.4 10 0.368     4         9.9   0.642           0 0.1173
#>        2  10  15.2 10  0.24 0.479        12.8   0.841       0.175 0.1259
#>        3  15  11.8 10 0.113 0.274        10.6   0.898      0.0636 0.3006
#>        4  20  12.2 10 0.108 0.554        11.3   0.925      0.0827 0.2704
#>        5   5    19 10 0.475  2.73        12.2   0.642       0.234 0.0401
#>        6  10  7.95 10     0 0.295        6.69   0.841           0 0.6334
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>       0.210        0.449            0.562       TRUE                        
#>       0.210        0.238            0.544       TRUE                        
#>       0.376        0.392            0.560       TRUE                        
#>       0.376        0.335            0.558       TRUE                        
#>       0.201        0.272            0.544       TRUE                        
#>       0.633        0.755            0.755       TRUE
```

Inspect clusters with comparatively small corrected RMSEA:

``` r

subset(homogeneity_results, rmsea.swain < 0.08)
#> <cluster_fit> 4 clusters, constraint = 'all', likelihood = wishart (N-1)
#>  cluster n_j chisq df rmsea  srmr chisq.swain c.swain rmsea.swain pvalue
#>        1   5  15.4 10 0.368     4         9.9   0.642           0  0.117
#>        3  15  11.8 10 0.113 0.274        10.6   0.898      0.0636  0.301
#>        6  10  7.95 10     0 0.295        6.69   0.841           0  0.633
#>       10  10  9.22 10     0  0.26        7.75   0.841           0  0.512
#>  pvalue.adj pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>       0.210        0.449            0.562       TRUE                        
#>       0.376        0.392            0.560       TRUE                        
#>       0.633        0.755            0.755       TRUE                        
#>       0.568        0.653            0.726       TRUE
```

## Step 3: Pool Chi-Square Statistics

For robust estimators such as MLR, per-cluster chi-square statistics are
scaled.
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
handles both scaled and unscaled cases.

### Unscaled Estimator Example

If you used a standard maximum likelihood estimator, pooling is
straightforward:

``` r

pool_cluster_chisq(config_results)
#> Pooled chi-square(18) = 27.9, p = 0.0641, RMSEA = 0.24
#>  n_clusters chisq.swain df scaling.factor p.value rmsea n_total
#>           9        27.9 18             NA  0.0641  0.24      95
#> 
#> Pooled from `chisq.swain`.
```

The result includes pooled RMSEA, a summary of approximate misfit across
clusters. Lower values indicate closer fit. It is calculated from the
pooled chi-square and degrees of freedom, accounting for the number of
clusters, rather than by averaging cluster-specific RMSEA values.
Inspect individual clusters too, because a single summary cannot show
where misfit occurs.

The pooled chi-square is a sum of cluster discrepancies, not a test that
a model fits every cluster or a measure of average fit. Only clusters
with usable statistics contribute; admissibility alone does not
determine inclusion.

To select cluster IDs, pass `clusters` directly. The request is applied
before statistic-validity checks, so the actual contributing set may be
smaller:

``` r

pool_cluster_chisq(config_results, clusters = c(1, 3, 5))
filter_clusters(config_results, clusters = c(1, 3, 5), admissible = FALSE)
```

For constrained fits (`constraint != "none"`), pooled degrees of freedom
subtract the number of reused reference parameters. This is the
package’s df adjustment, not a guarantee that the pooled p-value is
calibrated. Treat constrained pooled RMSEA as descriptive, since the
reference estimates are held fixed in the cluster fits. See the
[technical
vignette](https://marklhc.github.io/clustinvar/articles/cluster-fit-details.md)
for details.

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
#>    appear to be positive definite! The smallest eigenvalue (= -3.179462e-15) 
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
#>        1   5        0.985         2            0                0.257
#>        2  10         4.06         2        0.338                0.676
#>        3  15        0.718         2            0                0.392
#>        4  20           NA        NA           NA                   NA
#>        5   5           34         2            2                0.311
#>        6  10          0.5         2            0                0.896
#>  chisq.scaled.swain c.swain rmsea.scaled.swain pvalue.scaled pvalue.scaled.adj
#>               0.471   0.478                  0         0.611             0.779
#>                3.12   0.768              0.249         0.131             0.237
#>               0.611   0.851                  0         0.698             0.779
#>                  NA      NA                 NA            NA                NA
#>                16.2   0.478               1.33        <0.001            <0.001
#>               0.384   0.768                  0         0.779             0.779
#>  pvalue.scaled.swain pvalue.scaled.swain.adj admissible
#>                0.790                 0.82530      FALSE
#>                0.210                 0.37863      FALSE
#>                0.737                 0.82530       TRUE
#>                   NA                      NA      FALSE
#>               <0.001                 0.00209      FALSE
#>                0.825                 0.82530      FALSE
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

# Pool the scaled chi-squares
omnibus_result <- pool_cluster_chisq(scaled_results)
print(omnibus_result)
#> Pooled chi-square(18) = 52, p = <0.001, RMSEA (scaled statistic) = 0.445
#>  n_clusters chisq.scaled.swain df scaling.factor p.value rmsea n_total
#>           9                 52 18          0.536  <0.001 0.445      95
#> 
#> Pooled from `chisq.scaled.swain`.
```

The output includes:

- `n_clusters`: Number of valid clusters used in pooling
- `chisq.scaled.swain`: Pooled scaled chi-square statistic with Swain
  correction (the default)
- `df`: Total degrees of freedom (summed across clusters, adjusted
  downward by `n_constrained` for constrained fits)
- `scaling.factor`: Degrees-of-freedom-weighted mean scaling factor
- `p.value`: Omnibus p-value
- `n_constrained`: Number of pooled parameters subtracted from df
  (stored as attribute; 0 for `"none"`)

The adjusted p-value is approximate. With robust estimators, ordinary
cluster tests and Swain-corrected statistics do not by themselves
provide general calibration. The optional pooled `rmsea.robust`,
`cfi.robust`, and `tli.robust` indices have narrower support; in
particular, they are unavailable for FIML or when a Swain-corrected
statistic is selected. Experimental `rmsea.robust.swain` and
`cfi.robust.swain` can be requested separately for eligible Swain pools.
See the technical vignette for eligibility.

This scaled reconstruction does not apply to MLMV or MLMVS. For eligible
separate-cluster fits with those estimators, see the approximate
`cluster_invariance()$configural_test` and, for MLMVS only, the
experimental Satterthwaite pooling option in the [metric and scalar
invariance
vignette](https://marklhc.github.io/clustinvar/articles/metric-scalar-invariance.md).

### FIML with Missing Data

For continuous data with missing values, `cluster_fit(test = "fiml.sb")`
adds a Satorra–Bentler FIML statistic without replacing the raw ML
results. For configural fits,
`pool_cluster_chisq(..., chisq_col = "chisq.sb.fiml")` sums the
corrected statistics. The pooled p-value is a nominal reference tail
area, not a calibrated joint test. Pooling is unavailable if the cluster
fits reuse estimated reference parameters. See the [ESM
vignette](https://marklhc.github.io/clustinvar/articles/example-esm.md)
for a worked example and missing-data caveats.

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
