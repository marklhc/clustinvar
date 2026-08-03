# Example with Real Intensive Longitudinal Data

``` r

library(clustinvar)
library(lavaan)
#> This is lavaan 0.7-2
#> lavaan is FREE software! Please report any bugs.
```

``` r

westhoff_dat <- openesm::get_dataset("0008_westhoff")$data
# Drop rows with missing id
westhoff_dat <- westhoff_dat[!is.na(westhoff_dat$id), ]
# Rescale the items by dividing by 20 to bring them close to the 0-5 range
westhoff_dat[, c("depressed", "anxious", "stressed", "angry")] <-
  westhoff_dat[, c("depressed", "anxious", "stressed", "angry")] / 20
```

``` r

model <- '
  level: 1
    fw =~ depressed + anxious + stressed + angry
  level: 2
    depressed ~~ anxious + stressed + angry
    anxious ~~ stressed + angry
    stressed ~~ angry
'
fit <- cfa(model, data = westhoff_dat, cluster = "id", missing = "fiml", estimator = "MLR")
```

``` r

summary(fit, fit.measures = TRUE)
```

``` r

saveRDS(summary(fit, fit.measures = TRUE), "westhoff_fit_summary.rds")
```

    #> lavaan 0.7-2 ended normally after 2 iterations
    #> 
    #>   Estimator                                         ML
    #>   Optimization method                               EM
    #>   Number of model parameters                        22
    #> 
    #>                                                   Used       Total
    #>   Number of observations                         10932       11864
    #>   Number of clusters [id]                          113            
    #>   Number of missing patterns -- level 1              1            
    #> 
    #> Model Test User Model:
    #>                                               Standard      Scaled
    #>   Test Statistic                               208.850      49.720
    #>   Degrees of freedom                                 2           2
    #>   P-value (Chi-square)                           0.000       0.000
    #>   Scaling correction factor                                  4.200
    #>     Yuan-Bentler correction (Mplus variant)                       
    #> 
    #> Model Test Baseline Model:
    #> 
    #>   Test statistic                              6044.878    1248.442
    #>   Degrees of freedom                                12          12
    #>   P-value                                        0.000       0.000
    #>   Scaling correction factor                                  4.842
    #> 
    #> User Model versus Baseline Model:
    #> 
    #>   Comparative Fit Index (CFI)                    0.966       0.961
    #>   Tucker-Lewis Index (TLI)                       0.794       0.768
    #>                                                                   
    #>   Robust Comparative Fit Index (CFI)                         0.967
    #>   Robust Tucker-Lewis Index (TLI)                            0.799
    #> 
    #> Loglikelihood and Information Criteria:
    #> 
    #>   Loglikelihood user model (H0)             -52303.635  -52303.635
    #>   Scaling correction factor                                 10.747
    #>       for the MLR correction                                      
    #>   Loglikelihood unrestricted model (H1)     -52199.210  -52199.210
    #>   Scaling correction factor                                 10.201
    #>       for the MLR correction                                      
    #>                                                                   
    #>   Akaike (AIC)                              104651.270  104651.270
    #>   Bayesian (BIC)                            104811.858  104811.858
    #>   Sample-size adjusted Bayesian (SABIC)     104741.945  104741.945
    #> 
    #> Root Mean Square Error of Approximation:
    #> 
    #>   RMSEA                                          0.097       0.047
    #>   90 Percent confidence interval - lower         0.086       0.041
    #>   90 Percent confidence interval - upper         0.109       0.052
    #>   P-value H_0: RMSEA <= 0.050                    0.000       0.829
    #>   P-value H_0: RMSEA >= 0.080                    0.995       0.000
    #>                                                                   
    #>   Robust RMSEA                                               0.096
    #>   90 Percent confidence interval - lower                     0.074
    #>   90 Percent confidence interval - upper                     0.120
    #>   P-value H_0: Robust RMSEA <= 0.050                         0.000
    #>   P-value H_0: Robust RMSEA >= 0.080                         0.885
    #> 
    #> Standardized Root Mean Square Residual (corr metric):
    #> 
    #>   SRMR (within covariance matrix)                0.032       0.032
    #>   SRMR (between covariance matrix)               0.001       0.001
    #> 
    #> Goodness of Fit Index:
    #> 
    #>   Goodness of Fit Index (GFI)                    0.991            
    #>   90 Percent confidence interval - lower         0.988            
    #>   90 Percent confidence interval - upper         0.993            
    #>                                                                   
    #>   Robust GFI                                                 0.991
    #>   90 Percent confidence interval - lower                     0.986
    #>   90 Percent confidence interval - upper                     0.995
    #> 
    #> Level-specific Fit Measures (other level saturated):
    #> 
    #>                                                 Within     Between
    #>   Test statistic                               208.854       0.000
    #>   Degrees of freedom                                 2           0
    #>   P-value                                        0.000          NA
    #>   Test statistic (scaled)                       49.739       0.000
    #>   Degrees of freedom (scaled)                        2           0
    #>   P-value (scaled)                               0.000          NA
    #>   Comparative Fit Index (CFI)                    0.964       1.000
    #>   Tucker-Lewis Index (TLI)                       0.891       1.000
    #>   RMSEA                                          0.097       0.000
    #>   Robust Comparative Fit Index (CFI)             0.965          NA
    #>   Robust Tucker-Lewis Index (TLI)                0.894          NA
    #>   Robust RMSEA                                   0.096       0.000
    #>   SRMR                                           0.032       0.000
    #> 
    #> Parameter Estimates:
    #> 
    #>   Standard errors                             Sandwich
    #>   Information bread                           Observed
    #>   Observed information based on                Hessian
    #> 
    #> 
    #> Level 1 [within]:
    #> 
    #> Latent Variables:
    #>                    Estimate  Std.Err  z-value  P(>|z|)
    #>   fw =~                                               
    #>     depressed         1.000                           
    #>     anxious           1.358    0.125   10.851    0.000
    #>     stressed          1.685    0.171    9.832    0.000
    #>     angry             0.707    0.066   10.692    0.000
    #> 
    #> Variances:
    #>                    Estimate  Std.Err  z-value  P(>|z|)
    #>    .depressed         0.506    0.048   10.628    0.000
    #>    .anxious           0.353    0.031   11.539    0.000
    #>    .stressed          0.694    0.051   13.658    0.000
    #>    .angry             0.374    0.040    9.281    0.000
    #>     fw                0.169    0.027    6.283    0.000
    #> 
    #> 
    #> Level 2 [id]:
    #> 
    #> Covariances:
    #>                    Estimate  Std.Err  z-value  P(>|z|)
    #>  .depressed ~~                                        
    #>    .anxious           0.409    0.093    4.423    0.000
    #>    .stressed          0.472    0.113    4.192    0.000
    #>    .angry             0.226    0.044    5.178    0.000
    #>  .anxious ~~                                          
    #>    .stressed          0.451    0.083    5.434    0.000
    #>    .angry             0.234    0.049    4.811    0.000
    #>  .stressed ~~                                         
    #>    .angry             0.243    0.041    5.872    0.000
    #> 
    #> Intercepts:
    #>                    Estimate  Std.Err  z-value  P(>|z|)
    #>    .depressed         0.773    0.079    9.835    0.000
    #>    .anxious           0.661    0.065   10.209    0.000
    #>    .stressed          1.281    0.081   15.903    0.000
    #>    .angry             0.360    0.039    9.253    0.000
    #> 
    #> Variances:
    #>                    Estimate  Std.Err  z-value  P(>|z|)
    #>    .depressed         0.691    0.148    4.681    0.000
    #>    .anxious           0.467    0.098    4.741    0.000
    #>    .stressed          0.722    0.113    6.397    0.000
    #>    .angry             0.166    0.032    5.147    0.000

### Configural Invariance (No Constraints)

By default, the Swain correction for small sample is applied to the
chi-square statistic.

``` r

config_results <- cluster_fit(
  fit,
  fit_measures = c("chisq.scaled", "rmsea.robust", "cfi.robust", "srmr"),
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE
)

head(config_results)
```

``` r

saveRDS(config_results, "westhoff_config_results.rds")
```

    #> <cluster_fit> 6 clusters, constraint = 'none'
    #>  cluster n_j chisq.scaled.swain rmsea.robust.swain cfi.robust   srmr df.scaled
    #>        1 105               1.45             0.0000      1.000 0.0291         2
    #>        2 105               1.99             0.0000      0.947 0.0418         2
    #>        3 105               5.17             0.2063      0.994 0.0227         2
    #>        4 105               6.01             0.1150      0.952 0.0431         2
    #>        5 105               9.75             0.0497      0.828 0.1296         2
    #>        6 105               7.95             0.2052      0.738 0.0578         2
    #>  chisq.scaling.factor c.swain pvalue.scaled.swain pvalue.scaled.swain.adj
    #>                 0.973    0.98             0.48529                  0.6231
    #>                 1.257    0.98             0.36937                  0.5091
    #>                 0.473    0.98             0.07538                  0.1600
    #>                 1.257    0.98             0.04962                  0.1147
    #>                 3.869    0.98             0.00764                  0.0318
    #>                 0.734    0.98             0.01876                  0.0610
    #>                             note
    #>                                 
    #>                                 
    #>                                 
    #>                                 
    #>                                 
    #>  FIML: Fallback to Expected Info

You can check cluster 6, which has problem with the scaled chi-square
statistic with observed information, but the scaled chi-square statistic
with expected information is fine.

``` r

config_fit_6 <- cfa(
    " fw =~ depressed + anxious + stressed + angry ",
    data = subset(lavInspect(fit, "data"), lavInspect(fit, "cluster.idx") == 6),
    missing = "fiml",
    estimator = "MLR",
    se = "none"
)
config_fit_6
```

``` r

config_fit_6 <- cfa(
    " fw =~ depressed + anxious + stressed + angry ",
    data = subset(lavInspect(fit, "data"), lavInspect(fit, "cluster.idx") == 6),
    missing = "fiml",
    estimator = "MLR",
    information = "expected",
    se = "none"
)
config_fit_6
```

``` r

pool_cluster_chisq(config_results)
#> Pooled chi-square(208) = 704, p = <0.001, RMSEA = 0.0142
#>  n_clusters chisq.scaled.swain  df scaling.factor p.value  rmsea n_total
#>         104                704 208           1.06  <0.001 0.0142   10919
```
