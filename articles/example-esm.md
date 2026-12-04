# Example with Real Intensive Longitudinal Data

``` r

library(clustinvar)
library(lavaan)
#> This is lavaan 0.7-3
#> lavaan is FREE software! Please report any bugs.
library(sirt)
#> - sirt 4.2-133 (2025-09-27 12:57:51)
```

This vignette displays archived outputs from an earlier package version.
The unevaluated fitting chunks show how to rerun the analysis; current
estimates, degrees of freedom, and diagnostics may differ from the
archived results.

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

The Swain correction is applied to chi-square and RMSEA columns by
default. For robust fits it is a heuristic extension, not a general
calibration.

``` r

config_results <- cluster_fit(
  fit,
  fit_measures = c("chisq.scaled", "rmsea.robust", "cfi.robust", "srmr"),
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE,
  likelihood = "normal"
)

head(config_results)
```

``` r

saveRDS(config_results, "westhoff_config_results.rds")
```

    #> <cluster_fit> 6 clusters, constraint = 'none'
    #>  cluster n_j chisq.scaled.swain rmsea.robust.swain cfi.robust   srmr df.scaled
    #>        1 105               1.45                  0          1 0.0291         2
    #>        2 105               1.99                  0      0.947 0.0418         2
    #>        3 105               5.17              0.206      0.994 0.0227         2
    #>        4 105               6.01              0.115      0.952 0.0431         2
    #>        5 105               9.75             0.0497      0.828   0.13         2
    #>        6 105               7.95              0.205      0.738 0.0578         2
    #>  chisq.scaling.factor c.swain pvalue.scaled.swain pvalue.scaled.swain.adj
    #>                 0.973    0.98             0.48529                  0.6231
    #>                  1.26    0.98             0.36937                  0.5091
    #>                 0.473    0.98             0.07538                  0.1600
    #>                  1.26    0.98             0.04962                  0.1147
    #>                  3.87    0.98             0.00764                  0.0318
    #>                 0.734    0.98             0.01876                  0.0610
    #>  admissible admissibility_note                            note
    #>        TRUE                                                   
    #>        TRUE                                                   
    #>        TRUE                                                   
    #>        TRUE                                                   
    #>        TRUE                                                   
    #>        TRUE                    FIML: Fallback to Expected Info

In the archived MLR analysis, the sixth internal cluster (person
`60256`) had an unavailable scaled chi-square with observed information
but a finite statistic with expected information.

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

Before inspecting individual clusters, we can summarize their usable
statistics with a pooled chi-square. A small p-value is evidence against
the joint fit null for the contributing clusters under an approximate
reference distribution; it does not identify which clusters misfit or
prove that the model fits any particular cluster.

``` r

pool_cluster_chisq(config_results)
#> Pooled chi-square(208) = 704, p = <0.001, RMSEA (scaled statistic) = 0.151
#>  n_clusters chisq.scaled.swain  df scaling.factor p.value rmsea n_total
#>         104                704 208           1.06  <0.001 0.151   10919
#> 
#> Pooled from `chisq.scaled.swain`.
```

Here are clusters with the largest corrected chi-square statistics and
small BH-adjusted per-cluster p-values. Adjustment assumes valid input
p-values and does not make approximate tests exact:

``` r

subset(
    config_results[order(config_results$chisq.scaled.swain, decreasing = TRUE), , drop = FALSE],
    pvalue.scaled.swain.adj < 0.05
)
#> <cluster_fit> 31 clusters, constraint = 'none'
#>  cluster n_j chisq.scaled.swain rmsea.robust.swain cfi.robust   srmr df.scaled
#>       98 105                469               10.2      0.345 0.0798         2
#>       67 105                225               2.63      0.676  0.105         2
#>       44 105                124                  1      0.253  0.194         2
#>       17 105               77.8              0.902      0.403  0.125         2
#>      110 105               65.5               0.88      0.187  0.123         2
#>       33 105               49.1              0.576      0.632  0.114         2
#>       23 105               33.5              0.772      0.885 0.0581         2
#>       15 105               23.7              0.359      0.849 0.0758         2
#>       77 105               23.1              0.232       0.85 0.0798         2
#>       18 105               22.9              0.304      0.688  0.108         2
#>       46 105               19.1              0.428      0.754 0.0695         2
#>       11 105               18.8              0.372      0.859  0.057         2
#>       89 105               17.7              0.207      0.763 0.0857         2
#>       30 105               17.4              0.323      0.836 0.0895         2
#>      109 105               16.2              0.391      0.959 0.0395         2
#>       56 105               16.1              0.491      0.825 0.0448         2
#>       38 105               15.5              0.373      0.771 0.0643         2
#>       70 105               14.7              0.369      0.868 0.0669         2
#>       19 105               13.6              0.204      0.954 0.0641         2
#>       45 105               13.3              0.415      0.937 0.0399         2
#>        9 105               12.9              0.387      0.922 0.0452         2
#>       74 104               11.5              0.228      0.927 0.0642         2
#>       22 105               11.4              0.481          1 0.0354         2
#>       58 105               10.4              0.259      0.876 0.0498         2
#>        5 105               9.75             0.0497      0.828   0.13         2
#>       78 105               9.07              0.196      0.857 0.0747         2
#>       79 105               9.06              0.139      0.868 0.0696         2
#>       55 105               9.03              0.195      0.917 0.0658         2
#>       62 105               8.97              0.194      0.858  0.063         2
#>       35 105               8.89              0.171      0.958 0.0553         2
#>       29 105               8.79              0.218      0.868 0.0507         2
#>  chisq.scaling.factor c.swain pvalue.scaled.swain pvalue.scaled.swain.adj
#>                0.0215    0.98             < 0.001                 < 0.001
#>                 0.155    0.98             < 0.001                 < 0.001
#>                 0.582    0.98             < 0.001                 < 0.001
#>                 0.451    0.98             < 0.001                 < 0.001
#>                 0.398    0.98             < 0.001                 < 0.001
#>                 0.686    0.98             < 0.001                 < 0.001
#>                 0.263    0.98             < 0.001                 < 0.001
#>                 0.816    0.98             < 0.001                 < 0.001
#>                  1.74    0.98             < 0.001                 < 0.001
#>                  1.07    0.98             < 0.001                 < 0.001
#>                 0.473    0.98             < 0.001                 < 0.001
#>                 0.607    0.98             < 0.001                 < 0.001
#>                  1.62    0.98             < 0.001                 0.00114
#>                 0.729    0.98             < 0.001                 0.00123
#>                 0.475    0.98             < 0.001                 0.00204
#>                 0.307    0.98             < 0.001                 0.00204
#>                 0.499    0.98             < 0.001                 0.00258
#>                 0.479    0.98             < 0.001                 0.00378
#>                  1.27    0.98             0.00111                 0.00610
#>                 0.348    0.98             0.00131                 0.00681
#>                 0.384    0.98             0.00162                 0.00800
#>                 0.895    0.98             0.00325                 0.01501
#>                 0.225    0.98             0.00332                 0.01501
#>                 0.646    0.98             0.00551                 0.02386
#>                  3.87    0.98             0.00764                 0.03179
#>                   0.9    0.98             0.01074                 0.04054
#>                  1.49    0.98             0.01079                 0.04054
#>                 0.901    0.98             0.01097                 0.04054
#>                 0.906    0.98             0.01130                 0.04054
#>                  1.09    0.98             0.01173                 0.04068
#>                 0.734    0.98             0.01231                 0.04129
#>  admissible                                    admissibility_note
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>       FALSE Post-check failed (negative variance or Heywood case)
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>       FALSE Post-check failed (negative variance or Heywood case)
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>        TRUE                                                      
#>                             note
#>                                 
#>                                 
#>                                 
#>  FIML: Fallback to Expected Info
#>  FIML: Fallback to Expected Info
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>  FIML: Fallback to Expected Info
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#>                                 
#> 
```

As one can see, the one-factor model does not fit well for many
clusters/participants.

### Sensitivity Check with Person-Level Corrections

All results so far come from the two-level MLR model. As a sensitivity
check, we can also fit a separate single-level model to each person and
correct each person’s chi-square for small samples. This does not
replace the multilevel analysis; it asks whether the same substantive
conclusion holds when each person is analyzed on their own.

Each person contributes relatively few occasions, and the items are not
perfectly normal, so the usual maximum-likelihood chi-square can be too
large. The Satorra–Bentler correction rescales it to account for the
non-normality of the item distributions, and the Swain correction adds a
further small-sample adjustment. We compute both after fitting with
FIML, following Savalei and Rosseel (2022, Equations 30, 35–37, and 39,
[doi:10.1080/10705511.2021.1877548](https://doi.org/10.1080/10705511.2021.1877548)).
The `test = "fiml.sb"` option uses structured expected information and a
saturated-model covariance matrix. It is the expected-information
Yuan–Bentler correction, which agrees with the usual Satorra–Bentler
correction on complete data when the information options match. Lavaan
can compute a FIML Yuan–Bentler correction with `test = "yuan.bentler"`
and explicit information options, but its default FIML settings differ.
One caveat from the authors’ Table 6 is that this expected-information
version is derived for complete data or data missing completely at
random, so it is an approximation under more general missingness. A
small calibration study in `data-raw/sim_fiml_sb_missing.R` illustrates
the distinction: under MCAR the corrected statistic rejects at close to
the nominal rate while the uncorrected one over-rejects, and under MAR
the corrected rate drifts upward. Combining the correction with Swain is
an empirical extension, and neither correction accounts for serial
dependence across occasions.

Using the Westhoff data prepared above, we fit the same one-factor model
separately for each participant, without requiring the loadings to be
equal across participants. No multilevel refit is needed. The two
pooling calls show how much difference the Swain adjustment makes on top
of the Satorra–Bentler correction.

``` r

local_fits <- cluster_fit(
  westhoff_dat,
  cluster = "id",
  model = "fw =~ depressed + anxious + stressed + angry",
  test = "fiml.sb",
  swain_correction = TRUE
)
pool_cluster_chisq(local_fits, chisq_col = "chisq.sb.fiml", use_swain = FALSE)
pool_cluster_chisq(local_fits, chisq_col = "chisq.sb.fiml", use_swain = TRUE)
```

For participant `60256`, who had data on 104 occasions, the chi-square
decreased from 5.95 before correction to 3.97 with Satorra–Bentler and
3.89 with both corrections (all with $`df=2`$).

``` r

local_fits[
  local_fits$cluster == 60256,
  c("n_j", "df", "chisq", "chisq.sb.fiml", "chisq.sb.fiml.swain")
]
```

In this dataset, whenever an item was missing on an occasion, all four
items were missing. There were no partial responses for FIML to use.
Within each participant, FIML therefore reduces to analyzing the
occasions that were fully observed, and the correction is effectively
the complete-data Satorra–Bentler correction applied to those occasions.
Because the missingness never varies within an occasion, this dataset
does not exercise the correction’s FIML-specific machinery; it is still
a useful check on the non-normality adjustment and on the per-person
sample sizes.

With lavaan 0.7-3, we obtained a finite statistic after both corrections
for 103 of the 113 participants. Only 88 of those 103 also had
admissible fits: a finite chi-square does not mean the fitted model
passed all its checks. Seven of the 110 fits that converged did not pass
the additional optimizer or gradient checks needed to compute the
correction.

Summing the 103 finite person-level statistics (including fits flagged
as inadmissible) gives $`\chi^2=510`$ without Swain and $`\chi^2=499`$
with it, both with $`df=206`$ and $`N=9{,}961`$ retained observations.
The pooled RMSEA is .124 without Swain and .121 with it; it uses the
package’s usual pooled formula, which treats each contributing person as
a group, and it is computed from the mean-scaled statistic, so it is a
scaled-statistic RMSEA rather than lavaan’s robust RMSEA. Per-person
RMSEA values, by contrast, are computed within each person using that
person’s own sample size.

Two cautions apply to these pooled numbers. First, the occasions within
a participant are ordered over time and are not independent, whereas the
pooled statistic treats the per-person statistics as independent. The
nominal p-value and the RMSEA therefore describe the observed misfit
rather than a calibrated test: serial dependence would make the
effective information smaller than the nominal reference assumes.
Second, the archived multilevel MLR pool is a different analysis. It
used the two-level model, a different correction, and a different cohort
(113 participants and $`N=10{,}919`$, giving $`\chi^2=704`$ with
$`df=208`$ and RMSEA .151), whereas the SB-FIML pool uses the 103
participants with a finite correction. The two pooled results are best
read side by side as descriptive sensitivity checks, not as a formal
comparison of corrections. Because the pooled SB-FIML statistic is a
simple sum of person statistics, its p-value is a nominal reference tail
area, not a calibrated test of joint configural fit or of invariance
across people.

## Cluster Fit with Full Constraints

This archived MLR example describes fit when reference covariance
parameters are reused across persons. Its pooled result is descriptive,
not a validated joint robust invariance test.

``` r

within_cluster_fit <- cluster_fit(
  fit,
  fit_measures = c("chisq.scaled", "rmsea.robust", "cfi.robust", "srmr"),
  constraint = "all",
  check.gradient = FALSE,
  warn = FALSE,
  likelihood = "normal"
)

head(within_cluster_fit)
```

``` r

saveRDS(within_cluster_fit, "westhoff_within_cluster_fit.rds")
```

    #> <cluster_fit> 6 clusters, constraint = 'all'
    #>  cluster n_j chisq.scaled.swain rmsea.robust.swain cfi.robust  srmr df.scaled
    #>        1 105               12.6                  0      0.718 0.207        10
    #>        2 105                106              0.115          0  41.3        10
    #>        3 105                141               0.32          0 0.339        10
    #>        4 105                100              0.217          0 0.345        10
    #>        5 105               34.5                  0     0.0317 0.508        10
    #>        6 105               22.7                  0          0 0.605        10
    #>  chisq.scaling.factor c.swain pvalue.scaled.swain pvalue.scaled.swain.adj
    #>                  1.94   0.986              0.2479                  0.2524
    #>                  4.43   0.986              <0.001                  <0.001
    #>                   1.2   0.986              <0.001                  <0.001
    #>                  1.68   0.986              <0.001                  <0.001
    #>                  5.42   0.986              <0.001                  <0.001
    #>                  3.17   0.986              0.0121                  0.0137
    #>  admissible admissibility_note note
    #>        TRUE                        
    #>        TRUE                        
    #>        TRUE                        
    #>        TRUE                        
    #>        TRUE                        
    #>        TRUE

The plotted `rmsea.robust.swain` values are per-cluster robust Swain
approximations. The default pooled `rmsea` from scaled statistics is
scaled RMSEA, not pooled `rmsea.robust`. The optional pooled robust
indices, including experimental `rmsea.robust.swain` and
`cfi.robust.swain`, are unavailable for FIML.

``` r

pool_cluster_chisq(
  config_results,
  fit_indices = "rmsea.robust",
  use_swain = FALSE
)
```

``` r

pool_cluster_chisq(within_cluster_fit)
#> Pooled chi-square(1102) = 7376, p = <0.001 [nominal p-value; approximate reference with reused estimates], RMSEA (scaled statistic) = 0.234
#>  n_clusters chisq.scaled.swain   df scaling.factor p.value rmsea n_total
#>         111               7380 1100           3.63  <0.001 0.234   11654
#> 
#> Pooled from `chisq.scaled.swain`.
#> 
#> The initial fitted cohort or contributing IDs are unavailable; alignment with the reference cannot be verified.
```

``` r

# Plot the distribution of RMSEA across clusters
hist(within_cluster_fit$rmsea.robust.swain, main = "Distribution of RMSEA across clusters", xlab = "RMSEA", breaks = 41)
```

![](example-esm_files/figure-html/unnamed-chunk-15-1.png)

The archived results suggest heterogeneous fit across participants.
Inspect the diagnostic columns before interpreting clusters with
unavailable statistics.

## Alignment Optimization

Alignment optimization (Asparouhov & Muthén, 2014) provides an
alternative to traditional invariance testing by estimating
group-specific factor means and variances under approximate invariance.
Unlike stepwise constraint testing, it does not require full metric or
scalar invariance — it simply searches for the optimal alignment of
loadings and intercepts across groups.

Here we use
[`sirt::invariance.alignment`](https://rdrr.io/pkg/sirt/man/invariance.alignment.html)
on admissible per-cluster fits with corrected RMSEA at or below 0.06.
This selects clusters by approximate fit; excluded clusters need
individual inspection.

``` r

config_results2 <- cluster_fit(
  fit,
  fit_measures = c("chisq.scaled", "rmsea.robust", "cfi.robust", "srmr"),
  constraint = "none",
  check.gradient = FALSE,
  warn = FALSE,
  likelihood = "normal",
  return_lavaan = TRUE
)
```

``` r

saveRDS(config_results2, "westhoff_config_results2.rds")
```

``` r

good_clusters <- filter_clusters(config_results2, rmsea_cutoff = .06)$cluster
#> filter_clusters: 37 of 113 clusters retained
#>   - 25 dropped for inadmissibility
#>   - 51 dropped for RMSEA > 0.060 (rmsea.robust.swain)

message(
  "Using ", length(good_clusters),
  " of ", nrow(config_results2),
   " clusters (corrected RMSEA <= 0.06)"
)
#> Using 37 of 113 clusters (corrected RMSEA <= 0.06)

fits <- cluster_lavaan_fits(config_results2)
items <- c("depressed", "anxious", "stressed", "angry")
G <- length(good_clusters)

lambda <- matrix(NA_real_, nrow = G, ncol = 4)
nu     <- matrix(NA_real_, nrow = G, ncol = 4)
psi    <- rep(NA_real_, G)

rownames(lambda) <- good_clusters
rownames(nu)     <- good_clusters
colnames(lambda) <- items
colnames(nu)     <- items

for (i in seq_along(good_clusters)) {
  cl   <- good_clusters[i]
  fit_i <- fits[[as.character(cl)]]
  pa <- parameterEstimates(fit_i)

  psi_row <- pa[pa$lhs == "fw" & pa$op == "~~" & pa$rhs == "fw", ]
  if (psi_row$est[[1]] < 0) {
    warning("Negative latent variance for cluster ", cl, ": ", psi_row$est[[1]])
    next
  }
  psi[i] <- psi_row$est[[1]]

  for (j in seq_along(items)) {
    row <- pa[pa$lhs == "fw" & pa$op == "=~" & pa$rhs == items[j], ]
    lambda[i, j] <- row$est[[1]]
  }

  for (j in seq_along(items)) {
    row <- pa[pa$lhs == items[j] & pa$op == "~1" & pa$rhs == "", ]
    nu[i, j] <- row$est[[1]]
  }
}

# Standardize marker-identified loadings to unit factor variance for alignment.
lambda_std <- lambda * sqrt(psi)

alignment <- invariance.alignment(lambda = lambda_std, nu = nu, meth = 3)

summary(alignment)
#> -----------------------------------------------------------------
#> sirt 4.2-133 (2025-09-27 12:57:51) 
#> R version 4.6.2 (2026-10-29) x86_64, linux-gnu | nodename=runnervm5g69j | login=unknown 
#> 
#> Call:
#> invariance.alignment(lambda = lambda_std, nu = nu, meth = 3)
#> 
#> Date of Analysis: 2026-12-04 03:24:36.845953 
#> Time difference of 58.64067 secs
#> Computation Time: 58.64067 
#> 
#> -----------------------------------------------------------------
#> Optimization Function Value = 4.176 
#> Optimizer = optim 
#> Fixed = TRUE 
#> Converged = TRUE 
#> Alignment Power Values = 0.5 0.5 
#> Alignment Scale Values = 1 1 
#> Epsilon Value = 0.001 
#> Optimization method meth = 3 
#> -----------------------------------------------------------------
#> Number of items per group
#>   1   2   5  10  12  13  31  32  34  37  39  41  42  49  50  51  53  54  57  60 
#>   4   4   4   4   4   4   4   4   4   4   4   4   4   4   4   4   4   4   4   4 
#>  64  65  66  68  71  76  80  83  86  88  95  97  99 100 107 111 112 
#>   4   4   4   4   4   4   4   4   4   4   4   4   4   4   4   4   4 
#> -----------------------------------------------------------------
#> Effect Sizes of Approximate Invariance 
#>        loadings intercepts
#> R2        0.829      0.892
#> sqrtU2    0.414      0.329
#> rbar      0.339      0.457
#> -----------------------------------------------------------------
#> Group Means and Standard Deviations (center=FALSE)
#>     alpha0  psi0
#> 1    0.000 1.000
#> 2    0.032 0.439
#> 5    0.609 1.741
#> 10   0.193 0.965
#> 12   1.130 0.773
#> 13   0.406 0.775
#> 31   0.965 0.593
#> 32   1.483 1.068
#> 34  -0.059 0.259
#> 37   0.958 1.028
#> 39  -0.108 0.674
#> 41   2.563 1.201
#> 42   0.845 1.635
#> 49   0.450 0.902
#> 50   0.068 0.795
#> 51   1.158 1.863
#> 53  -0.043 0.893
#> 54   1.732 1.283
#> 57  -0.032 0.494
#> 60   1.755 1.628
#> 64   1.402 0.454
#> 65   1.349 0.737
#> 66  -0.135 0.390
#> 68   1.428 1.213
#> 71   3.033 1.221
#> 76   0.880 0.489
#> 80   0.805 1.248
#> 83   0.685 0.541
#> 86   1.467 1.037
#> 88   0.986 1.401
#> 95   0.732 0.721
#> 97  -0.117 0.693
#> 99   0.076 1.140
#> 100  0.106 0.910
#> 107  1.057 1.052
#> 111  0.557 0.512
#> 112  0.464 0.600
#> -----------------------------------------------------------------
#> Summary Aligned Item Parameters Lambda 
#>           Med.lambda M.lambda SD.lambda Min.lambda Max.lambda
#> depressed      0.535    0.622     0.426      0.060      1.693
#> anxious        0.734    0.623     0.272     -0.068      1.127
#> stressed       0.832    0.781     0.137      0.202      0.850
#> angry          0.283    0.332     0.241     -0.047      0.825
#> -----------------------------------------------------------------
#> Summary Aligned Item Parameters Nu 
#>           Med.nu  M.nu SD.nu Min.nu Max.nu
#> depressed  0.226 0.365 0.413 -0.140  1.728
#> anxious    0.141 0.147 0.325 -0.784  1.046
#> stressed   0.634 0.679 0.599 -0.445  2.208
#> angry      0.050 0.111 0.236 -0.252  0.937
#> -----------------------------------------------------------------
#> Aligned Lambda Parameters 
#>     depressed anxious stressed  angry
#> 1       0.087   0.300    0.850  0.231
#> 2       1.112   0.220    0.834  0.013
#> 5       0.123   0.626    0.849  0.098
#> 10      0.100   0.357    0.841  0.483
#> 12      0.923   0.854    0.806  0.550
#> 13      1.101   0.855    0.722  0.616
#> 31      1.125   0.747    0.803  0.797
#> 32      0.535   0.874    0.565  0.453
#> 34      1.117   0.737    0.202  0.410
#> 37      1.139   0.734    0.827  0.255
#> 39      0.713   0.450    0.836  0.355
#> 41      0.677   0.606    0.842  0.329
#> 42      0.222   0.855    0.832  0.053
#> 49      0.562   0.301    0.832  0.691
#> 50      0.278   0.779    0.838  0.364
#> 51      0.123   0.522    0.846  0.016
#> 53      0.079   0.383    0.846  0.013
#> 54      0.469   0.236    0.849  0.160
#> 57      0.315   0.372    0.850  0.164
#> 60      0.157   0.861    0.829  0.268
#> 64      0.701   0.687    0.834  0.614
#> 65      0.803   1.127    0.806  0.272
#> 66      0.387   0.861    0.427  0.564
#> 68      0.309   0.831    0.839  0.256
#> 71      0.520   1.014    0.818  0.270
#> 76      0.639   0.850    0.811  0.721
#> 80      0.909   0.721    0.818  0.825
#> 83      1.447  -0.068    0.817  0.023
#> 86      0.821   0.781    0.816  0.671
#> 88      0.364   0.402    0.840  0.472
#> 95      1.693   0.750    0.560 -0.047
#> 97      0.060   0.410    0.846  0.117
#> 99      0.407   0.743    0.844  0.042
#> 100     0.357   0.317    0.847  0.310
#> 107     0.792   0.876    0.618  0.283
#> 111     0.504   0.230    0.843  0.368
#> 112     1.359   0.866    0.797  0.213
#> -----------------------------------------------------------------
#> Aligned Nu Parameters 
#>     depressed anxious stressed  angry
#> 1       0.717   0.405    0.578  0.230
#> 2       0.181   0.160    0.483  0.014
#> 5       0.051  -0.100    0.072  0.011
#> 10      0.153   0.147    0.502  0.160
#> 12      0.327   0.423    0.887  0.027
#> 13      0.455   0.239    0.745  0.045
#> 31      0.540   0.679    1.837  0.073
#> 32      1.085   0.062    0.980  0.056
#> 34      0.275   0.117    0.686  0.077
#> 37      0.068   0.141    0.926  0.269
#> 39      0.273   0.147    0.432  0.118
#> 41     -0.086  -0.135   -0.329 -0.044
#> 42      0.146  -0.291    0.029 -0.013
#> 49      0.452   0.178    0.738 -0.011
#> 50      0.193   0.187    0.336  0.119
#> 51     -0.023  -0.171   -0.395  0.029
#> 53      0.065   0.141    0.735  0.050
#> 54     -0.140  -0.127    0.327  0.012
#> 57      0.326   0.198    0.435  0.038
#> 60      1.180  -0.784   -0.445  0.479
#> 64      0.961   0.683    1.015  0.651
#> 65      0.860   0.545    1.466  0.937
#> 66      0.042   0.101    0.132  0.126
#> 68     -0.037  -0.081    0.710 -0.238
#> 71      1.728  -0.526    0.176 -0.129
#> 76      0.852   0.535    0.633  0.616
#> 80     -0.097   0.074    1.389 -0.199
#> 83      0.567   0.113    0.875  0.026
#> 86      0.066   0.105    0.634  0.228
#> 88      0.219   0.058    0.137 -0.252
#> 95      0.443   1.046    1.519  0.261
#> 97      0.070   0.156    0.564  0.073
#> 99      0.470   0.168    0.356  0.028
#> 100     0.126   0.134    1.264  0.070
#> 107     0.043   0.120    2.208  0.143
#> 111     0.226   0.296    1.707  0.015
#> 112     0.724   0.309    0.795  0.018
#> -----------------------------------------------------------------
#> Summary Absolute Residuals Loadings Lambda 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   0.003   0.063   0.173   0.217   0.311   1.070 
#> -----------------------------------------------------------------
#> Summary Absolute Residuals Intercepts Nu 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   0.000   0.071   0.181   0.283   0.372   1.528

# Aligned group-level factor variances (psi_g) and means (alpha_g)
alignment$pars$psi0
#>  [1] 1.0000000 0.4392777 1.7408403 0.9647656 0.7732680 0.7752045 0.5931354
#>  [8] 1.0675186 0.2585397 1.0283750 0.6743758 1.2005214 1.6354706 0.9023042
#> [15] 0.7951863 1.8631407 0.8926971 1.2833526 0.4938707 1.6283116 0.4543313
#> [22] 0.7373963 0.3896965 1.2133065 1.2212107 0.4894656 1.2482150 0.5405809
#> [29] 1.0372411 1.4006144 0.7210068 0.6931845 1.1404090 0.9100796 1.0517255
#> [36] 0.5115617 0.6000297
alignment$pars$alpha0
#>  [1]  0.00000000  0.03194045  0.60881693  0.19295254  1.12968181  0.40611908
#>  [7]  0.96480208  1.48314693 -0.05943897  0.95829546 -0.10801061  2.56293221
#> [13]  0.84474248  0.44959545  0.06841310  1.15815627 -0.04253271  1.73212180
#> [19] -0.03185903  1.75500311  1.40231681  1.34894703 -0.13510391  1.42757038
#> [25]  3.03272608  0.88004744  0.80488806  0.68455798  1.46728375  0.98577515
#> [31]  0.73200658 -0.11691479  0.07561832  0.10553352  1.05738660  0.55705634
#> [37]  0.46351880
```

The alignment output provides: - **`psi0`** — aligned group-specific
factor variances on the alignment scale. - **`alpha0`** — estimated
group-specific factor means (location parameters). - **Aligned loadings
and intercepts** — available as `alignment$lambda.aligned` and
`alignment$nu.aligned`, representing the best-compromise parameter
values across groups under approximate invariance.

Clusters excluded by admissibility or the RMSEA threshold warrant
individual inspection. Because this filter uses observed fit, the
alignment describes the selected subset and should not be generalized
automatically to all participants. It also does not recompute the
adjusted p-values already stored in `config_results2`.

The person-level likelihood treats observations within a person
according to the fitted model’s dependence assumptions. MLR handles
certain distributional departures; it is not a general correction for
serial dependence.
