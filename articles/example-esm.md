# Example with Real Intensive Longitudinal Data

``` r

library(clustinvar)
library(lavaan)
library(sirt)
```

This vignette uses an experience-sampling dataset in which 113
participants (the “clusters”) answered four affect items—depressed,
anxious, stressed, angry—at repeated occasions. Cluster-specific fit
assesses how well a one-factor model of negative affect fits each
participant.

The data come from [OpenESM dataset 0008 (Westhoff et al.), version
2.0.0](https://doi.org/10.5281/zenodo.21997291), licensed under [CC BY
4.0](https://creativecommons.org/licenses/by/4.0/).

## Fit the two-level MLR reference model

The four items are rescaled by dividing by 20 to bring them close to the
0–5 range. For the fixed-covariance analysis below, we fit a two-level
CFA with MLR and FIML: a within-person negative-affect factor at Level
1, with freely covarying item-specific random intercepts at Level 2.

``` r

westhoff_dat <- read.csv("westhoff-affect.csv.gz")
westhoff_dat <- westhoff_dat[!is.na(westhoff_dat$id), ]
items <- c("depressed", "anxious", "stressed", "angry")
westhoff_dat[items] <- westhoff_dat[items] / 20
table(items_observed = rowSums(!is.na(westhoff_dat[items])))
#> items_observed
#>     0     4 
#>   932 10932
```

*lavaan* drops occasions with no answers to any of the four items. It
also flags two participants whose `anxious` item has no within-person
variance.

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
fit_summary <- summary(fit, fit.measures = TRUE)
```

    #> lavaan 0.7-3 ended normally after 1 iteration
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
    #>   Test Statistic                               208.854      49.738
    #>   Degrees of freedom                                 2           2
    #>   P-value (Chi-square)                           0.000       0.000
    #>   Scaling correction factor                                  4.199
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
    #>   Loglikelihood user model (H0)             -52303.637  -52303.637
    #>   Scaling correction factor                                 10.747
    #>       for the MLR correction                                      
    #>   Loglikelihood unrestricted model (H1)     -52199.210  -52199.210
    #>   Scaling correction factor                                 10.201
    #>       for the MLR correction                                      
    #>                                                                   
    #>   Akaike (AIC)                              104651.275  104651.275
    #>   Bayesian (BIC)                            104811.862  104811.862
    #>   Sample-size adjusted Bayesian (SABIC)     104741.949  104741.949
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
    #>   SRMR (between covariance matrix)               0.000       0.000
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
    #>   Test statistic (scaled)                       49.738       0.000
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
    #>    .anxious           0.409    0.093    4.422    0.000
    #>    .stressed          0.472    0.113    4.189    0.000
    #>    .angry             0.225    0.044    5.174    0.000
    #>  .anxious ~~                                          
    #>    .stressed          0.451    0.083    5.436    0.000
    #>    .angry             0.234    0.049    4.808    0.000
    #>  .stressed ~~                                         
    #>    .angry             0.243    0.041    5.870    0.000
    #> 
    #> Intercepts:
    #>                    Estimate  Std.Err  z-value  P(>|z|)
    #>    .depressed         0.773    0.079    9.835    0.000
    #>    .anxious           0.661    0.065   10.209    0.000
    #>    .stressed          1.281    0.081   15.903    0.000
    #>    .angry             0.360    0.039    9.252    0.000
    #> 
    #> Variances:
    #>                    Estimate  Std.Err  z-value  P(>|z|)
    #>    .depressed         0.690    0.148    4.674    0.000
    #>    .anxious           0.467    0.098    4.743    0.000
    #>    .stressed          0.722    0.113    6.390    0.000
    #>    .angry             0.166    0.032    5.141    0.000

## Configural fit across participants with MLM

Fit the one-factor model independently within each participant using MLM
(Satorra–Bentler scaling) and listwise deletion. Each occasion has
either all four responses or none, so listwise deletion retains every
occasion with any item response. The Swain correction is applied by
default; its use with robust fit indices is exploratory.

``` r

config_results <- cluster_fit(
  westhoff_dat,
  cluster = "id",
  model = "fw =~ depressed + anxious + stressed + angry",
  fit_measures = c("chisq.scaled", "rmsea.robust", "cfi.robust", "srmr"),
  estimator = "MLM",
  missing = "listwise",
  likelihood = "normal",
  check.gradient = FALSE,
  warn = FALSE,
  return_lavaan = TRUE
)
```

``` r

head(config_results[c(
  "cluster", "n_j", "chisq.scaled", "chisq.scaled.swain", "df.scaled",
  "rmsea.robust.swain", "admissible", "note"
)])
#> <cluster_fit> 6 clusters, constraint = 'none', likelihood = normal
#>  cluster n_j chisq.scaled chisq.scaled.swain df.scaled rmsea.robust.swain
#>    59986  99         1.32                1.3         2                  0
#>    59992  96         2.55               2.49         2             0.0507
#>    60079 101         2.35                2.3         2             0.0485
#>    60195  96         3.25               3.18         2             0.0687
#>    60199 100         4.83               4.73         2              0.148
#>    60252 101         4.56               4.47         2              0.321
#>  admissible note
#>        TRUE     
#>        TRUE     
#>        TRUE     
#>        TRUE     
#>        TRUE     
#>        TRUE     
#> 
#>   (lavaan objects stored; access via attr(x, 'lavaan_fits') or cluster_lavaan_fits(x))
```

### Pool the per-participant statistics

The pooled statistics summarize misfit across contributing participants.
The *p*-values are nominal because these analyses do not account for
serial dependence across occasions.

``` r

pool_cluster_chisq(
  config_results, chisq_col = "chisq.scaled", use_swain = FALSE,
  fit_indices = "rmsea.robust"
)
#> Pooled chi-square(216) = 502, p = <0.001, RMSEA (scaled statistic) = 0.117, rmsea.robust = 0.145
#>  n_clusters chisq.scaled  df scaling.factor p.value rmsea n_total rmsea.robust
#>         108          502 216           1.54  <0.001 0.117   10455        0.145
#> 
#> Pooled from `chisq.scaled`.
pool_cluster_chisq(
  config_results, chisq_col = "chisq.scaled", use_swain = TRUE,
  fit_indices = "rmsea.robust.swain"
)
#> Pooled chi-square(216) = 492, p = <0.001, RMSEA (scaled statistic) = 0.115, rmsea.robust.swain = 0.142
#>  n_clusters chisq.scaled.swain  df scaling.factor p.value rmsea n_total
#>         108                492 216           1.54  <0.001 0.115   10455
#>  rmsea.robust.swain
#>               0.142
#> 
#> Pooled from `chisq.scaled.swain`.
```

Both pools use the same 108 participants and indicate substantial misfit
for the one-factor model. The default `rmsea` is computed from the
pooled scaled chi-square. The optional `rmsea.robust` and experimental
`rmsea.robust.swain` instead use cluster-specific scaling factors to
adjust the raw discrepancies for mean bias.

Here are the clusters with the largest corrected chi-square statistics
and BH-adjusted per-cluster *p*-values \< .05. The adjustment assumes
valid input p-values and does not make approximate tests exact:

``` r

flagged <- subset(config_results, pvalue.scaled.swain.adj < 0.05)
head(flagged[order(flagged$chisq.scaled.swain, decreasing = TRUE), c(
  "cluster", "chisq.scaled.swain", "pvalue.scaled.swain.adj", "admissible"
)])
#> <cluster_fit> 6 clusters, constraint = 'none', likelihood = normal
#>  cluster chisq.scaled.swain pvalue.scaled.swain.adj admissible
#>    63502               59.9                 < 0.001       TRUE
#>    62357               30.6                 < 0.001       TRUE
#>    60880                 23                 < 0.001       TRUE
#>    70200               20.6                 < 0.001       TRUE
#>    73481               17.3                 0.00384       TRUE
#>    68710               16.1                 0.00571       TRUE
#> 
#>   (lavaan objects stored; access via attr(x, 'lavaan_fits') or cluster_lavaan_fits(x))
```

The per-cluster results flag possible misfit for 9 participants.

## Fit with covariance parameters fixed to the MLR reference

`constraint = "all"` holds the covariance parameters from the two-level
MLR reference fixed for each participant (see the [technical
vignette](https://marklhc.github.io/clustinvar/articles/cluster-fit-details.md)).
The pooled result is descriptive because it reuses the estimated
reference parameters.

``` r

within_cluster_fit <- cluster_fit(
  fit,
  fit_measures = c("chisq.scaled", "rmsea.robust", "cfi.robust", "srmr"),
  constraint = "all",
  check.gradient = FALSE,
  warn = FALSE,
  likelihood = "normal"
)
```

``` r

head(within_cluster_fit[c(
  "cluster", "n_j", "chisq.scaled.swain", "df.scaled",
  "rmsea.robust.swain", "admissible", "note"
)])
#> <cluster_fit> 6 clusters, constraint = 'all', likelihood = normal
#>  cluster n_j chisq.scaled.swain df.scaled rmsea.robust.swain admissible note
#>    59986  99               12.6        10              0.071       TRUE     
#>    59992  96                105        10              0.663       TRUE     
#>    60195  96                141        10              0.405       TRUE     
#>    60199 100               99.9        10              0.389       TRUE     
#>    60252 101               34.5        10              0.363       TRUE     
#>    60256 104               22.7        10              0.196       TRUE
```

The plot shows per-participant robust Swain RMSEA approximations. For
this constrained FIML analysis, the pool reports scaled-statistic RMSEA;
the optional pooled robust indices are unavailable.

``` r

pool_cluster_chisq(within_cluster_fit, chisq_col = "chisq.scaled", use_swain = TRUE)
#> Pooled chi-square(1102) = 7367, p = <0.001 [nominal p-value; approximate reference with reused estimates], RMSEA (scaled statistic) = 0.242
#>  n_clusters chisq.scaled.swain   df scaling.factor p.value rmsea n_total
#>         111               7370 1100           3.63  <0.001 0.242   10743
#> 
#> Pooled from `chisq.scaled.swain`.
#> 
#> Pooling a selected subset (omnibus) with reused reference estimates retains the original n_constrained adjustment; inference is approximate because the reference was not refitted to the contributing clusters.
```

``` r

# Plot the distribution of RMSEA across clusters
hist(within_cluster_fit$rmsea.robust.swain, main = "Distribution of RMSEA across clusters", xlab = "RMSEA", breaks = 41)
```

![](example-esm_files/figure-html/unnamed-chunk-5-1.png)

The results suggest heterogeneous fit across participants. Inspect the
diagnostic columns before interpreting clusters with unavailable
statistics.

## Alignment optimization

Alignment optimization (Asparouhov & Muthén, 2014) provides an
alternative to traditional invariance testing by estimating
group-specific factor means and standard deviations under approximate
invariance. Unlike stepwise constraint testing, it does not require full
metric or scalar invariance—it simply searches for the optimal alignment
of loadings and intercepts across groups.

We will reuse the MLM fits and apply
[`sirt::invariance.alignment`](https://rdrr.io/pkg/sirt/man/invariance.alignment.html)
to admissible fits with `rmsea.robust.swain` at or below 0.08. The
covariance-only fits supply the loadings. With the configural factor
mean set to zero, the intercepts are the item means of the occasions
retained in each fit.

``` r

rmsea_cutoff <- .08
alignment_results <- subset(
  filter_clusters(config_results, verbose = FALSE),
  rmsea.robust.swain <= rmsea_cutoff
)
good_clusters <- alignment_results$cluster

message(
  "Using ", length(good_clusters),
  " of ", nrow(config_results),
  " clusters (robust Swain RMSEA <= ", rmsea_cutoff, ")"
)
#> Using 46 of 113 clusters (robust Swain RMSEA <= 0.08)

fits <- cluster_lavaan_fits(alignment_results)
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

  nu[i, ] <- colMeans(lavInspect(fit_i, "data")[, items, drop = FALSE])
}

# Standardize marker-identified loadings to unit factor variance for alignment.
lambda_std <- lambda * sqrt(psi)

alignment <- invariance.alignment(
  lambda = lambda_std, nu = nu, meth = 3,
  control = list(maxit = 600L, factr = 1e9),
  eps_grid = c(0, -1, -2, -3)
)
stopifnot("Alignment optimizer did not converge" = isTRUE(alignment$res_optim$converged))

summary(alignment)
#> -----------------------------------------------------------------
#> sirt 4.2-133 (2025-09-27 12:57:51) 
#> R version 4.6.2 (2026-10-29) x86_64, linux-gnu | nodename=runnervm5g69j | login=unknown 
#> 
#> Call:
#> invariance.alignment(lambda = lambda_std, nu = nu, meth = 3, 
#>     eps_grid = c(0, -1, -2, -3), control = list(maxit = 600L, 
#>         factr = 1e+09))
#> 
#> Date of Analysis: 2026-12-06 12:27:00.645654 
#> Time difference of 1.314883 mins
#> Computation Time: 1.314883 
#> 
#> -----------------------------------------------------------------
#> Optimization Function Value = 4.289 
#> Optimizer = optim 
#> Fixed = TRUE 
#> Converged = TRUE 
#> Alignment Power Values = 0.5 0.5 
#> Alignment Scale Values = 1 1 
#> Epsilon Value = 0.001 
#> Optimization method meth = 3 
#> -----------------------------------------------------------------
#> Number of items per group
#> 59986 59992 60079 60195 60260 60447 60554 60667 61360 61616 61694 62358 62566 
#>     4     4     4     4     4     4     4     4     4     4     4     4     4 
#> 62847 62849 62854 62864 63284 63302 68178 68209 68212 68986 69806 69813 70198 
#>     4     4     4     4     4     4     4     4     4     4     4     4     4 
#> 70230 70234 70417 70419 70783 71175 72262 72401 72669 72671 72848 72941 72943 
#>     4     4     4     4     4     4     4     4     4     4     4     4     4 
#> 72965 73170 73196 73501 73503 73607 73623 
#>     4     4     4     4     4     4     4 
#> -----------------------------------------------------------------
#> Effect Sizes of Approximate Invariance 
#>        loadings intercepts
#> R2        0.810      0.869
#> sqrtU2    0.435      0.362
#> rbar      0.297      0.482
#> -----------------------------------------------------------------
#> Group Means and Standard Deviations (center=FALSE)
#>       alpha0  psi0
#> 59986  0.000 1.000
#> 59992  0.046 0.442
#> 60079 -0.049 0.783
#> 60195  0.912 1.217
#> 60260  1.139 0.767
#> 60447  0.240 0.969
#> 60554  0.424 0.750
#> 60667 -0.083 0.491
#> 61360 -0.102 0.178
#> 61616  0.947 0.596
#> 61694  1.073 0.759
#> 62358 -0.029 0.260
#> 62566  0.982 1.035
#> 62847 -0.054 0.676
#> 62849  2.606 1.206
#> 62854  0.875 1.635
#> 62864  0.513 0.906
#> 63284  1.430 1.875
#> 63302  0.103 0.798
#> 68178  1.563 1.291
#> 68209 -0.153 0.165
#> 68212  0.095 0.496
#> 68986  0.811 1.252
#> 69806 -0.091 0.336
#> 69813  1.464 1.218
#> 70198  0.911 0.489
#> 70230  1.785 1.627
#> 70234  1.453 0.455
#> 70417  0.774 0.636
#> 70419  3.049 1.218
#> 70783  1.366 0.735
#> 71175  0.665 0.543
#> 72262  1.494 1.040
#> 72401  0.492 1.522
#> 72669 -0.064 0.696
#> 72671  0.126 0.913
#> 72848  1.102 1.406
#> 72941  0.120 1.146
#> 72943  1.103 1.074
#> 72965  0.976 0.487
#> 73170  0.486 0.594
#> 73196  0.273 0.616
#> 73501  0.716 0.712
#> 73503  0.835 0.812
#> 73607  0.573 0.514
#> 73623  0.124 0.812
#> -----------------------------------------------------------------
#> Summary Aligned Item Parameters Lambda 
#>           Med.lambda M.lambda SD.lambda Min.lambda Max.lambda
#> depressed      0.541    0.653     0.451      0.059      1.864
#> anxious        0.724    0.627     0.345     -0.068      1.443
#> stressed       0.827    0.798     0.110      0.201      0.850
#> angry          0.318    0.360     0.257     -0.048      0.894
#> -----------------------------------------------------------------
#> Summary Aligned Item Parameters Nu 
#>           Med.nu  M.nu SD.nu Min.nu Max.nu
#> depressed  0.225 0.408 0.472 -0.121  1.849
#> anxious    0.131 0.166 0.331 -0.827  1.054
#> stressed   0.616 0.669 0.629 -0.823  2.352
#> angry      0.066 0.115 0.221 -0.329  0.934
#> -----------------------------------------------------------------
#> Aligned Lambda Parameters 
#>       depressed anxious stressed  angry
#> 59986     0.087   0.300    0.850  0.231
#> 59992     1.106   0.219    0.829  0.013
#> 60079     0.376   0.377    0.843  0.034
#> 60195     0.428   1.061    0.820  0.241
#> 60260     0.931   0.861    0.813  0.555
#> 60447     0.100   0.355    0.838  0.481
#> 60554     1.138   0.884    0.746  0.636
#> 60667     0.131   0.324    0.845  0.093
#> 61360     1.864   0.047    0.807  0.393
#> 61616     1.119   0.743    0.799  0.793
#> 61694     0.753   1.229    0.796  0.637
#> 62358     1.110   0.732    0.201  0.407
#> 62566     1.132   0.730    0.822  0.253
#> 62847     0.711   0.449    0.834  0.354
#> 62849     0.674   0.603    0.838  0.327
#> 62854     0.222   0.856    0.832  0.053
#> 62864     0.560   0.299    0.828  0.688
#> 63284     0.122   0.519    0.841  0.016
#> 63302     0.277   0.776    0.834  0.363
#> 68178     0.466   0.235    0.844  0.159
#> 68209     1.113   0.486    0.825  0.252
#> 68212     0.314   0.371    0.846  0.163
#> 68986     0.906   0.718    0.815  0.822
#> 69806     0.449   0.999    0.496  0.655
#> 69813     0.308   0.828    0.835  0.255
#> 70198     0.640   0.852    0.812  0.722
#> 70230     0.157   0.862    0.829  0.268
#> 70234     0.700   0.686    0.833  0.613
#> 70417     1.040   0.733    0.809  0.894
#> 70419     0.522   1.016    0.820  0.271
#> 70783     0.806   1.131    0.810  0.273
#> 71175     1.441  -0.068    0.814  0.022
#> 72262     0.819   0.779    0.814  0.669
#> 72401     0.319   0.323    0.846  0.007
#> 72669     0.060   0.408    0.843  0.116
#> 72671     0.356   0.316    0.844  0.309
#> 72848     0.362   0.401    0.837  0.470
#> 72941     0.405   0.739    0.840  0.042
#> 72943     0.059   0.119    0.844  0.154
#> 72965     0.778   1.443    0.784  0.653
#> 73170     1.372   0.875    0.804  0.215
#> 73196     0.138   1.005    0.818  0.542
#> 73501     1.715   0.760    0.567 -0.048
#> 73503     1.026   1.136    0.801  0.367
#> 73607     0.501   0.228    0.839  0.366
#> 73623     0.406   0.118    0.826  0.738
#> -----------------------------------------------------------------
#> Aligned Nu Parameters 
#>       depressed anxious stressed  angry
#> 59986     0.717   0.405    0.578  0.230
#> 59992     0.175   0.159    0.478  0.014
#> 60079     0.101   0.130    0.914  0.015
#> 60195     1.849  -0.064    0.008  0.099
#> 60260     0.320   0.417    0.881  0.023
#> 60447     0.149   0.131    0.463  0.138
#> 60554     0.440   0.227    0.735  0.036
#> 60667     0.118   0.177    0.278  0.131
#> 61360     0.129   0.069    0.167  0.023
#> 61616     0.552   0.687    1.845  0.081
#> 61694     1.320   0.445    1.228  0.254
#> 62358     0.266   0.111    0.684  0.074
#> 62566     0.040   0.123    0.905  0.263
#> 62847     0.247   0.130    0.401  0.105
#> 62849    -0.121  -0.166   -0.372 -0.061
#> 62854     0.135  -0.333   -0.012 -0.016
#> 62864     0.420   0.161    0.691 -0.050
#> 63284    -0.085  -0.435   -0.823  0.021
#> 63302     0.185   0.166    0.313  0.109
#> 68178    -0.039  -0.076    0.510  0.046
#> 68209     0.147   0.087    0.110  0.039
#> 68212     0.306   0.174    0.381  0.027
#> 68986    -0.104   0.069    1.383 -0.205
#> 69806     0.036   0.086    0.125  0.116
#> 69813    -0.051  -0.118    0.673 -0.249
#> 70198     0.843   0.522    0.621  0.605
#> 70230     1.172  -0.827   -0.486  0.465
#> 70234     0.945   0.667    0.996  0.637
#> 70417     0.602   0.311    0.809  0.384
#> 70419     1.718  -0.546    0.160 -0.135
#> 70783     0.850   0.530    1.456  0.934
#> 71175     0.582   0.113    0.884  0.026
#> 72262     0.044   0.084    0.612  0.210
#> 72401     0.142   0.043    0.673  0.052
#> 72669     0.068   0.141    0.533  0.069
#> 72671     0.119   0.128    1.248  0.064
#> 72848     0.160  -0.007   -0.001 -0.329
#> 72941     0.449   0.131    0.314  0.026
#> 72943     0.503   0.436    0.512 -0.019
#> 72965     1.444   0.861    1.364  0.165
#> 73170     0.705   0.297    0.784  0.015
#> 73196     0.071   0.230    1.789  0.219
#> 73501     0.463   1.054    1.526  0.260
#> 73503     0.228   0.325    2.352  0.209
#> 73607     0.222   0.294    1.700  0.012
#> 73623     0.172   0.109    0.366  0.148
#> -----------------------------------------------------------------
#> Summary Absolute Residuals Loadings Lambda 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   0.001   0.046   0.200   0.233   0.345   1.211 
#> -----------------------------------------------------------------
#> Summary Absolute Residuals Intercepts Nu 
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   0.001   0.082   0.193   0.299   0.377   1.684

# Aligned group-level factor standard deviations (psi_g) and means (alpha_g)
alignment$pars$psi0
#>  [1] 1.0000000 0.4416424 0.7826828 1.2165941 0.7669094 0.9686108 0.7503523
#>  [8] 0.4909951 0.1777480 0.5960717 0.7587472 0.2601746 1.0347872 0.6759116
#> [15] 1.2062851 1.6352470 0.9062877 1.8745694 0.7980783 1.2909607 0.1647816
#> [22] 0.4959503 1.2520112 0.3357092 1.2182370 0.4888131 1.6272477 0.4547802
#> [29] 0.6364687 1.2182336 0.7346328 0.5427218 1.0404554 1.5221565 0.6963090
#> [36] 0.9129236 1.4056913 1.1460437 1.0736286 0.4872700 0.5943129 0.6162138
#> [43] 0.7118537 0.8115467 0.5142259 0.8123465
alignment$pars$alpha0
#>  [1]  0.00000000  0.04571607 -0.04861301  0.91238937  1.13864822  0.24020524
#>  [7]  0.42385568 -0.08282402 -0.10249421  0.94711258  1.07301031 -0.02852089
#> [13]  0.98216249 -0.05437622  2.60589031  0.87478666  0.51264815  1.43002594
#> [19]  0.10313073  1.56328443 -0.15262689  0.09526992  0.81054711 -0.09093098
#> [25]  1.46439081  0.91131395  1.78524387  1.45304790  0.77385296  3.04853113
#> [31]  1.36606530  0.66527445  1.49351063  0.49227789 -0.06423267  0.12645833
#> [37]  1.10229377  0.12005412  1.10288368  0.97634480  0.48644771  0.27281325
#> [43]  0.71625210  0.83496525  0.57322286  0.12385885
```

The alignment output provides:

- **`psi0`** — aligned group-specific factor standard deviations on the
  alignment scale; square them for variances.
- **`alpha0`** — estimated group-specific factor means (location
  parameters).
- **Aligned loadings and intercepts** — available as
  `alignment$lambda.aligned` and `alignment$nu.aligned`, representing
  the best-compromise parameter values across groups under approximate
  invariance.

The aligned loadings and intercepts vary across the retained
participants. This exploratory result describes only the participants
with admissible fits who passed the .08 RMSEA screen. The screen does
not recompute the adjusted p-values stored in `config_results`.

## References

- Asparouhov, T., & Muthén, B. (2014). Multiple-group factor analysis
  alignment. *Structural Equation Modeling: A Multidisciplinary
  Journal*, 21(4), 495–508.
  [doi:10.1080/10705511.2014.919210](https://doi.org/10.1080/10705511.2014.919210)
- Westhoff, M., Heshmati, S., Siepe, B. S., Vogelbacher, C., Ciarrochi,
  J., Hayes, S. C., & Hofmann, S. G. (2024). Psychological flexibility
  and cognitive-affective processes in young adults’ daily lives.
  *Scientific Reports*, 14, 8182.
  [doi:10.1038/s41598-024-58598-3](https://doi.org/10.1038/s41598-024-58598-3)
