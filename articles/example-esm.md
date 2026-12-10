# Example with Real Intensive Longitudinal Data

``` r

library(clustinvar)
library(lavaan)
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

We use the admissible MLM fits with `rmsea.robust.swain` at or below
0.08 to select participants. With lavaan 0.7-4 or later, we then fit a
multigroup configural CFA to those participants’ retained occasions and
use lavaan’s native alignment. On lavaan 0.7-3, we use
[`sirt::invariance.alignment()`](https://rdrr.io/pkg/sirt/man/invariance.alignment.html)
on estimates from the retained fits.

``` r

rmsea_cutoff <- .08
alignment_results <- subset(
  filter_clusters(config_results, verbose = FALSE),
  rmsea.robust.swain <= rmsea_cutoff
)
good_clusters <- as.character(alignment_results$cluster)
native_alignment <- utils::packageVersion("lavaan") >= "0.7-4"

message(
  "Using ", length(good_clusters),
  " of ", nrow(config_results),
  " clusters (robust Swain RMSEA <= ", rmsea_cutoff, ")"
)
#> Using 46 of 113 clusters (robust Swain RMSEA <= 0.08)
```

For native alignment, a participant is a group in a single-level model.
We use equal group weights and free alignment of factor means for this
cohort, matching those choices in the `sirt` analysis. We use lavaan’s
default smoothing value (`epsilon = .01`): using `.001` did not converge
on this cohort. We request point estimates only: standard errors and
invariance tests would require a separate treatment of serial
dependence.

``` r

alignment_rows <- westhoff_dat[
  as.character(westhoff_dat$id) %in% good_clusters &
    complete.cases(westhoff_dat[items]), ,
  drop = FALSE
]
aligned_fit <- withr::with_seed(463, cfa(
  "fw =~ depressed + anxious + stressed + angry",
  data = alignment_rows, group = "id", group.label = good_clusters,
  std.lv = TRUE, meanstructure = TRUE,
  estimator = "MLM", test = "none", se = "none",
  alignment = list("free", group_weights = "equal", epsilon = .01, rstarts = 10L)
))

stopifnot(
  "Configural CFA did not converge" = lavInspect(aligned_fit, "converged"),
  "Alignment groups differ from the screening cohort" =
    identical(as.character(lavInspect(aligned_fit, "group.label")), good_clusters),
  "Alignment did not retain the screened sample sizes" =
    all(lavInspect(aligned_fit, "nobs") == alignment_results$n_j)
)
diagnostics <- lapply(lavInspect(aligned_fit, "rotation"), `[[`, "alignment")
stopifnot("Alignment optimizer did not converge" = all(vapply(
  diagnostics, function(x) isTRUE(x$converged), logical(1)
)))
aligned_estimates <- data.frame(
  participant = good_clusters,
  factor_mean = vapply(diagnostics, function(x) x$means[["fw"]], numeric(1)),
  factor_sd = sqrt(vapply(diagnostics, function(x) x$variances[["fw"]], numeric(1))),
  row.names = NULL
)
```

On lavaan 0.7-3, the covariance-only configural fits supply the
loadings, which we rescale to unit factor variance. The intercepts are
the item means of the occasions retained in each fit.

``` r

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

alignment <- sirt::invariance.alignment(
  lambda = lambda_std, nu = nu, meth = 3,
  control = list(maxit = 600L, factr = 1e9),
  eps_grid = c(0, -1, -2, -3)
)
stopifnot("Alignment optimizer did not converge" = isTRUE(alignment$res_optim$converged))

aligned_estimates <- data.frame(
  participant = good_clusters,
  factor_mean = alignment$pars$alpha0,
  factor_sd = alignment$pars$psi0
)
```

``` r

head(aligned_estimates)
#>   participant factor_mean factor_sd
#> 1       59986  0.27773387 1.0000000
#> 2       59992 -0.03949468 0.5445408
#> 3       60079 -0.04643068 0.7835933
#> 4       60195  1.12070901 1.5640165
#> 5       60260  1.48362109 1.0583594
#> 6       60447  0.21422436 1.0357388
```

`factor_mean` and `factor_sd` are the aligned participant-specific
factor means and standard deviations. Square `factor_sd` to obtain the
factor variance. In the native fit, `parameterEstimates(aligned_fit)`
gives the aligned loadings and intercepts and `diagnostics` contains the
optimizer results. In the fallback, the aligned loadings and intercepts
are `alignment$lambda.aligned` and `alignment$nu.aligned`.

For the 46 participants in this data snapshot, we expressed both
solutions with the first screened participant’s factor mean at zero and
standard deviation at one. The Spearman correlations were 0.97 for
factor means and 0.93 for factor standard deviations. The methods gave
similar rankings and different participant-level estimates. To repeat
the `sirt` workflow with newer lavaan, set `native_alignment <- FALSE`.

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
