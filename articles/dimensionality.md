# Cluster-Specific Dimensionality Testing

## Introduction

This vignette demonstrates how to evaluate cluster-specific
dimensionality using the `clustinvar` package. The example uses the
built-in `Demo.twolevel` dataset, which contains simulated two-level
data with a continuous outcome variable and a clustering variable.

## Setup

``` r

library(lavaan)
library(clustinvar)

# Use the built-in Demo.twolevel dataset
data(Demo.twolevel)
```

## Cluster-Specific Fit of 1-Factor Model

The same model can be fit with `cluster_fit(..., constraint = "none")`
after specifying a one-factor model, but we use the
`fit_function = lavaan::efa` argument to fit the model using exploratory
factor analysis (EFA) instead of confirmatory factor analysis (CFA),
which does not require a pre-specified multilevel factor model.

``` r

efa_1 <- cluster_fit(
  Demo.twolevel[, c("cluster", "y1", "y2", "y3", "y4", "y5", "y6")],
  cluster = "cluster",
  fit_function = lavaan::efa,
  fit_function_args = list(nfactors = 1),
  constraint = "none",
  swain_correction = TRUE,
  adjust = "BH",
  check.gradient = FALSE,
  warn = FALSE,
  return_lavaan = TRUE
)
#> Warning: Argument 'rotation_args' is deprecated.
#> The arguments for 'rotation' can now be provided in 'rotation' itself.
```

Here is the overall test:

``` r

summary(efa_1)
#> Pooled chi-square(1350) = 1567, p = <0.001, RMSEA = 0.00874
#>  n_clusters chisq.swain   df scaling.factor p.value   rmsea n_total
#>         150        1567 1350             NA  <0.001 0.00874    2250
```

And the clusters with poor fit (by $`\chi^2`$ test and by RMSEA):

``` r

subset(efa_1, pvalue.swain.adj < .05)
#> <cluster_fit> 0 clusters, constraint = ''
#> [1] cluster          n_j              chisq.swain      df              
#> [5] rmsea.swain      c.swain          pvalue.swain     pvalue.swain.adj
#> [9] note            
#> <0 rows> (or 0-length row.names)
subset(efa_1, rmsea.swain > .08)
#> <cluster_fit> 71 clusters, constraint = ''
#>  cluster n_j chisq.swain df rmsea.swain c.swain pvalue.swain pvalue.swain.adj
#>        2  10       10.64  9      0.1349   0.716      0.30144           0.7177
#>        7  15       11.27  9      0.1297   0.811      0.25762           0.7050
#>        8  20       16.33  9      0.2017   0.858      0.06039           0.4048
#>       11  15       16.07  9      0.2288   0.811      0.06546           0.4048
#>       14  10       15.73  9      0.2734   0.716      0.07280           0.4048
#>       15  15        9.91  9      0.0823   0.811      0.35753           0.7532
#>       18  10       21.76  9      0.3765   0.716      0.00968           0.2070
#>       22  10       11.93  9      0.1806   0.716      0.21703           0.7050
#>       23  15       16.86  9      0.2413   0.811      0.05091           0.3926
#>       24  20       18.08  9      0.2246   0.858      0.03425           0.3425
#>       26  10       15.55  9      0.2698   0.716      0.07689           0.4048
#>       27  15       10.22  9      0.0949   0.811      0.33327           0.7461
#>       30  10        9.59  9      0.0809   0.716      0.38478           0.7605
#>       34  10       12.27  9      0.1906   0.716      0.19855           0.6926
#>       38  10       21.39  9      0.3710   0.716      0.01104           0.2070
#>       40  20       10.92  9      0.1032   0.858      0.28138           0.7050
#>       42  10       13.89  9      0.2331   0.716      0.12630           0.5572
#>       47  15       21.42  9      0.3033   0.811      0.01090           0.2070
#>       48  20       11.35  9      0.1143   0.858      0.25228           0.7050
#>       51  15       19.22  9      0.2751   0.811      0.02342           0.2702
#>       52  20       15.75  9      0.1937   0.858      0.07222           0.4048
#>       55  15       10.85  9      0.1170   0.811      0.28628           0.7050
#>       56  20       10.46  9      0.0902   0.858      0.31428           0.7296
#>       58  10       13.27  9      0.2178   0.716      0.15087           0.6286
#>       59  15       12.08  9      0.1511   0.811      0.20878           0.6959
#>       64  20       10.78  9      0.0993   0.858      0.29139           0.7050
#>       67  15       20.58  9      0.2928   0.811      0.01467           0.2102
#>       71  15       11.02  9      0.1222   0.811      0.27453           0.7050
#>       78  10        9.98  9      0.1042   0.716      0.35238           0.7532
#>       80  20       11.83  9      0.1253   0.858      0.22334           0.7050
#>       83  15       22.96  9      0.3215   0.811      0.00630           0.2070
#>       84  20       17.62  9      0.2188   0.858      0.03989           0.3739
#>       86  10       11.14  9      0.1543   0.716      0.26603           0.7050
#>       87  15       12.30  9      0.1563   0.811      0.19706           0.6926
#>       90  10       10.26  9      0.1183   0.716      0.32984           0.7461
#>       98  10       20.43  9      0.3564   0.716      0.01542           0.2102
#>      106  10       13.97  9      0.2349   0.716      0.12349           0.5572
#>      110  10       16.02  9      0.2793   0.716      0.06649           0.4048
#>      112  20       18.19  9      0.2259   0.858      0.03306           0.3425
#>      116  20       13.10  9      0.1510   0.858      0.15794           0.6403
#>      118  10       10.08  9      0.1094   0.716      0.34432           0.7532
#>      119  15       20.04  9      0.2860   0.811      0.01764           0.2205
#>      122  10       29.65  9      0.4790   0.716      < 0.001           0.0753
#>      123  15       12.74  9      0.1664   0.811      0.17479           0.6745
#>      124  20       16.69  9      0.2067   0.858      0.05382           0.3926
#>      128  20       14.78  9      0.1792   0.858      0.09713           0.4856
#>      131  15       10.86  9      0.1173   0.811      0.28561           0.7050
#>      134  10       15.49  9      0.2686   0.716      0.07827           0.4048
#>      135  15       23.02  9      0.3222   0.811      0.00616           0.2070
#>      138  10       21.38  9      0.3708   0.716      0.01109           0.2070
#>      139  15       16.66  9      0.2382   0.811      0.05434           0.3926
#>      140  20       13.64  9      0.1605   0.858      0.13582           0.5821
#>      142  10       14.10  9      0.2381   0.716      0.11871           0.5565
#>      146  10       12.54  9      0.1982   0.716      0.18477           0.6926
#>      150  10       14.46  9      0.2463   0.716      0.10682           0.5169
#>      151  15       10.44  9      0.1032   0.811      0.31618           0.7296
#>      152  20       16.62  9      0.2058   0.858      0.05496           0.3926
#>      155  15       15.64  9      0.2218   0.811      0.07481           0.4048
#>      158  10       10.99  9      0.1488   0.716      0.27612           0.7050
#>      162  10       11.00  9      0.1492   0.716      0.27544           0.7050
#>      163  15       11.33  9      0.1314   0.811      0.25378           0.7050
#>      166  10       22.83  9      0.3919   0.716      0.00660           0.2070
#>      167  15       12.11  9      0.1518   0.811      0.20704           0.6959
#>      170  10       11.02  9      0.1498   0.716      0.27431           0.7050
#>      174  10       21.05  9      0.3660   0.716      0.01242           0.2070
#>      178  10       11.10  9      0.1528   0.716      0.26875           0.7050
#>      179  15       10.80  9      0.1156   0.811      0.28935           0.7050
#>      190  10       16.87  9      0.2957   0.716      0.05082           0.3926
#>      191  15       11.48  9      0.1354   0.811      0.24452           0.7050
#>      192  20       12.28  9      0.1350   0.858      0.19790           0.6926
#>      196  20       12.73  9      0.1439   0.858      0.17536           0.6745
#>  note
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
```

## Cluster-Specific Fit of 2-Factor Model

For comparison, a 2-factor solution:

``` r

efa_2 <- cluster_fit(
  Demo.twolevel[, c("cluster", "y1", "y2", "y3", "y4", "y5", "y6")],
  cluster = "cluster",
  fit_function = lavaan::efa,
  fit_function_args = list(nfactors = 2),
  constraint = "none",
  swain_correction = TRUE,
  adjust = "BH",
  check.gradient = FALSE,
  warn = FALSE,
  return_lavaan = TRUE
)

head(efa_2)
#> <cluster_fit> 6 clusters, constraint = 'none'
#>  cluster n_j chisq.swain df rmsea.swain c.swain pvalue.swain pvalue.swain.adj
#>        1   5          NA NA          NA      NA           NA               NA
#>        2  10        4.00  4     0.00341   0.694        0.406            0.956
#>        3  15        1.30  4     0.00000   0.796        0.861            0.956
#>        4  20        3.91  4     0.00000   0.847        0.419            0.956
#>        5   5          NA NA          NA      NA           NA               NA
#>        6  10        4.55  4     0.11731   0.694        0.337            0.956
#>                                            note
#>  n_j <= P (covariance matrix would be singular)
#>                                                
#>                                                
#>                                                
#>  n_j <= P (covariance matrix would be singular)
#>                                                
#> 
#>   (lavaan objects stored; access via attr(x, 'lavaan_fits') or cluster_lavaan_fits(x))
summary(efa_2)
#> Pooled chi-square(600) = 591, p = 0.599, RMSEA = 0
#>  n_clusters chisq.swain  df scaling.factor p.value rmsea n_total
#>         150         591 600             NA   0.599     0    2250
```

We can compare the two solutions by looking at the median RMSEA across
clusters:

``` r

c(
  "1-factor (median RMSEA)"   = median(efa_1$rmsea.swain, na.rm = TRUE),
  "2-factor (median RMSEA)"   = median(efa_2$rmsea.swain, na.rm = TRUE)
)
#> 1-factor (median RMSEA) 2-factor (median RMSEA) 
#>              0.05609204              0.00000000
```

## Comparing the 1-Factor and 2-Factor Models using Likelihood Ratio Test

``` r

cluster_lrt(efa_1, efa_2) |>
  subset(pvalue.adj < 0.05)
#> <cluster_lrt>  8  clusters
#>  cluster n_j chisq.diff df.diff chisq.diff.swain  pvalue pvalue.adj
#>       18  10       22.2       5             15.5 < 0.001     0.0240
#>       24  20       18.6       5             15.8 0.00224     0.0497
#>       83  15       19.6       5             15.7 0.00146     0.0497
#>       98  10       19.3       5             13.5 0.00169     0.0497
#>      138  10       23.6       5             16.5 < 0.001     0.0240
#>      166  10       22.7       5             15.9 < 0.001     0.0240
#>      174  10       18.2       5             12.7 0.00265     0.0497
#>      190  10       18.3       5             12.8 0.00254     0.0497
#>  pvalue.swain pvalue.swain.adj note
#>       0.00840            0.252     
#>       0.00733            0.252     
#>       0.00779            0.252     
#>       0.01924            0.388     
#>       0.00558            0.252     
#>       0.00724            0.252     
#>       0.02587            0.388     
#>       0.02517            0.388
```
