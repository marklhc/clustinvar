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
#>  [1] cluster            n_j                chisq              df                
#>  [5] rmsea              chisq.swain        c.swain            rmsea.swain       
#>  [9] pvalue             pvalue.adj         pvalue.swain       pvalue.swain.adj  
#> [13] admissible         admissibility_note note              
#> <0 rows> (or 0-length row.names)
subset(efa_1, rmsea.swain > .08)
#> <cluster_fit> 71 clusters, constraint = ''
#>  cluster n_j chisq df rmsea chisq.swain c.swain rmsea.swain  pvalue pvalue.adj
#>        2  10  14.9  9 0.255       10.64   0.716      0.1349 0.09511     0.2814
#>        7  15  13.9  9 0.191       11.27   0.811      0.1297 0.12592     0.3257
#>        8  20  19.0  9 0.236       16.33   0.858      0.2017 0.02498     0.1171
#>       11  15  19.8  9 0.283       16.07   0.811      0.2288 0.01907     0.1106
#>       14  10  22.0  9 0.379       15.73   0.716      0.2734 0.00901     0.0844
#>       15  15  12.2  9 0.155        9.91   0.811      0.0823 0.20083     0.4163
#>       18  10  30.4  9 0.487       21.76   0.716      0.3765 < 0.001     0.0139
#>       22  10  16.7  9 0.292       11.93   0.716      0.1806 0.05426     0.2142
#>       23  15  20.8  9 0.296       16.86   0.811      0.2413 0.01358     0.0970
#>       24  20  21.1  9 0.259       18.08   0.858      0.2246 0.01234     0.0926
#>       26  10  21.7  9 0.376       15.55   0.716      0.2698 0.00984     0.0844
#>       27  15  12.6  9 0.163       10.22   0.811      0.0949 0.18157     0.3880
#>       30  10  13.4  9 0.221        9.59   0.716      0.0809 0.14582     0.3479
#>       34  10  17.1  9 0.301       12.27   0.716      0.1906 0.04671     0.1894
#>       38  10  29.9  9 0.481       21.39   0.716      0.3710 < 0.001     0.0139
#>       40  20  12.7  9 0.144       10.92   0.858      0.1032 0.17554     0.3816
#>       42  10  19.4  9 0.340       13.89   0.716      0.2331 0.02205     0.1106
#>       47  15  26.4  9 0.359       21.42   0.811      0.3033 0.00174     0.0261
#>       48  20  13.2  9 0.153       11.35   0.858      0.1143 0.15246     0.3518
#>       51  15  23.7  9 0.330       19.22   0.811      0.2751 0.00480     0.0543
#>       52  20  18.4  9 0.228       15.75   0.858      0.1937 0.03124     0.1378
#>       55  15  13.4  9 0.180       10.85   0.811      0.1170 0.14619     0.3479
#>       56  20  12.2  9 0.133       10.46   0.858      0.0902 0.20261     0.4163
#>       58  10  18.5  9 0.325       13.27   0.716      0.2178 0.02956     0.1343
#>       59  15  14.9  9 0.209       12.08   0.811      0.1511 0.09372     0.2814
#>       64  20  12.6  9 0.141       10.78   0.858      0.0993 0.18367     0.3880
#>       67  15  25.4  9 0.348       20.58   0.811      0.2928 0.00258     0.0352
#>       71  15  13.6  9 0.184       11.02   0.811      0.1222 0.13776     0.3444
#>       78  10  13.9  9 0.234        9.98   0.716      0.1042 0.12486     0.3257
#>       80  20  13.8  9 0.163       11.83   0.858      0.1253 0.13035     0.3314
#>       83  15  28.3  9 0.378       22.96   0.811      0.3215 < 0.001     0.0141
#>       84  20  20.5  9 0.253       17.62   0.858      0.2188 0.01491     0.0972
#>       86  10  15.6  9 0.270       11.14   0.716      0.1543 0.07671     0.2725
#>       87  15  15.2  9 0.214       12.30   0.811      0.1563 0.08646     0.2759
#>       90  10  14.3  9 0.243       10.26   0.716      0.1183 0.11122     0.3160
#>       98  10  28.5  9 0.466       20.43   0.716      0.3564 < 0.001     0.0141
#>      106  10  19.5  9 0.342       13.97   0.716      0.2349 0.02125     0.1106
#>      110  10  22.4  9 0.385       16.02   0.716      0.2793 0.00779     0.0779
#>      112  20  21.2  9 0.260       18.19   0.858      0.2259 0.01181     0.0926
#>      116  20  15.3  9 0.187       13.10   0.858      0.1510 0.08375     0.2731
#>      118  10  14.1  9 0.237       10.08   0.716      0.1094 0.11989     0.3257
#>      119  15  24.7  9 0.341       20.04   0.811      0.2860 0.00330     0.0412
#>      122  10  41.4  9 0.600       29.65   0.716      0.4790 < 0.001     <0.001
#>      123  15  15.7  9 0.223       12.74   0.811      0.1664 0.07317     0.2725
#>      124  20  19.4  9 0.241       16.69   0.858      0.2067 0.02164     0.1106
#>      128  20  17.2  9 0.214       14.78   0.858      0.1792 0.04531     0.1888
#>      131  15  13.4  9 0.180       10.86   0.811      0.1173 0.14571     0.3479
#>      134  10  21.6  9 0.375       15.49   0.716      0.2686 0.01013     0.0844
#>      135  15  28.4  9 0.379       23.02   0.811      0.3222 < 0.001     0.0141
#>      138  10  29.8  9 0.481       21.38   0.716      0.3708 < 0.001     0.0139
#>      139  15  20.5  9 0.292       16.66   0.811      0.2382 0.01483     0.0972
#>      140  20  15.9  9 0.196       13.64   0.858      0.1605 0.06916     0.2660
#>      142  10  19.7  9 0.345       14.10   0.716      0.2381 0.01992     0.1106
#>      146  10  17.5  9 0.307       12.54   0.716      0.1982 0.04141     0.1775
#>      150  10  20.2  9 0.353       14.46   0.716      0.2463 0.01677     0.1048
#>      151  15  12.9  9 0.169       10.44   0.811      0.1032 0.16840     0.3715
#>      152  20  19.4  9 0.240       16.62   0.858      0.2058 0.02222     0.1106
#>      155  15  19.3  9 0.276       15.64   0.811      0.2218 0.02285     0.1106
#>      158  10  15.3  9 0.266       10.99   0.716      0.1488 0.08176     0.2725
#>      162  10  15.4  9 0.266       11.00   0.716      0.1492 0.08142     0.2725
#>      163  15  14.0  9 0.192       11.33   0.811      0.1314 0.12328     0.3257
#>      166  10  31.9  9 0.504       22.83   0.716      0.3919 < 0.001     0.0139
#>      167  15  14.9  9 0.210       12.11   0.811      0.1518 0.09263     0.2814
#>      170  10  15.4  9 0.266       11.02   0.716      0.1498 0.08085     0.2725
#>      174  10  29.4  9 0.476       21.05   0.716      0.3660 < 0.001     0.0139
#>      178  10  15.5  9 0.269       11.10   0.716      0.1528 0.07805     0.2725
#>      179  15  13.3  9 0.179       10.80   0.811      0.1156 0.14843     0.3479
#>      190  10  23.6  9 0.402       16.87   0.716      0.2957 0.00507     0.0543
#>      191  15  14.2  9 0.195       11.48   0.811      0.1354 0.11699     0.3250
#>      192  20  14.3  9 0.172       12.28   0.858      0.1350 0.11165     0.3160
#>      196  20  14.8  9 0.180       12.73   0.858      0.1439 0.09568     0.2814
#>  pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>       0.30144           0.7177       TRUE                        
#>       0.25762           0.7050       TRUE                        
#>       0.06039           0.4048       TRUE                        
#>       0.06546           0.4048       TRUE                        
#>       0.07280           0.4048       TRUE                        
#>       0.35753           0.7532       TRUE                        
#>       0.00968           0.2070       TRUE                        
#>       0.21703           0.7050       TRUE                        
#>       0.05091           0.3926       TRUE                        
#>       0.03425           0.3425       TRUE                        
#>       0.07689           0.4048       TRUE                        
#>       0.33327           0.7461       TRUE                        
#>       0.38478           0.7605       TRUE                        
#>       0.19855           0.6926       TRUE                        
#>       0.01104           0.2070       TRUE                        
#>       0.28138           0.7050       TRUE                        
#>       0.12630           0.5572       TRUE                        
#>       0.01090           0.2070       TRUE                        
#>       0.25228           0.7050       TRUE                        
#>       0.02342           0.2702       TRUE                        
#>       0.07222           0.4048       TRUE                        
#>       0.28628           0.7050       TRUE                        
#>       0.31428           0.7296       TRUE                        
#>       0.15087           0.6286       TRUE                        
#>       0.20878           0.6959       TRUE                        
#>       0.29139           0.7050       TRUE                        
#>       0.01467           0.2102       TRUE                        
#>       0.27453           0.7050       TRUE                        
#>       0.35238           0.7532       TRUE                        
#>       0.22334           0.7050       TRUE                        
#>       0.00630           0.2070       TRUE                        
#>       0.03989           0.3739       TRUE                        
#>       0.26603           0.7050       TRUE                        
#>       0.19706           0.6926       TRUE                        
#>       0.32984           0.7461       TRUE                        
#>       0.01542           0.2102       TRUE                        
#>       0.12349           0.5572       TRUE                        
#>       0.06649           0.4048       TRUE                        
#>       0.03306           0.3425       TRUE                        
#>       0.15794           0.6403       TRUE                        
#>       0.34432           0.7532       TRUE                        
#>       0.01764           0.2205       TRUE                        
#>       < 0.001           0.0753       TRUE                        
#>       0.17479           0.6745       TRUE                        
#>       0.05382           0.3926       TRUE                        
#>       0.09713           0.4856       TRUE                        
#>       0.28561           0.7050       TRUE                        
#>       0.07827           0.4048       TRUE                        
#>       0.00616           0.2070       TRUE                        
#>       0.01109           0.2070       TRUE                        
#>       0.05434           0.3926       TRUE                        
#>       0.13582           0.5821       TRUE                        
#>       0.11871           0.5565       TRUE                        
#>       0.18477           0.6926       TRUE                        
#>       0.10682           0.5169       TRUE                        
#>       0.31618           0.7296       TRUE                        
#>       0.05496           0.3926       TRUE                        
#>       0.07481           0.4048       TRUE                        
#>       0.27612           0.7050       TRUE                        
#>       0.27544           0.7050       TRUE                        
#>       0.25378           0.7050       TRUE                        
#>       0.00660           0.2070       TRUE                        
#>       0.20704           0.6959       TRUE                        
#>       0.27431           0.7050       TRUE                        
#>       0.01242           0.2070       TRUE                        
#>       0.26875           0.7050       TRUE                        
#>       0.28935           0.7050       TRUE                        
#>       0.05082           0.3926       TRUE                        
#>       0.24452           0.7050       TRUE                        
#>       0.19790           0.6926       TRUE                        
#>       0.17536           0.6745       TRUE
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
#>  cluster n_j chisq df  rmsea chisq.swain c.swain rmsea.swain pvalue pvalue.adj
#>        1   5    NA NA     NA          NA      NA          NA     NA         NA
#>        2  10  5.76  4 0.2099        4.00   0.694     0.00341  0.218      0.666
#>        3  15  1.63  4 0.0000        1.30   0.796     0.00000  0.803      0.899
#>        4  20  4.61  4 0.0876        3.91   0.847     0.00000  0.329      0.743
#>        5   5    NA NA     NA          NA      NA          NA     NA         NA
#>        6  10  6.55  4 0.2527        4.55   0.694     0.11731  0.161      0.563
#>  pvalue.swain pvalue.swain.adj admissible
#>            NA               NA      FALSE
#>         0.406            0.956       TRUE
#>         0.861            0.956       TRUE
#>         0.419            0.956       TRUE
#>            NA               NA      FALSE
#>         0.337            0.956       TRUE
#>                              admissibility_note
#>  n_j <= P (covariance matrix would be singular)
#>                                                
#>                                                
#>                                                
#>  n_j <= P (covariance matrix would be singular)
#>                                                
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
