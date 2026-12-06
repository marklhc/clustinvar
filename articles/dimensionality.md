# Cluster-Specific Dimensionality Testing

## Introduction

How many factors do the items measure, and does that answer hold in
every cluster? We fit one- and two-factor exploratory models within each
cluster of `Demo.twolevel` and compare the results descriptively; these
summaries do not provide a calibrated test of which solution is correct.

## Setup

``` r

library(lavaan)
library(clustinvar)

# Use the built-in Demo.twolevel dataset
data(Demo.twolevel)
```

## One-factor model within each cluster

[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
fits confirmatory factor analysis (CFA) by default, so we pass
`fit_function = lavaan::efa` to fit a one-factor exploratory factor
analysis (EFA) in each cluster without a pre-specified within-cluster
model.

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

[`summary()`](https://rdrr.io/r/base/summary.html) pools usable
statistics into a one-row summary; `efa_1` itself has one row per
cluster:

``` r

summary(efa_1)
#> Pooled chi-square(1350) = 1416, p = 0.104, RMSEA = 0.059
#>  n_clusters chisq.swain   df scaling.factor p.value rmsea n_total
#>         150        1420 1350             NA   0.104 0.059    2250
#> 
#> Pooled from `chisq.swain`.
```

Clusters with a BH-adjusted Swain *p*-value below .05, or a Swain RMSEA
above .08:

``` r

# Note: `subset()` drops rows with a missing statistic
subset(efa_1, pvalue.swain.adj < .05)
#> <cluster_fit> 0 clusters, constraint = 'none', likelihood = wishart (N-1)
#>  [1] cluster            n_j                chisq              df                
#>  [5] rmsea              chisq.swain        c.swain            rmsea.swain       
#>  [9] pvalue             pvalue.adj         pvalue.swain       pvalue.swain.adj  
#> [13] admissible         admissibility_note note              
#> <0 rows> (or 0-length row.names)
#> 
#>   (lavaan objects stored; access via attr(x, 'lavaan_fits') or cluster_lavaan_fits(x))
subset(efa_1, rmsea.swain > .08)
#> <cluster_fit> 59 clusters, constraint = 'none', likelihood = wishart (N-1)
#>  cluster n_j chisq df rmsea chisq.swain c.swain rmsea.swain  pvalue pvalue.adj
#>        7  15    13  9 0.178        10.3   0.797       0.103 0.16381    0.43878
#>        8  20  18.1  9  0.23        15.4   0.851       0.193 0.03433    0.18179
#>       11  15  18.5  9 0.275        14.7   0.797       0.214 0.02983    0.17758
#>       14  10  19.8  9 0.365        13.5   0.685       0.237 0.01944    0.14945
#>       18  10  27.3  9 0.476        18.7   0.685       0.346 0.00123    0.03263
#>       22  10    15  9 0.272        10.3   0.685       0.125 0.09103    0.35010
#>       23  15  19.4  9 0.287        15.5   0.797       0.227 0.02192    0.14945
#>       24  20    20  9 0.254          17   0.851       0.217 0.01781    0.14945
#>       26  10  19.5  9 0.361        13.4   0.685       0.233 0.02097    0.14945
#>       34  10  15.4  9 0.281        10.6   0.685       0.139 0.08009    0.32468
#>       38  10  26.9  9  0.47        18.4   0.685       0.341 0.00147    0.03263
#>       40  20  12.1  9 0.134        10.3   0.851      0.0866 0.20845    0.47559
#>       42  10  17.5  9 0.323          12   0.685       0.191 0.04207    0.19208
#>       47  15  24.7  9 0.353        19.7   0.797       0.291 0.00337    0.05058
#>       48  20  12.6  9 0.144        10.7   0.851      0.0995 0.18311    0.44480
#>       51  15  22.1  9 0.323        17.6   0.797       0.262 0.00851    0.09818
#>       52  20  17.4  9 0.222        14.8   0.851       0.185 0.04226    0.19208
#>       55  15  12.5  9 0.166        9.96   0.797      0.0871 0.18722    0.44480
#>       58  10  16.7  9 0.308        11.4   0.685       0.173 0.05411    0.23872
#>       59  15  13.9  9 0.197        11.1   0.797       0.129 0.12569    0.38719
#>       64  20  11.9  9 0.131        10.1   0.851      0.0819 0.21730    0.47934
#>       67  15  23.7  9 0.341        18.9   0.797        0.28 0.00483    0.06583
#>       71  15  12.7  9 0.171        10.1   0.797      0.0939 0.17753    0.44480
#>       80  20  13.1  9 0.155        11.1   0.851       0.112 0.15851    0.43836
#>       83  15  26.4  9 0.372        21.1   0.797       0.309 0.00174    0.03263
#>       84  20  19.5  9 0.248        16.6   0.851       0.211 0.02124    0.14945
#>       86  10    14  9 0.249        9.59   0.685      0.0851 0.12225    0.38719
#>       87  15  14.2  9 0.202        11.3   0.797       0.135 0.11690    0.38719
#>       98  10  25.7  9 0.454        17.6   0.685       0.325 0.00231    0.03845
#>      106  10  17.6  9 0.325          12   0.685       0.193 0.04075    0.19208
#>      110  10  20.1  9 0.371        13.8   0.685       0.243 0.01713    0.14945
#>      112  20  20.1  9 0.255        17.1   0.851       0.218 0.01710    0.14945
#>      116  20  14.5  9 0.179        12.3   0.851        0.14 0.10538    0.38555
#>      119  15  23.1  9 0.334        18.4   0.797       0.273 0.00603    0.07543
#>      122  10  37.3  9 0.591        25.5   0.685       0.452 < 0.001    0.00354
#>      123  15  14.7  9 0.212        11.7   0.797       0.146 0.10060    0.37725
#>      124  20  18.5  9 0.235        15.7   0.851       0.198 0.03004    0.17758
#>      128  20  16.4  9 0.208        13.9   0.851        0.17 0.05966    0.25570
#>      131  15  12.5  9 0.167        9.96   0.797      0.0875 0.18667    0.44480
#>      134  10  19.5  9 0.359        13.3   0.685       0.231 0.02150    0.14945
#>      135  15  26.5  9 0.373        21.1   0.797        0.31 0.00169    0.03263
#>      138  10  26.9  9  0.47        18.4   0.685        0.34 0.00148    0.03263
#>      139  15  19.2  9 0.284        15.3   0.797       0.223 0.02374    0.15481
#>      140  20  15.1  9 0.189        12.8   0.851        0.15 0.08829    0.34850
#>      142  10  17.7  9 0.328        12.1   0.685       0.197 0.03855    0.19208
#>      146  10  15.8  9 0.289        10.8   0.685       0.148 0.07224    0.30100
#>      150  10  18.2  9 0.337        12.4   0.685       0.206 0.03323    0.18179
#>      152  20  18.4  9 0.234        15.7   0.851       0.197 0.03078    0.17758
#>      155  15    18  9 0.267        14.4   0.797       0.206 0.03515    0.18179
#>      163  15    13  9 0.179        10.4   0.797       0.105 0.16073    0.43836
#>      166  10  28.7  9 0.493        19.6   0.685       0.362 < 0.001    0.03263
#>      167  15  13.9  9 0.198        11.1   0.797        0.13 0.12437    0.38719
#>      174  10  26.5  9 0.464        18.1   0.685       0.335 0.00172    0.03263
#>      178  10    14  9 0.247        9.55   0.685      0.0826 0.12407    0.38719
#>      179  15  12.4  9 0.165        9.92   0.797      0.0853 0.18978    0.44480
#>      190  10  21.2  9 0.388        14.5   0.685       0.261 0.01181    0.12650
#>      191  15  13.2  9 0.183        10.5   0.797        0.11 0.15336    0.43403
#>      192  20  13.6  9 0.164        11.6   0.851       0.122 0.13742    0.40417
#>      196  20  14.1  9 0.173          12   0.851       0.132 0.11917    0.38719
#>  pvalue.swain pvalue.swain.adj admissible admissibility_note note
#>       0.32337            0.904       TRUE                        
#>       0.08116            0.595       TRUE                        
#>       0.09811            0.640       TRUE                        
#>       0.14000            0.741       TRUE                        
#>       0.02769            0.462       TRUE                        
#>       0.32921            0.904       TRUE                        
#>       0.07866            0.595       TRUE                        
#>       0.04829            0.483       TRUE                        
#>       0.14619            0.741       TRUE                        
#>       0.30735            0.904       TRUE                        
#>       0.03081            0.462       TRUE                        
#>       0.32816            0.904       TRUE                        
#>       0.21612            0.876       TRUE                        
#>       0.02012            0.462       TRUE                        
#>       0.29744            0.904       TRUE                        
#>       0.03964            0.466       TRUE                        
#>       0.09557            0.640       TRUE                        
#>       0.35406            0.904       TRUE                        
#>       0.24832            0.904       TRUE                        
#>       0.26974            0.904       TRUE                        
#>       0.33864            0.904       TRUE                        
#>       0.02619            0.462       TRUE                        
#>       0.34154            0.904       TRUE                        
#>       0.26649            0.904       TRUE                        
#>       0.01235            0.462       TRUE                        
#>       0.05553            0.521       TRUE                        
#>       0.38492            0.904       TRUE                        
#>       0.25660            0.904       TRUE                        
#>       0.04036            0.466       TRUE                        
#>       0.21234            0.876       TRUE                        
#>       0.13028            0.724       TRUE                        
#>       0.04675            0.483       TRUE                        
#>       0.19477            0.876       TRUE                        
#>       0.03085            0.462       TRUE                        
#>       0.00245            0.368       TRUE                        
#>       0.23127            0.904       TRUE                        
#>       0.07304            0.595       TRUE                        
#>       0.12521            0.722       TRUE                        
#>       0.35335            0.904       TRUE                        
#>       0.14826            0.741       TRUE                        
#>       0.01211            0.462       TRUE                        
#>       0.03090            0.462       TRUE                        
#>       0.08330            0.595       TRUE                        
#>       0.16985            0.822       TRUE                        
#>       0.20587            0.876       TRUE                        
#>       0.29070            0.904       TRUE                        
#>       0.18949            0.876       TRUE                        
#>       0.07447            0.595       TRUE                        
#>       0.11030            0.662       TRUE                        
#>       0.31922            0.904       TRUE                        
#>       0.02028            0.462       TRUE                        
#>       0.26780            0.904       TRUE                        
#>       0.03388            0.462       TRUE                        
#>       0.38793            0.904       TRUE                        
#>       0.35732            0.904       TRUE                        
#>       0.10521            0.658       TRUE                        
#>       0.30916            0.904       TRUE                        
#>       0.23891            0.904       TRUE                        
#>       0.21414            0.876       TRUE                        
#> 
#>   (lavaan objects stored; access via attr(x, 'lavaan_fits') or cluster_lavaan_fits(x))
```

On this simulated dataset the chi-square filter returns no clusters and
the RMSEA filter flags several. The filters answer different questions
and need not agree; The .08 cutoff is illustrative.

## Two-factor model within each cluster

For comparison, the same procedure with two factors:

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
#> <cluster_fit> 6 clusters, constraint = 'none', likelihood = wishart (N-1)
#>  cluster n_j chisq df rmsea chisq.swain c.swain rmsea.swain pvalue pvalue.adj
#>        1   5    NA NA    NA          NA      NA          NA     NA         NA
#>        2  10  5.19  4 0.181        3.42    0.66           0  0.269      0.795
#>        3  15  1.52  4     0        1.19   0.782           0  0.822      0.916
#>        4  20  4.38  4 0.071        3.68   0.839           0  0.357      0.825
#>        5   5    NA NA    NA          NA      NA          NA     NA         NA
#>        6  10   5.9  4  0.23         3.9    0.66           0  0.207      0.720
#>  pvalue.swain pvalue.swain.adj admissible
#>            NA               NA      FALSE
#>         0.489            0.965       TRUE
#>         0.880            0.965       TRUE
#>         0.451            0.965       TRUE
#>            NA               NA      FALSE
#>         0.420            0.965       TRUE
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
#> Pooled chi-square(600) = 531, p = 0.979, RMSEA = 0
#>  n_clusters chisq.swain  df scaling.factor p.value rmsea n_total
#>         150         531 600             NA   0.979     0    2250
#> 
#> Pooled from `chisq.swain`.
```

We compare how many clusters exceed the illustrative .08 cutoff. The
number of clusters with an available RMSEA can differ between models.

``` r

data.frame(
  model = c("1-factor", "2-factor"),
  n_clusters = c(sum(is.finite(efa_1$rmsea.swain)),
                 sum(is.finite(efa_2$rmsea.swain))),
  n_rmsea_above_08 = c(sum(efa_1$rmsea.swain > .08, na.rm = TRUE),
                       sum(efa_2$rmsea.swain > .08, na.rm = TRUE))
)
#>      model n_clusters n_rmsea_above_08
#> 1 1-factor        150               59
#> 2 2-factor        150               42
```

Fewer clusters exceed .08 under the two-factor model, but the models
need not use the same clusters, and the cutoff does not determine the
number of factors.

## Exploratory 1-Factor and 2-Factor Comparison

The one-factor null is a boundary case of the two-factor model, so the
usual chi-square reference does not generally apply. We use the
Swain-corrected, BH-adjusted .05 cutoff as an exploratory screen.

``` r

efa_lrt <- cluster_lrt(efa_1, efa_2, swain_correction = TRUE, adjust = "BH")
efa_lrt <- as.data.frame(efa_lrt)[
  , c("cluster", "chisq.diff.swain", "df.diff", "pvalue.swain.adj")
]
```

``` r

head(efa_lrt)
#>   cluster chisq.diff.swain df.diff pvalue.swain.adj
#> 1       1               NA      NA               NA
#> 2       2         5.439663       5        0.7514950
#> 3       3         6.324330       5        0.7514950
#> 4       4         4.464444       5        0.8008900
#> 5       5               NA      NA               NA
#> 6       6         2.283561       5        0.8666944
flagged_lrt <- subset(efa_lrt, pvalue.swain.adj < .05)
flagged_lrt
#> [1] cluster          chisq.diff.swain df.diff          pvalue.swain.adj
#> <0 rows> (or 0-length row.names)
```

0 of 150 clusters with available adjusted p-values fell below .05.
