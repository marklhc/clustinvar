# Access Stored Per-Cluster Lavaan Objects

Retrieves the named list of per-cluster fitted lavaan objects stored as
an attribute on a `cluster_fit` object. Only available when
`return_lavaan = TRUE` was passed to
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).

## Usage

``` r
cluster_lavaan_fits(x)
```

## Arguments

- x:

  A `cluster_fit` object produced with `return_lavaan = TRUE`.

## Value

The stored list of lavaan objects, normally named by cluster ID. A named
`NULL` entry means that the fit for that cluster failed or is
unavailable. An error is raised if no list was stored.

## Details

A legacy list with no names is keyed on read only when it has one entry
per row and all row cluster IDs are valid and unique. This also works
when a column projection has preserved the row IDs. Partially named or
unalignable lists are not keyed by position. The stored attribute is not
modified.

## Examples

``` r
library(lavaan)
demo_subset <- Demo.twolevel[Demo.twolevel$cluster <= 5, ]
model <- '
  level: 1
    fw =~ y1 + y2 + y3 + y4
  level: 2
    y1 ~~ y2 + y3 + y4
    y2 ~~ y3 + y4
    y3 ~~ y4
'
fit <- lavaan::cfa(
  model,
  data = demo_subset,
  cluster = "cluster"
)
#> Warning: lavaan->lav_model_vcov():  
#>    The variance-covariance matrix of the estimated parameters (vcov) does not 
#>    appear to be positive definite! The smallest eigenvalue (= -5.318029e-03) 
#>    is smaller than zero. This may be a symptom that the model is not 
#>    identified.
cf <- cluster_fit(fit, return_lavaan = TRUE)
cluster_lavaan_fits(cf)
#> $`1`
#> lavaan 0.7-4 ended normally after 81 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        12
#> 
#>   Number of observations                             5
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                 0.253
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.881
#>                                                       
#>   Browne's residual (NT model-based) test             
#>   Test statistic                                 0.250
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.883
#> 
#> $`2`
#> lavaan 0.7-4 ended normally after 34 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        12
#> 
#>   Number of observations                            10
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                 2.744
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.254
#>                                                       
#>   Browne's residual (NT model-based) test             
#>   Test statistic                                 2.063
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.356
#> 
#> $`3`
#> lavaan 0.7-4 ended normally after 20 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        12
#> 
#>   Number of observations                            15
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                 0.281
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.869
#>                                                       
#>   Browne's residual (NT model-based) test             
#>   Test statistic                                 0.266
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.875
#> 
#> $`4`
#> NULL
#> 
#> $`5`
#> lavaan 0.7-4 ended normally after 24 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        12
#> 
#>   Number of observations                             5
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                10.564
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.005
#>                                                       
#>   Browne's residual (NT model-based) test             
#>   Test statistic                                 3.778
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.151
#> 
```
