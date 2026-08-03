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

A named list of lavaan objects keyed by cluster ID, or an error if no
lavaan objects were stored.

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
#> lavaan 0.7-2 ended normally after 71 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        12
#> 
#>   Number of observations                             5
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                 0.316
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.854
#> 
#> $`2`
#> lavaan 0.7-2 ended normally after 31 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        12
#> 
#>   Number of observations                            10
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                 3.049
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.218
#> 
#> $`3`
#> lavaan 0.7-2 ended normally after 22 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        12
#> 
#>   Number of observations                            15
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                 0.301
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.860
#> 
#> $`4`
#> lavaan 0.7-2 ended normally after 5782 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        12
#> 
#>   Number of observations                            20
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                 1.055
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.590
#> 
#> $`5`
#> lavaan 0.7-2 ended normally after 25 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        12
#> 
#>   Number of observations                             5
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                13.205
#>   Degrees of freedom                                 2
#>   P-value (Chi-square)                           0.001
#> 
```
