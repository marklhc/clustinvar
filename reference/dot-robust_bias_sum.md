# Compute the summed mean-bias contribution for raw robust statistics

A genuinely saturated block (`T = d = 0`) contributes exactly zero and
requires no estimable scaling factor. Other blocks require positive df
and a finite positive overall scaling factor. Zero df with nonzero
statistic, or any invalid required input, makes the result unavailable
rather than silently excluding a cluster.

## Usage

``` r
.robust_bias_sum(chisq, df, factor)
```

## Arguments

- chisq:

  Raw per-cluster chi-square statistics.

- df:

  Original per-cluster model degrees of freedom.

- factor:

  Overall per-cluster robust scaling factors.

## Value

A list with `bias` (sum of c_j\*d_j or NULL) and `reason`.
