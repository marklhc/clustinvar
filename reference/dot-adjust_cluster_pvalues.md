# Adjust p-values across clusters using multiple testing correction

Adjust p-values across clusters using multiple testing correction

## Usage

``` r
.adjust_cluster_pvalues(results, method)
```

## Arguments

- results:

  Data frame of per-cluster fit results.

- method:

  Adjustment method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). If
  `"none"` or `NULL`, returns `results` unchanged.

## Value

Data frame with additional `.adj` columns for each p-value column found.
