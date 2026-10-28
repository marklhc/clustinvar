# Summary of a cluster_lrt object

Delegates to
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
to compute an omnibus pooled chi-square test across clusters.

## Usage

``` r
# S3 method for class 'cluster_lrt'
summary(object, ...)
```

## Arguments

- object:

  A `cluster_lrt` object.

- ...:

  Additional arguments passed to
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md),
  such as `use_swain`.

## Value

The result of
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md),
typically a one-row data frame with class `"cluster_fit_pooled"`.
