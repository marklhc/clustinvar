# Summary of a cluster_fit object

Delegates to
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md)
to compute an omnibus pooled chi-square test.

## Usage

``` r
# S3 method for class 'cluster_fit'
summary(object, use_swain = TRUE, ...)
```

## Arguments

- object:

  A `cluster_fit` object.

- use_swain:

  Logical. If `TRUE` (default), use Swain-corrected columns when
  available. Passed to
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md).

- ...:

  Additional arguments passed to
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md),
  such as `chisq_col`. To summarize Yuan 2005 or Yuan 2015 statistics,
  pass `use_swain = FALSE` with the corresponding chi-square column,
  such as `"chisq.yuan2015"`, `"chisq.scaled.yuan2015"`, or
  `"chisq.yuan2005"` (legacy Yuan 2005).

## Value

The result of
[`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md),
typically a one-row data frame with class `"cluster_fit_pooled"`.
