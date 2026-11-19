# `cluster_fit()` cannot be applied to an existing `cluster_fit` object

This method is an error guard. Use
[`cluster_invariance()`](https://marklhc.github.io/clustinvar/reference/cluster_invariance.md)
for invariance analysis or
[`filter_clusters()`](https://marklhc.github.io/clustinvar/reference/filter_clusters.md)
to select clusters.

## Usage

``` r
# S3 method for class 'cluster_fit'
cluster_fit(x, ...)
```

## Arguments

- x:

  A `cluster_fit` object.

- ...:

  Unused.

## Value

This method always raises an error.
