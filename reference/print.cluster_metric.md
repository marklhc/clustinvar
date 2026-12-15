# Print a cluster_metric object

Print a cluster_metric object

## Usage

``` r
# S3 method for class 'cluster_metric'
print(x, ...)
```

## Arguments

- x:

  A `cluster_metric` object from
  [`cluster_metric()`](https://marklhc.github.io/clustinvar/reference/cluster_metric.md).

- ...:

  Unused.

## Value

Invisibly returns `x`. Prints a header (method, marker, number of
clusters), the MD Q test if available, and, for the profile method, the
status, accepted updates, any unscaled, unrestricted, or MLM scaled LR,
and requested robust CFI estimates or their unavailability.
