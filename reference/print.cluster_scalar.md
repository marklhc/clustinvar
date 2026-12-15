# Print a cluster_scalar object

Print a cluster_scalar object

## Usage

``` r
# S3 method for class 'cluster_scalar'
print(x, ...)
```

## Arguments

- x:

  A `cluster_scalar` object from
  [`cluster_scalar()`](https://marklhc.github.io/clustinvar/reference/cluster_scalar.md).

- ...:

  Unused.

## Value

Invisibly returns `x`. Prints a header (method, marker, number of
clusters), the MD Q test, and, for the profile method, the status,
accepted updates, the unscaled LR, any joint MLM comparisons or
unavailable diagnostics, and requested robust CFI estimates or their
unavailability.
