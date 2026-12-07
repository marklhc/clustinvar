# Extract the estimator signature from stored cluster fits

Used to verify that two `cluster_fit` objects used compatible estimators
before a likelihood-ratio comparison. Reads the original estimator
choice (`estimator.orig`) and the robust `test` from the first valid
per-cluster lavaan fit. The resolved `estimator` option is not used
because lavaan collapses all robust variants (MLR, MLM, ...) to `"ML"`.

## Usage

``` r
.lrt_estimator_signature(fits)
```

## Arguments

- fits:

  Named list of per-cluster lavaan objects (some possibly `NULL` or
  `"try-error"`).

## Value

A named character vector with elements `estimator`, `test`,
`standard.test`, and `scaled.test`. The last two elements identify a
selected Browne test (empty otherwise). Returns `NULL` if no valid
lavaan fit is available.
