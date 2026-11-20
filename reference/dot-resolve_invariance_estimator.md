# Resolve estimator and likelihood controls for invariance fitting

Ordinary ML keeps the package's Wishart default. Robust ML aliases
default to the normal likelihood used by lavaan's robust corrections.
Covariance-moment input cannot identify a robust covariance, so robust
estimators are rejected there.

## Usage

``` r
.resolve_invariance_estimator(
  estimator = NULL,
  likelihood = NULL,
  moments = FALSE
)
```

## Arguments

- estimator:

  `NULL` (ordinary ML) or a supported robust ML alias.

- likelihood:

  `NULL`, `"wishart"`, or `"normal"`.

- moments:

  Logical. `TRUE` when fitting from covariance moments.

## Value

A list with `estimator`, `likelihood`, and `robust`.
