# Check if a cluster fit is valid for Swain correction

A fit is valid if it converges, has no errors, and for scaled
estimators, the scaling factor is present and non-missing.

## Usage

``` r
.is_valid_cluster_fit(fit, is_scaled)
```

## Arguments

- fit:

  A fitted lavaan object or "try-error".

- is_scaled:

  Logical. If `TRUE`, also check that the scaling factor is present and
  valid.

## Value

Logical indicating whether the fit is valid.
