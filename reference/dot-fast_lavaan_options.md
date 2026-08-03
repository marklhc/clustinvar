# Build fast-fit option list for cluster-level fitting

When only fit measures are needed (not standard errors or other
diagnostics), these options speed up the fitting process significantly.

## Usage

``` r
.fast_lavaan_options(fit_measures)
```

## Arguments

- fit_measures:

  Character vector of requested fit measure names. Used to determine
  whether log-likelihood is required.

## Value

List of fast-fit options for
[`lavaan()`](https://rdrr.io/pkg/lavaan/man/lavaan.html).
