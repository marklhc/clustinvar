# Detect shifted or mean/variance-adjusted test families in provenance

Detect shifted or mean/variance-adjusted test families in provenance

## Usage

``` r
.has_shifted_test(provenance)
```

## Arguments

- provenance:

  A named list of per-cluster provenance lists, or `NULL`.

## Value

Logical scalar: `TRUE` when any known shifted test is present.
