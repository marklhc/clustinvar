# Detect shifted tests from either provenance or retained robust-test metadata

Detect shifted tests from either provenance or retained robust-test
metadata

## Usage

``` r
.has_shifted_test_object(x)
```

## Arguments

- x:

  A `cluster_fit`-like object with optional `provenance` and
  `robust_test` attributes.

## Value

Logical scalar: `TRUE` when any known shifted test is identified.
