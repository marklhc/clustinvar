# Unwrap a fitted lavaan object from an `efaList`

Extracts the single lavaan solution when EFA returns an `efaList`.

## Usage

``` r
.unwrap_efa_fit(fit)
```

## Arguments

- fit:

  A fitted object, possibly of class `"efaList"`.

## Value

A `lavaan` object (or the original `fit` if not an `"efaList"`).
