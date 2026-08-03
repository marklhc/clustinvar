# Detect if a fit uses a scaled/robust estimator

Checks the lavaan options for any robust test specification.

## Usage

``` r
.is_scaled_estimator(lav_opts)
```

## Arguments

- lav_opts:

  A list of lavaan options (from
  [`.clean_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-clean_lavaan_options.md)
  or similar).

## Value

Logical. `TRUE` if a robust (scaled) estimator is detected.
