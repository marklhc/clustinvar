# Check whether robust pooled-index provenance is eligible

Conservative Stage D guard mirroring the Gate 0 support table: robust
pooled indices require complete continuous data, an effective ML
estimator, an original estimator in ML/MLM/MLR, and a supported
mean-bias robust test (`yuan.bentler`, `yuan.bentler.mplus`,
`satorra.bentler`). Shifted tests (`scaled.shifted`,
`mean.var.adjusted`), FIML missing-data handling (and its variants),
categorical outcomes, and any missing or unknown provenance field are
NOT eligible and must produce `NA` with a diagnostic in Stage D. Unknown
categorical status is not treated as continuous.

## Usage

``` r
.robust_provenance_guard(provenance)
```

## Arguments

- provenance:

  A named list as returned by
  [`.fit_provenance()`](https://marklhc.github.io/clustinvar/reference/dot-fit_provenance.md).

## Value

A list with `eligible` (logical) and `reason` (character, empty when
eligible).
