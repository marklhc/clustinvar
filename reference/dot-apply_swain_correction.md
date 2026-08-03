# Apply Swain correction to fit measures for all clusters

Vectorized post-loop step that updates chi-square, p-value, and RMSEA
columns with their Swain-corrected values, and renames the corrected
columns with a `_swain`/`.swain` suffix.

## Usage

``` r
.apply_swain_correction(results, chisq_family, P)
```

## Arguments

- results:

  Data frame with one row per cluster, containing raw lavaan fit-measure
  columns (before any Swain-related renaming).

- chisq_family:

  List as returned by
  [`.detect_chisq_family()`](https://marklhc.github.io/clustinvar/reference/dot-detect_chisq_family.md),
  indicating which chi-square family is active (`"ml"` or `"scaled"`)
  and the raw names.

- P:

  Number of observed variables.

## Value

Data frame with Swain-corrected values in place of the base
chisq/pvalue/rmsea columns, and those columns renamed with a
`_swain`/`.swain` suffix. A new `c_swain` column holds the correction
factor.
