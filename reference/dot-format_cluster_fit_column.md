# Format a single column for cluster_fit printing

Uses [`format.pval()`](https://rdrr.io/r/base/format.pval.html) for
p-value columns (so very small values display as `"< 0.001"` rather than
expanding to many decimal places). Numeric cluster IDs and counts are
not rounded; other statistics are formatted per value.

## Usage

``` r
.format_cluster_fit_column(col, colname, digits)
```

## Arguments

- col:

  A numeric vector.

- colname:

  Column name (character).

- digits:

  Number of significant digits.

## Value

A character vector suitable for printing.
