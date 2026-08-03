# Create a cluster_lrt object

Wraps a data frame of per-cluster LRT results with metadata attributes.

## Usage

``` r
new_cluster_lrt(df, swain_correction, adjust)
```

## Arguments

- df:

  Data frame with one row per cluster.

- swain_correction:

  Logical. Whether Swain correction was applied.

- adjust:

  Character. P-value adjustment method used.

## Value

A `data.frame` with additional class `"cluster_lrt"` and metadata
attributes.
