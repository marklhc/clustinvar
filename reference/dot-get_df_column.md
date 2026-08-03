# Get the df column name from a cluster_fit object

Get the df column name from a cluster_fit object

## Usage

``` r
.get_df_column(fit)
```

## Arguments

- fit:

  A `cluster_fit` object.

## Value

Character string of the base df column name (`"df"` or `"df.scaled"`).
Returns `NA_character_` if not found.
