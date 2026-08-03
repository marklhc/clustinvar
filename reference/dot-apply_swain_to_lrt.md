# Apply Swain correction to LRT results

Computes `chisq.diff.swain = chisq0.swain - chisq1.swain` where each
Swain-corrected chi-square uses its own model's degrees of freedom.

## Usage

``` r
.apply_swain_to_lrt(result_df, swain_info, P)
```

## Arguments

- result_df:

  Data frame with LRT results.

- swain_info:

  Data frame with `.df_r` and `.df_u` columns.

- P:

  Number of observed variables.

## Value

Data frame with added Swain-corrected difference columns.
