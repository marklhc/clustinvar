# Apply Swain correction to LRT results

Computes `chisq.diff.swain = chisq.diff * c_swain(df.diff, n_j, P)`
where the Swain correction factor is derived from the difference degrees
of freedom, the cluster sample size, and the number of observed
variables.

## Usage

``` r
.apply_swain_to_lrt(result_df, swain_info, P, n_minus = FALSE)
```

## Arguments

- result_df:

  Data frame with LRT results.

- swain_info:

  Data frame with `.df_r` and `.df_u` columns.

- P:

  Number of observed variables.

- n_minus:

  Logical. If `TRUE`, use `n_j - 1` as the effective sample size
  (coherent with the Wishart likelihood).

## Value

Data frame with added Swain-corrected difference columns.
