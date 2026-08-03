# Identify the chi-square column name in a pooled results data frame

Looks for chi-square columns by pattern matching. Prioritizes:

1.  Swain-corrected columns (chisq.scaled.swain, chisq.diff.swain,
    chisq.swain)

2.  Scaled columns (chisq.scaled, chisq.diff.pooled)

3.  Unscaled columns (chisq)

## Usage

``` r
.identify_chisq_col(df)
```

## Arguments

- df:

  A data frame from pool_cluster_chisq().

## Value

Character string naming the chi-square column.
