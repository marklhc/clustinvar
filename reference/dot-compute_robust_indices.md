# Compute robust pooled RMSEA/CFI/TLI for an included cluster cohort

Uses raw target and baseline statistics and each side's own overall
robust scaling factors. The cohort is fixed by the selected omnibus
pooling inputs; missing robust ingredients make the requested index
unavailable rather than shrinking the cohort. Baseline ingredients are
required only for CFI and TLI, not robust RMSEA.

## Usage

``` r
.compute_robust_indices(
  results,
  rows,
  fit_indices,
  likelihood,
  selected_chisq_col,
  swain = FALSE
)
```

## Arguments

- results:

  The per-cluster results.

- rows:

  Integer rows in the selected omnibus cohort.

- fit_indices:

  Requested robust index names.

- likelihood:

  Effective likelihood convention.

- selected_chisq_col:

  Effective selected target statistic column.

- swain:

  Whether to compute the experimental Swain variant.

## Value

A list with index values and named `methods`/`notes` vectors.
