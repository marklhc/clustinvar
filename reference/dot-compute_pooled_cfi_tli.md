# Compute Stage C pooled indices for a cluster_fit-shaped input

Matches target and baseline cohorts on cluster IDs (rows with finite
target AND baseline statistics/df AND valid n_j), pools the totals over
that matched cohort, and applies the selected-statistic Swain
convention: when `use_swain` is active and Swain-corrected columns
exist, the corrected target and baseline columns are used as-is (they
were corrected once per cluster); no factor is reapplied. The pooled
target df D is the cohort df sum minus `n_con` (the caller's
`n_constrained` adjustment, which is a global count of shared parameters
and therefore applies to any cohort of the same constrained fits).

## Usage

``` r
.compute_pooled_cfi_tli(
  results,
  target_col,
  ok,
  use_swain,
  n_con = 0L,
  P = NULL,
  is_wishart = FALSE
)
```

## Arguments

- results:

  A data frame with columns `cluster`, `n_j`, the selected target
  chi-square/df columns (base and, optionally, `.swain`), and the
  matching-family baseline pair: `baseline.chisq`/`baseline.df` for the
  unscaled family, or `baseline.chisq.scaled`/`baseline.df.scaled` for
  the scaled family (the families are never mixed).

- target_col:

  The selected chi-square column, including a `.swain` suffix if the
  Swain-corrected statistics are selected.

- ok:

  Logical mask for the matched target and baseline cohort.

- use_swain:

  Logical. Reports an uncorrected fallback when the caller requested
  Swain but no Swain-corrected column was selected.

- n_con:

  Integer. Number of pooled parameters to subtract from the cohort
  target df (the `n_constrained` adjustment; 0 for unconstrained).

- P:

  Number of observed variables (required to compute the baseline Swain
  factor when a Swain-corrected target column is selected).

- is_wishart:

  Logical. TRUE when the Wishart likelihood is in effect (the baseline
  Swain factor then uses `n_j - 1` as the effective sample size).

## Value

A list with:

- `cfi`, `tli`: pooled values or NA with a `note` explaining NA results.

- `methods`, `notes`: named character vectors keyed by requested index.
