# Validate optional pooled fit-index requests

Stage B/C validation for the `fit_indices` argument. The supported
optional index names are fixed by the API contract; unknown names are
rejected with an informative error. Requesting `cfi` or `tli` requires
per-cluster baseline chi-square/df columns, which
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
collects only when baseline-relative measures were requested; when the
needed columns are absent, an error with actionable guidance is raised.
The reserved robust indices (`rmsea.robust`, `cfi.robust`, `tli.robust`)
pass validation and return `NA` columns with diagnostics (Stage D
evaluates eligibility).

## Usage

``` r
.validate_fit_indices(
  fit_indices,
  results,
  for_lrt = FALSE,
  is_fiml_sb = FALSE
)
```

## Arguments

- fit_indices:

  Character vector or NULL.

- results:

  The cluster_results input (used to check column availability).

- for_lrt:

  Logical. TRUE when called on a cluster_lrt object.

- is_fiml_sb:

  Logical. TRUE when the selected statistic is SB-FIML; matching
  baseline indices are unavailable regardless of stored columns.

## Value

NULL invisibly; errors on invalid requests.
