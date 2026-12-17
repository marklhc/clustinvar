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
evaluates eligibility). When a Yuan 2017 e20 statistic is selected,
scaled and ordinary pooled indices are withheld with diagnostics, while
experimental target-only robust-plus-Yuan2017 indices are available for
Wishart MLM; baseline columns are not required by validation, and
missing ingredients yield `NA` with a diagnostic.

## Usage

``` r
.validate_fit_indices(
  fit_indices,
  results,
  for_lrt = FALSE,
  is_fiml_sb = FALSE,
  yuan2017 = FALSE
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

- yuan2017:

  Logical. TRUE when the selected statistic is a Yuan 2017 e20 column;
  scaled and ordinary pooled indices are withheld, while experimental
  target-only robust-plus-Yuan2017 indices are available for Wishart
  MLM. Baseline columns are not required by validation; missing
  ingredients yield `NA` with a diagnostic.

## Value

NULL invisibly; errors on invalid requests.
