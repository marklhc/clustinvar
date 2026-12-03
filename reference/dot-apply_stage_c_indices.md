# Attach Stage C optional indices to a pooled result

Computes the requested optional indices (pooled CFI/TLI, weighted-RMS
SRMR) and attaches `fit_index_methods` / `fit_index_notes` attributes.
Robust indices use raw target/baseline statistics and separate
model/baseline mean-bias terms only for the supported configural
provenance. Unsupported robust cases, including effective Swain
selection, produce NA with a diagnostic.

## Usage

``` r
.apply_stage_c_indices(
  cluster_results,
  pooled,
  fit_indices,
  columns,
  use_swain,
  n_constrained,
  omnibus,
  swain_saturated
)
```

## Arguments

- cluster_results:

  The original input (cluster_fit or data frame).

- pooled:

  The pooled one-row data frame built so far (its `df` already includes
  the caller's n_constrained adjustment).

- fit_indices:

  Character vector of requested optional indices (may be NULL or empty).

- columns:

  Output of `.pool_chisq_columns()` for the selected chi-square/df
  columns.

- use_swain:

  Logical as passed to
  [`pool_cluster_chisq()`](https://marklhc.github.io/clustinvar/reference/pool_cluster_chisq.md).

- n_constrained:

  Validated number of reused reference parameters.

- omnibus:

  Logical mask for the rows contributing to the omnibus.

- swain_saturated:

  Logical mask for verified saturated Swain contributors, whose zero-df
  targets may be matched with their baselines.

## Value

The pooled data frame with optional index columns and attributes added
(returned unchanged when no indices are requested).
