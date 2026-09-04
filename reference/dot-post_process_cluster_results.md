# Apply post-assembly processing to cluster fit results

Shared by both
[`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
and
[`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
Applies the Swain small-sample correction (if enabled) and the p-value
adjustment to the assembled results data frame.

## Usage

``` r
.post_process_cluster_results(results, swain_enabled, chisq_family, P, adjust)
```

## Arguments

- results:

  Assembled results data frame from
  [`.assemble_cluster_results()`](https://marklhc.github.io/clustinvar/reference/dot-assemble_cluster_results.md).

- swain_enabled:

  Logical. If `TRUE`, apply the Swain correction.

- chisq_family:

  Named list with `chisq` and `df` element names, as returned by
  [`.detect_chisq_family()`](https://marklhc.github.io/clustinvar/reference/dot-detect_chisq_family.md).

- P:

  Number of observed variables in the model (used by the Swain
  correction).

- adjust:

  P-value adjustment method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html).

## Value

The processed results data frame.
