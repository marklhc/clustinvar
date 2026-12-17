# Apply post-assembly processing to cluster fit results

Shared by both
[`cluster_fit.lavaan()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
and
[`cluster_fit.data.frame()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md).
Applies the selected small-sample correction (if enabled) and the
p-value adjustment to the assembled results data frame.

## Usage

``` r
.post_process_cluster_results(
  results,
  swain_enabled,
  chisq_family,
  P,
  adjust,
  n_minus = FALSE,
  swain_issue = NULL,
  configural_provenance = NULL,
  yuan2005_info = NULL,
  yuan2005_indices = character(),
  yuan2015_info = NULL,
  yuan2017_info = NULL,
  yuan2017_indices = character()
)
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

  Number of observed variables in the model.

- adjust:

  P-value adjustment method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html).

- n_minus:

  Logical. If `TRUE`, corrections use `n_j - 1` as the effective sample
  size (for coherence with the Wishart likelihood's `(n_j - 1)`-based
  reference chi-square). Default `FALSE`.

- swain_issue:

  Optional character vector of reasons why the ordinary correction is
  unavailable in each row; `""` indicates a successful check and `NA`
  indicates no check.

- configural_provenance:

  Optional per-row fit provenance, supplied only for configural fits to
  verify eligibility for saturated zero contributions.

- yuan2005_info:

  Optional list of per-fit Yuan 2005 eligibility and dimension records.
  Supplying it selects Yuan 2005.

- yuan2005_indices:

  Requested experimental target-only Yuan 2005 index names.

- yuan2015_info:

  Optional verified per-fit records for the 2015 correction.

- yuan2017_info:

  Optional verified per-fit records for the 2017 correction.

- yuan2017_indices:

  Character vector of requested local Wishart Yuan 2017 indices.

## Value

The processed results data frame.
