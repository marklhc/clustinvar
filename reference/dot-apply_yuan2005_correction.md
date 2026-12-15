# Apply Yuan 2005 correction to fit measures for all clusters

Vectorized post-loop step that adds Yuan 2005-corrected versions of the
chi-square, p-value, and RMSEA columns as new columns with a `.yuan2005`
suffix. The base columns are never overwritten or renamed, so
uncorrected statistics remain available alongside their corrected
values.

## Usage

``` r
.apply_yuan2005_correction(
  results,
  chisq_family,
  P,
  k,
  n_minus = FALSE,
  eligible = rep(TRUE, nrow(results)),
  configural_provenance = NULL
)
```

## Arguments

- results:

  Data frame with one row per cluster, containing the base lavaan
  fit-measure columns.

- chisq_family:

  List as returned by
  [`.detect_chisq_family()`](https://marklhc.github.io/clustinvar/reference/dot-detect_chisq_family.md),
  indicating which chi-square family is active and the raw names.

- P:

  Number of observed variables.

- k:

  Number of latent variables in the fitted model.

- n_minus:

  Logical. If `TRUE`, the correction and the corrected RMSEA use
  `n_j - 1` as the effective sample size instead of `n_j`.

- eligible:

  Logical vector indicating verified covariance-only rows.

- configural_provenance:

  Optional per-row fit provenance for verifying saturated zero
  contributions in configural fits.

## Value

Data frame with the base columns unchanged and the Yuan 2005 columns
added, following the same contract as
[`.apply_swain_correction()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_correction.md).

## Details

The correction factor is applied to each cluster's statistic using the
same degrees of freedom, sample size, and observed-variable count as the
Swain correction. The number of latent variables is supplied by the
caller because it is a property of the fitted model rather than of the
cluster row.
