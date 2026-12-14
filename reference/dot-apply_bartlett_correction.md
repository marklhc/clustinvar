# Apply Bartlett correction to fit measures for all clusters

Vectorized post-loop step that adds Bartlett-corrected versions of the
chi-square, p-value, and RMSEA columns as new columns with a `.bartlett`
suffix. The base columns are never overwritten or renamed.

## Usage

``` r
.apply_bartlett_correction(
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

Data frame with the base columns unchanged and the Bartlett columns
added, following the same contract as
[`.apply_swain_correction()`](https://marklhc.github.io/clustinvar/reference/dot-apply_swain_correction.md).
