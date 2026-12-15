# Apply Swain correction to fit measures for all clusters

Vectorized post-loop step that adds Swain-corrected versions of the
chi-square, p-value, and RMSEA columns as new columns with a `.swain`
suffix (e.g., `chisq` gains a `chisq.swain` counterpart). The base
columns are never overwritten or renamed, so uncorrected statistics
remain available alongside their corrected values.

## Usage

``` r
.apply_swain_correction(
  results,
  chisq_family,
  P,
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
  indicating which chi-square family is active (`"ml"` or `"scaled"`)
  and the raw names.

- P:

  Number of observed variables.

- n_minus:

  Logical. If `TRUE`, the Swain correction and the corrected RMSEA use
  `n_j - 1` as the effective sample size instead of `n_j`. Use `TRUE`
  when the per-cluster fits used the Wishart likelihood
  (`likelihood = "wishart"`), so the correction is coherent with the
  `(n_j - 1)`-based reference chi-square.

- eligible:

  Logical vector indicating verified covariance-only rows.

- configural_provenance:

  Optional per-row fit provenance for verifying saturated zero
  contributions in configural fits.

## Value

Data frame with the base columns unchanged and new columns added:

- `<chisq>.swain`: Swain-corrected chi-square

- `<pvalue>.swain`: p-value recomputed from the corrected chi-square

- `<rmsea>.swain`: Swain-corrected RMSEA (`c_hat = 1`)

- `<rmsea.robust>.swain`: Swain-corrected robust RMSEA (using the
  scaling factor as `c_hat`), only when base robust RMSEA is finite and
  the scaled statistic is verified to use pure scaling

- `c.swain`: the correction factor

- When the family is `"scaled"` and the unscaled `"chisq"` and `"df"`
  columns are also present, the unscaled statistics are corrected
  separately using the unscaled degrees of freedom. `c.swain` continues
  to record the active family's factor.
