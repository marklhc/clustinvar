# Apply a multiplicative small-sample correction to fit measures

Vectorized post-loop step that adds corrected versions of the
chi-square, p-value, and RMSEA columns as new columns with a `<suffix>`
(e.g. `chisq` gains a `chisq.yuan2005` counterpart). The base columns
are never overwritten or renamed, so uncorrected statistics remain
available alongside their corrected values.

## Usage

``` r
.apply_correction_columns(
  results,
  chisq_family,
  P,
  k,
  n_minus = FALSE,
  eligible = rep(TRUE, nrow(results)),
  configural_provenance = NULL,
  suffix,
  factor_fun,
  include_unscaled = TRUE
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

  Number of latent variables in the model.

- n_minus:

  Logical. If `TRUE`, the correction and the corrected RMSEA use
  `n_j - 1` as the effective sample size instead of `n_j`.

- eligible:

  Logical vector indicating verified covariance-only rows.

- configural_provenance:

  Optional per-row fit provenance for verifying saturated zero
  contributions in configural fits.

- suffix:

  Column suffix for the correction family (`"swain"` or `"yuan2005"` or
  `"yuan2015"`).

- factor_fun:

  Function computing the correction factor with signature
  `(df, n, p, k, n_minus)`.

- include_unscaled:

  Whether a nonstandard family should also correct the ordinary
  statistic, if present.

## Value

Data frame with the base columns unchanged and new columns added:

- `<chisq>.<suffix>`: corrected chi-square

- `<pvalue>.<suffix>`: p-value recomputed from the corrected chi-square

- `<rmsea>.<suffix>`: corrected RMSEA (`c_hat = 1`)

- `<rmsea.robust>.<suffix>`: corrected robust RMSEA (using the scaling
  factor as `c_hat`), only when the base robust RMSEA is finite and the
  scaled statistic is verified to use pure scaling

- `c.<suffix>`: the correction factor

- When the family is `"scaled"` and the unscaled `"chisq"` and `"df"`
  columns are also present, the unscaled statistics are corrected
  separately using the unscaled degrees of freedom. `c.<suffix>`
  continues to record the active family's factor.
