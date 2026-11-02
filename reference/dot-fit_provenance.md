# Capture fitting provenance from a lavaan fit

Records the estimator/test/likelihood/data-mode identity needed later to
verify that pooled indices (Stage C/D) combine statistics from
compatible fits. Reads the *effective* options of the fit actually used,
so overrides and fallback behavior are reflected.

## Usage

``` r
.fit_provenance(fit, lav_opts, is_wishart)
```

## Arguments

- fit:

  A fitted lavaan object, or `NULL` when the fit failed.

- lav_opts:

  Resolved lavaan options used for the fit (from
  [`.resolve_fit_measures()`](https://marklhc.github.io/clustinvar/reference/dot-resolve_fit_measures.md)),
  used as a fallback when `fit` is unavailable.

- is_wishart:

  Logical. `TRUE` if the resolved options intended the Wishart
  likelihood. Used only as a fallback when the fit's effective options
  are unavailable.

## Value

A named list with character elements:

- `estimator`: The original estimator requested (e.g., `"ML"`, `"MLR"`).

- `estimator.effective`: The effective lavaan estimator (usually `"ML"`
  for supported robust ML-family fits).

- `test`: The robust test family (e.g., `"standard"`,
  `"yuan.bentler.mplus"`, `"satorra.bentler"`, `"scaled.shifted"`).

- `likelihood`: `"wishart"` or `"normal"` (from the effective fit's
  options when available).

- `missing`: The lavaan missing-data mode (`"listwise"`, `"ml"`, ...).

- `categorical`: `"TRUE"`, `"FALSE"`, or `NA_character_` when the status
  is unknown.
