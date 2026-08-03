# Detect which chi-square family is present in the requested measures

Identifies which chi-square triple (unscaled vs scaled) is present and
returns the literal lavaan names that should be used, without renaming
anything.

## Usage

``` r
.detect_chisq_family(fit_measures)
```

## Arguments

- fit_measures:

  Character vector of requested fit measure names.

## Value

A list with:

- `family`: `"ml"` if unscaled, `"scaled"` if scaled, or `NULL` if
  neither.

- `chisq`: Raw name for chi-square (e.g., `"chisq"` or
  `"chisq.scaled"`), or `NULL`.

- `df`: Raw name for df (e.g., `"df"` or `"df.scaled"`), or `NULL`.

- `pvalue`: Raw name for p-value, or `NULL`.

- `rmsea`: Raw name for RMSEA, or `NULL`.

- `rmsea.robust`: Raw name for robust RMSEA (e.g., `"rmsea.robust"`), or
  `NULL`.

- `scaling.factor`: Raw name for scaling factor, or `NULL`.
