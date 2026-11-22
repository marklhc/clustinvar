# Prepare cluster-level parameter table for per-cluster fitting

Generalized wrapper that works with both two-level MCFA fits (has a
`level` column in the partable) and single-level fits. If the partable
has a `level` column, it filters to level == 1; otherwise uses the whole
table.

## Usage

``` r
.prepare_cluster_partable(
  fit,
  constraint,
  vars,
  lv_names = NULL,
  fiml_sb_test = FALSE
)
```

## Arguments

- fit:

  A fitted lavaan object.

- constraint:

  One of `"none"`, `"loadings"`, `"lv.variances"`, `"residuals"`, or
  `"all"` indicating the level of invariance to impose. Must already be
  resolved to a single string (e.g. via
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html) in the caller);
  this function does not perform argument matching itself.

- vars:

  Character vector of observed variable names.

- lv_names:

  Character vector of latent variable names, or `NULL`.

- fiml_sb_test:

  Whether the local fit requires a mean structure even if the reference
  was fitted without one.

## Value

A list with:

- `pta`: The cleaned parameter table ready for fitting.

- `run_do_fit`: Logical. If `FALSE`, use `do.fit = FALSE` (evaluating at
  estimates).

- `int_idx`: Indices of intercept parameters in the parameter table.

- `n_constrained`: Integer count of distinct pooled free parameters
  fixed to reference estimates and reused across clusters (for pooled df
  adjustment).
