# Prepare cluster-level parameter table for per-cluster fitting

Generalized wrapper that works with both multilevel MCFA fits and
single-level fits. For multilevel references it keeps the within-level
block and uses between-level reference means for the scalar constraints.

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

  One of `"none"`, `"loadings"`, `"intercepts"`, `"lv.means"`,
  `"lv.variances"`, `"residuals"`, or `"all"`. Must already be resolved
  to a single string (e.g. via
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html) in the caller).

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

- `int_idx`: Indices of observed intercepts eligible for the local
  sample-mean plug-in when not refitting.

- `n_constrained`: Integer count of distinct pooled free parameters
  fixed to reference estimates and reused across clusters (for pooled df
  adjustment).

- `reference_df_issue`: Reason the reference df adjustment is
  unavailable, or `NULL`.
