# Fit model for a single cluster

Fits the model to one cluster's data with the prepared model input and
options. Handles FIML intercept injection bypass and
expected-information fallback. Generalized to work with any lavaan
fitting function (e.g.,
[`lavaan::cfa`](https://rdrr.io/pkg/lavaan/man/cfa.html),
[`lavaan::sem`](https://rdrr.io/pkg/lavaan/man/sem.html),
[`lavaan::efa`](https://rdrr.io/pkg/lavaan/man/efa.html)).

## Usage

``` r
.fit_one_cluster(
  data_j,
  model_input,
  lav_opts,
  run_do_fit,
  int_idx,
  is_scaled,
  fit_measures,
  P,
  fit_function = lavaan::lavaan,
  fit_function_args = list(),
  chisq_family = NULL
)
```

## Arguments

- data_j:

  Data frame for this cluster (only the observed variables).

- model_input:

  Model specification: a parameter table (for constraint `"loadings"` or
  `"all"`) or original model syntax/partable (for constraint `"none"`).

- lav_opts:

  Cleaned lavaan options from
  [`.clean_lavaan_options()`](https://marklhc.github.io/clustinvar/reference/dot-clean_lavaan_options.md)
  plus fast-fit options.

- run_do_fit:

  Logical. If `FALSE`, evaluate at reference estimates without
  re-fitting (`do.fit = FALSE`).

- int_idx:

  Indices of intercept parameters (for FIML bypass). May be empty or
  `NULL` when not needed.

- is_scaled:

  Logical indicating if estimator is robust/scaled.

- fit_measures:

  Character vector of requested fit measure names.

- P:

  Number of observed variables in the model (used for the small cluster
  size check `n_j <= P`).

- fit_function:

  The lavaan fitting function to call. Defaults to
  [`lavaan::lavaan`](https://rdrr.io/pkg/lavaan/man/lavaan.html). Set to
  other functions like
  [`lavaan::cfa`](https://rdrr.io/pkg/lavaan/man/cfa.html) or
  [`lavaan::efa`](https://rdrr.io/pkg/lavaan/man/efa.html) for
  non-standard model types.

- fit_function_args:

  Named list of additional arguments passed to `fit_function` for each
  cluster (e.g., `nfactors` and `rotation` for
  [`lavaan::efa`](https://rdrr.io/pkg/lavaan/man/efa.html)). Defaults to
  an empty list.

- chisq_family:

  Named list with `chisq` and `df` element names, or `NULL`. Used by the
  admissibility check to verify required pooling columns are present.

## Value

A list with:

- `fm`: Named numeric vector of fit measures (or `NULL` if fitting
  failed).

- `fit`: The fitted lavaan object (or `NULL` if fitting failed).

- `n_j`: Retained sample size for a successful fit.

- `note`: Character string describing any issues, or empty string if
  none.

- `admissible`: Logical. `TRUE` if the cluster fit is structurally
  valid.

- `admissibility_note`: Character string explaining why inadmissible, or
  empty string if admissible.
