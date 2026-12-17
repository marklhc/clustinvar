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
  chisq_family = NULL,
  is_wishart = FALSE,
  complete_data = !anyNA(data_j),
  check_swain = FALSE,
  verify_zero_df = FALSE,
  check_identification = FALSE,
  check_yuan2005 = FALSE,
  check_yuan2015 = FALSE,
  check_yuan2017 = FALSE
)
```

## Arguments

- data_j:

  Data frame for this cluster (only the observed variables).

- model_input:

  Model specification: a parameter table (for constraint `"loadings"` or
  `"all"`) or original model syntax/partable (for constraint `"none"`).

- lav_opts:

  Resolved lavaan options, used as provenance fallback when the fit
  object is unavailable (passed to
  [`.fit_provenance()`](https://marklhc.github.io/clustinvar/reference/dot-fit_provenance.md)).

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

- is_wishart:

  Logical. `TRUE` if the fits use the Wishart likelihood (passed to
  [`.fit_provenance()`](https://marklhc.github.io/clustinvar/reference/dot-fit_provenance.md)).

- complete_data:

  Logical. Whether the original, model-relevant observations for this
  cluster were complete before lavaan missing-data handling.

- check_swain:

  Logical. Whether to verify ordinary Swain eligibility using the
  effective local fit.

- verify_zero_df:

  Logical. Whether to check that a zero-df covariance model spans the
  full covariance moment space.

- check_identification:

  Logical. Whether to verify local identification of the conditional
  scalar model.

- check_yuan2005:

  Logical. Whether to collect eligibility and dimensions for public Yuan
  2005 from the effective fit.

- check_yuan2015:

  Logical. Whether to verify the effective local test for the Yuan,
  Tian, and Yanagihara (2015) correction.

- check_yuan2017:

  Logical. Whether to retain the optional SB-FIML spectrum for the
  complete-data Yuan 2017 correction.

## Value

A list with:

- `fm`: Named numeric vector of fit measures (or `NULL` if fitting
  failed).

- `fit`: The fitted lavaan object (or `NULL` if fitting failed).

- `n_j`: Retained sample size for a successful fit.

- `note`: Character string describing any issues, or empty string if
  none.

- `swain_issue`: Character string explaining why ordinary Swain is
  unavailable, or empty if it was verified. Absent if not checked.

- `yuan2005_info`: Eligibility and dimensions for public Yuan 2005 when
  requested.

- `yuan2015_info`: Verified covariance test or an ineligibility reason.

- `sb`: Internal SB-FIML record for Yuan 2017, when requested.

- `admissible`: Logical. `TRUE` if the cluster fit is structurally
  valid.

- `admissibility_note`: Character string explaining why inadmissible, or
  empty string if admissible.

- `provenance`: Named list of fitting provenance (estimator, robust
  test, likelihood, missing mode, categorical status) from the effective
  fit, or `NULL` on early-return failure paths.
