# Inject dependent fit measures for chi-square-based requests

When a user requests chi-square (or its scaled variant), this ensures
that df and pvalue are also included. Additionally, if scaling is
needed, the scaling factor is injected.

## Usage

``` r
.inject_dependent_fit_measures(fit_measures, is_scaled)
```

## Arguments

- fit_measures:

  Character vector of requested fit measures.

- is_scaled:

  Logical indicating whether the estimator is robust/scaled.

## Value

Character vector with dependency measures added as needed.
