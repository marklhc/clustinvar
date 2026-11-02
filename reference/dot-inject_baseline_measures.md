# Inject baseline chi-square/df measures for pooled CFI/TLI support

When the user requests fit measures that need a baseline model (CFI,
TLI, and friends), pooled CFI/TLI computation (a later stage) needs BOTH
the target statistics and the baseline statistics. This ensures the
target chi-square/df (raw and, for robust estimators, scaled variants
and scaling factors) and the baseline chi-square/df (with matching
family columns) are collected too. No additional refits are triggered:
the baseline statistics ride on the per-cluster fits, which lavaan
computes in the same fit when `baseline = TRUE`.

## Usage

``` r
.inject_baseline_measures(fit_measures, is_scaled)
```

## Arguments

- fit_measures:

  Character vector of resolved fit measure names.

- is_scaled:

  Logical indicating whether the estimator is robust/scaled.

## Value

Character vector with target and baseline columns added as needed.
