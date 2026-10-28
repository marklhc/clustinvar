# Clean lavaan options for cluster-level fitting

Removes internal options and restores the original estimator name, so
robust estimators retain their estimator-specific settings in subsequent
fits.

## Usage

``` r
.clean_lavaan_options(fit)
```

## Arguments

- fit:

  A fitted lavaan object.

## Value

List of cleaned options (without dot-prefixed keys, `"cmd"`,
`"model.type"`, `"optim.bounds"`, `"estimator.orig"`, and
`"rotation.args"`).
