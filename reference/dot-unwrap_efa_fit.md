# Unwrap a fitted lavaan object from an `efaList`

[`lavaan::efa()`](https://rdrr.io/pkg/lavaan/man/efa.html) does not
return a `lavaan` object directly; it returns an `"efaList"` (a list
with one `lavaan`-classed element per requested number of factors, plus
a `loadings` element). Since
[`cluster_fit()`](https://marklhc.github.io/clustinvar/reference/cluster_fit.md)
fits a single EFA solution per cluster, this extracts that one `lavaan`
fit. If `fit` is not an `"efaList"`, it is returned unchanged (e.g., for
`cfa`/`sem`/`lavaan` fit functions, or a `"try-error"` from a failed
fit).

## Usage

``` r
.unwrap_efa_fit(fit)
```

## Arguments

- fit:

  A fitted object, possibly of class `"efaList"`.

## Value

A `lavaan` object (or the original `fit` if not an `"efaList"`).
