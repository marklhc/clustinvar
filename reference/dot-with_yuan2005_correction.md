# Add a Yuan 2005 correction to a cluster_fit object

Convenience wrapper around
[`.apply_yuan2005_correction()`](https://marklhc.github.io/clustinvar/reference/dot-apply_yuan2005_correction.md)
for adding `.yuan2005` columns to an existing `cluster_fit` object
without refitting. The number of observed variables, the active
chi-square family, and the likelihood are read from the object's
attributes; `k` is supplied by the caller.

## Usage

``` r
.with_yuan2005_correction(results, k, eligible = NULL)
```

## Arguments

- results:

  A `cluster_fit` object.

- k:

  Number of latent variables in the fitted model.

- eligible:

  Optional logical vector of rows eligible for the correction. Defaults
  to the verified covariance-only verdict recorded when ordinary Swain
  was enabled; retained lavaan fits are used when the verdict is absent.
  A saturated zero contribution requires a keyed, verified Swain
  saturation record or a new verification using a retained fit. A record
  can be reused after dropping the Swain columns if the base chi-square
  and df are retained. An explicit mask alone does not verify
  saturation. Rows that fail verification are left uncorrected.
  Admissibility remains visible in the base columns and does not by
  itself remove a correction.

## Value

A `cluster_fit` object with the Yuan 2005 columns added and a
`yuan2005_correction` attribute set to `TRUE`.
