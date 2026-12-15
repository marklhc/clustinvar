# Add a Bartlett correction to a cluster_fit object

Convenience wrapper around
[`.apply_correction_columns()`](https://marklhc.github.io/clustinvar/reference/dot-apply_correction_columns.md)
for adding `.bartlett` columns to an existing `cluster_fit` object
without refitting. Bartlett's correction is the reference point for the
Yuan (2005) correction and is included for comparison; it is not a
recommended applied correction.

## Usage

``` r
.with_bartlett_correction(results, k, eligible = NULL)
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

A `cluster_fit` object with the Bartlett columns added and a
`bartlett_correction` attribute set to `TRUE`.
