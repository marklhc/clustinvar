# Check ordinary pooled CFI/TLI cohort compatibility

The ordinary incremental indices combine target and baseline statistics
from the same fits, so the included clusters must have unique, known IDs
and homogeneous fitting provenance (likelihood convention and robust
test family must not differ across the cohort). Plain data frames
without provenance metadata are accepted (compatibility convention), but
any available provenance must be internally consistent.

## Usage

``` r
.ordinary_cfi_tli_eligibility(results, rows)
```

## Arguments

- results:

  The cluster_fit-shaped input.

- rows:

  Integer row indices of the candidate cohort (complete target and
  baseline pairs).

## Value

A list with `eligible` and `reason`.
