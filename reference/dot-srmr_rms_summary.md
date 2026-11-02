# Compute the sample-size-weighted RMS summary of per-cluster SRMR

`sqrt(sum(w_j * srmr_j^2) / sum(w_j))` over a cohort of clusters with
finite, nonnegative SRMR values and positive finite weights.

## Usage

``` r
.srmr_rms_summary(srmr, w)
```

## Arguments

- srmr:

  Numeric vector of per-cluster SRMR values (may contain NA).

- w:

  Numeric vector of weights (same length as `srmr`).

## Value

A list with `value` (the RMS summary or NA) and `n_used` (number of
values entering the summary).
