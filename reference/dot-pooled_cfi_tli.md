# Compute pooled CFI/TLI from pooled target and baseline totals

Gate 0 approved formulas (boundary conventions included):
`CFI = 1 - max(T - D, 0) / max(T - D, T0 - D0, 0)` with CFI = 1 when the
denominator is zero; `TLI = 1 - ((T - D)/D) / ((T0 - D0)/D0)` with TLI =
NA when a required df or the baseline excess-ratio denominator is
nonpositive or undefined. TLI is not truncated.

## Usage

``` r
.pooled_cfi_tli(T_pooled, D_pooled, T0_pooled, D0_pooled)
```

## Arguments

- T_pooled:

  Pooled target statistic.

- D_pooled:

  Pooled target df (positive).

- T0_pooled:

  Pooled baseline statistic.

- D0_pooled:

  Pooled baseline df (positive).

## Value

A list with `cfi` and `tli` values (possibly NA).
