# Westhoff EMA: calibration of a timestamp-aware static CFA test

R 4.6.2; lavaan 0.7.3; sandwich 3.1.3; openesm 0.2.1. 113 schedules, 20 independent replicates per schedule/scenario, 8 workers.

Source: [Westhoff (2024), openESM dataset 0008](https://openesmdata.org/datasets/0008_westhoff/), data and metadata versions 2.0.0. Calibration uses only schedules: retain observations with ID, study day, and all four affect items available. No CFA tests were run on the observed item values.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 WESTHOFF_REPS=20 WESTHOFF_CORES=8 Rscript --vanilla data-raw/sim_westhoff_ts_cfa.R
```

## Timestamp audit

|quantity                          |      0%|   10%|   50%|    90%|   100%|
|:---------------------------------|-------:|-----:|-----:|------:|------:|
|Answered prompts per person       |   75.00| 87.00| 99.00| 104.00| 105.00|
|Observed study days per person    |   19.00| 21.00| 21.00|  21.00|  21.00|
|Within-day response gaps (h)      |    0.02|  1.73|  3.06|   4.56|  12.15|
|Between-day response gaps (h)     |    8.67| 10.87| 12.26|  14.79|  72.54|
|Response minus scheduled (h)      |   -0.20|  0.05|  0.40|   1.59|   3.67|
|Response minus survey start (min) | -174.50|  1.35|  2.30|   5.57| 244.90|

The main clock is recorded response time. Scheduled-time HAC is a proxy-clock sensitivity check on the same outcomes generated at response times. The timing fields are not interchangeable; review anomalous delays before analyzing real outcomes.

### Time-of-day descriptives

Mean deviation from each person's overall mean at each scheduled beep slot (original 0–100 scale), weighting participants equally within slot. These descriptives use answered prompts and are not tests of diurnal effects; no detrending was used in calibration.

| beep| depressed| anxious| stressed| angry|
|----:|---------:|-------:|--------:|-----:|
|    1|     -0.89|    0.42|     0.61| -0.53|
|    2|     -0.13|    0.41|     2.46|  0.47|
|    3|      0.25|    0.32|     1.96|  0.00|
|    4|      0.52|   -0.24|    -0.33|  0.20|
|    5|      0.22|   -0.90|    -4.82| -0.13|

## Simulation and decision rule

The null is a four-item, one-factor lag-zero covariance model (loadings .8; factor and residual variances 1; 2 df). Independent Gaussian OU components use exact transitions on the observed response times. A half-life of zero means white noise. The `iid` scenario is all white; other scenarios use a 4-hour factor half-life. Residual half-lives are zero for `factor_only`, common 2 or 12 hours where named, and 1, 2, 4, 12 hours for `residual_unequal`. The heavy-tailed scenario adds independent lognormal row scales with unit second moment to the 2-hour residual scenario. It tests non-Gaussian fourth moments, not Westhoff's observed floor effects.

The same Gaussian ML discrepancy is reused for every correction. Elapsed-time Bartlett windows use 6, 12 or 24 hours, each with SB and scaled-shifted (SS) references. Index QS uses the automatic Andrews bandwidth without prewhitening. Day clustering sums centered moments within recorded study day and uses the multiplier D/(D-1); it omits cross-day covariance. This is a moment sandwich, not a call to lavaan's cluster-robust estimator. The code verifies the projected test formulas against direct lavaan NACOV fitting.

At nominal 5%, flag rejection outside 3.5–6.5% and flag >5% unusable fits. These are screening thresholds, not formal comparisons. Averaging over observed schedules does not establish calibration for every individual. Replicate seeds are `24800000 + 100000 * i + r` for cell i and replicate r; schedules are ordered by ID.

### Method comparison

|method      | lowest| highest| outside_band| failure_flags| mean_abs_error|
|:-----------|------:|-------:|------------:|-------------:|--------------:|
|day_ss      |   4.29|    8.71|            1|             0|           1.10|
|index_qs_sb |   3.45|    9.72|            2|             0|           1.62|
|index_qs_ss |   3.10|    8.39|            3|             0|           1.45|
|day_sb      |   4.73|    9.82|            3|             0|           1.74|
|time_24_ss  |   4.87|   12.12|            3|             0|           2.21|
|time_12_ss  |   4.60|   17.51|            3|             0|           2.93|
|time_6_ss   |   4.34|   25.94|            3|             0|           4.56|
|time_12_sb  |   5.13|   19.12|            4|             0|           3.72|
|time_6_sb   |   4.82|   27.24|            4|             0|           5.25|
|time_24_sb  |   5.44|   13.64|            5|             0|           3.13|

Of the evaluated corrections, `day_ss` had the fewest size flags (ties broken by mean absolute error from 5%). It was outside the band in 1 of 6 scenarios.

With 12-hour residual half-lives, raw ML rejected 40.6%, day SS 8.7%, index QS–SB 9.7%, and elapsed-time SS 25.9%, 17.5%, and 12.1% with 6-, 12-, and 24-hour windows. Knowing the actual gaps does not recover the covariance contributions that a short window tapers or discards. The known-decay oracle rejected 3.0%; even that scaling is not a finite-sample calibration guarantee.

Use this study to choose sensitivity analyses, not a ready-to-use Westhoff p-value. The scenarios stress different kinds of persistence; they do not estimate Westhoff's actual persistence. In particular, day clustering is not justified when substantial cross-day moment dependence remains. A timestamp-matched bootstrap under a defensible continuous-time null would be a separate comparison if that regime is plausible.

### CFA fit diagnostics

|scenario          | converged| admissible| attempted|
|:-----------------|---------:|----------:|---------:|
|factor_only       |      2260|       2260|      2260|
|heavy_residual_2h |      2252|       2217|      2260|
|iid               |      2260|       2260|      2260|
|residual_12h      |      2251|       2170|      2260|
|residual_2h       |      2260|       2255|      2260|
|residual_unequal  |      2260|       2252|      2260|

### Gaussian common-decay oracle scaling across schedules

| half_life_hours|   0%|  50%| 100%|
|---------------:|----:|----:|----:|
|               2| 1.20| 1.26| 1.32|
|              12| 3.16| 3.77| 3.95|

### Rejection and availability by scenario

Rates and approximate Wilson intervals are conditional on a usable test; `common_pct` restricts to replicates usable by every non-oracle method. The oracle uses known dynamics and is not an estimated correction.

|scenario          |method          | usable| unusable_pct| reject_pct| lo_pct| hi_pct| common_n| common_pct|
|:-----------------|:---------------|------:|------------:|----------:|------:|------:|--------:|----------:|
|iid               |raw             |   2260|         0.00|       4.69|   3.89|   5.64|     2260|       4.69|
|iid               |oracle          |   2260|         0.00|       4.69|   3.89|   5.64|     2260|       4.69|
|iid               |index_qs_sb     |   2260|         0.00|       3.45|   2.77|   4.29|     2260|       3.45|
|iid               |index_qs_ss     |   2260|         0.00|       3.10|   2.46|   3.90|     2260|       3.10|
|iid               |time_6_sb       |   2260|         0.00|       4.82|   4.01|   5.79|     2260|       4.82|
|iid               |time_6_ss       |   2260|         0.00|       4.34|   3.57|   5.26|     2260|       4.34|
|iid               |time_12_sb      |   2260|         0.00|       5.13|   4.30|   6.12|     2260|       5.13|
|iid               |time_12_ss      |   2260|         0.00|       4.60|   3.81|   5.55|     2260|       4.60|
|iid               |time_24_sb      |   2260|         0.00|       5.44|   4.58|   6.46|     2260|       5.44|
|iid               |time_24_ss      |   2260|         0.00|       4.87|   4.05|   5.83|     2260|       4.87|
|iid               |day_sb          |   2260|         0.00|       4.73|   3.93|   5.69|     2260|       4.73|
|iid               |day_ss          |   2260|         0.00|       4.29|   3.53|   5.21|     2260|       4.29|
|iid               |scheduled_12_sb |   2260|         0.00|       5.00|   4.18|   5.98|     2260|       5.00|
|iid               |scheduled_12_ss |   2260|         0.00|       4.60|   3.81|   5.55|     2260|       4.60|
|factor_only       |raw             |   2260|         0.00|       4.78|   3.97|   5.74|     2260|       4.78|
|factor_only       |oracle          |   2260|         0.00|       4.78|   3.97|   5.74|     2260|       4.78|
|factor_only       |index_qs_sb     |   2260|         0.00|       4.16|   3.41|   5.06|     2260|       4.16|
|factor_only       |index_qs_ss     |   2260|         0.00|       3.45|   2.77|   4.29|     2260|       3.45|
|factor_only       |time_6_sb       |   2260|         0.00|       5.49|   4.62|   6.50|     2260|       5.49|
|factor_only       |time_6_ss       |   2260|         0.00|       4.96|   4.13|   5.93|     2260|       4.96|
|factor_only       |time_12_sb      |   2260|         0.00|       5.71|   4.82|   6.74|     2260|       5.71|
|factor_only       |time_12_ss      |   2260|         0.00|       5.40|   4.54|   6.41|     2260|       5.40|
|factor_only       |time_24_sb      |   2260|         0.00|       6.81|   5.85|   7.93|     2260|       6.81|
|factor_only       |time_24_ss      |   2260|         0.00|       6.11|   5.19|   7.17|     2260|       6.11|
|factor_only       |day_sb          |   2260|         0.00|       5.53|   4.66|   6.55|     2260|       5.53|
|factor_only       |day_ss          |   2260|         0.00|       4.91|   4.09|   5.88|     2260|       4.91|
|factor_only       |scheduled_12_sb |   2260|         0.00|       5.71|   4.82|   6.74|     2260|       5.71|
|factor_only       |scheduled_12_ss |   2260|         0.00|       5.40|   4.54|   6.41|     2260|       5.40|
|residual_2h       |raw             |   2255|         0.22|      10.20|   9.02|  11.52|     2255|      10.20|
|residual_2h       |oracle          |   2255|         0.22|       5.37|   4.51|   6.37|     2255|       5.37|
|residual_2h       |index_qs_sb     |   2255|         0.22|       5.99|   5.08|   7.04|     2255|       5.99|
|residual_2h       |index_qs_ss     |   2255|         0.22|       5.10|   4.27|   6.09|     2255|       5.10|
|residual_2h       |time_6_sb       |   2255|         0.22|       8.38|   7.31|   9.60|     2255|       8.38|
|residual_2h       |time_6_ss       |   2255|         0.22|       7.80|   6.77|   8.99|     2255|       7.80|
|residual_2h       |time_12_sb      |   2255|         0.22|       7.98|   6.93|   9.17|     2255|       7.98|
|residual_2h       |time_12_ss      |   2255|         0.22|       7.27|   6.27|   8.42|     2255|       7.27|
|residual_2h       |time_24_sb      |   2255|         0.22|       8.38|   7.31|   9.60|     2255|       8.38|
|residual_2h       |time_24_ss      |   2255|         0.22|       7.23|   6.23|   8.37|     2255|       7.23|
|residual_2h       |day_sb          |   2255|         0.22|       7.10|   6.11|   8.23|     2255|       7.10|
|residual_2h       |day_ss          |   2255|         0.22|       6.08|   5.16|   7.14|     2255|       6.08|
|residual_2h       |scheduled_12_sb |   2255|         0.22|       8.12|   7.06|   9.31|     2255|       8.12|
|residual_2h       |scheduled_12_ss |   2255|         0.22|       7.27|   6.27|   8.42|     2255|       7.27|
|residual_12h      |raw             |   2170|         3.98|      40.55|  38.51|  42.63|     2170|      40.55|
|residual_12h      |oracle          |   2170|         3.98|       3.04|   2.40|   3.85|     2170|       3.04|
|residual_12h      |index_qs_sb     |   2170|         3.98|       9.72|   8.55|  11.04|     2170|       9.72|
|residual_12h      |index_qs_ss     |   2170|         3.98|       8.39|   7.29|   9.63|     2170|       8.39|
|residual_12h      |time_6_sb       |   2170|         3.98|      27.24|  25.40|  29.15|     2170|      27.24|
|residual_12h      |time_6_ss       |   2170|         3.98|      25.94|  24.14|  27.83|     2170|      25.94|
|residual_12h      |time_12_sb      |   2170|         3.98|      19.12|  17.52|  20.83|     2170|      19.12|
|residual_12h      |time_12_ss      |   2170|         3.98|      17.51|  15.97|  19.17|     2170|      17.51|
|residual_12h      |time_24_sb      |   2170|         3.98|      13.64|  12.26|  15.15|     2170|      13.64|
|residual_12h      |time_24_ss      |   2170|         3.98|      12.12|  10.81|  13.56|     2170|      12.12|
|residual_12h      |day_sb          |   2170|         3.98|       9.82|   8.63|  11.14|     2170|       9.82|
|residual_12h      |day_ss          |   2170|         3.98|       8.71|   7.60|   9.97|     2170|       8.71|
|residual_12h      |scheduled_12_sb |   2170|         3.98|      19.35|  17.75|  21.07|     2170|      19.35|
|residual_12h      |scheduled_12_ss |   2170|         3.98|      17.60|  16.06|  19.26|     2170|      17.60|
|residual_unequal  |raw             |   2252|         0.35|      12.03|  10.75|  13.44|     2252|      12.03|
|residual_unequal  |index_qs_sb     |   2252|         0.35|       6.35|   5.42|   7.43|     2252|       6.35|
|residual_unequal  |index_qs_ss     |   2252|         0.35|       5.68|   4.80|   6.72|     2252|       5.68|
|residual_unequal  |time_6_sb       |   2252|         0.35|       8.57|   7.48|   9.80|     2252|       8.57|
|residual_unequal  |time_6_ss       |   2252|         0.35|       7.82|   6.78|   9.00|     2252|       7.82|
|residual_unequal  |time_12_sb      |   2252|         0.35|       7.77|   6.74|   8.95|     2252|       7.77|
|residual_unequal  |time_12_ss      |   2252|         0.35|       6.79|   5.83|   7.91|     2252|       6.79|
|residual_unequal  |time_24_sb      |   2252|         0.35|       7.59|   6.57|   8.76|     2252|       7.59|
|residual_unequal  |time_24_ss      |   2252|         0.35|       6.84|   5.87|   7.96|     2252|       6.84|
|residual_unequal  |day_sb          |   2252|         0.35|       6.57|   5.62|   7.67|     2252|       6.57|
|residual_unequal  |day_ss          |   2252|         0.35|       5.99|   5.09|   7.05|     2252|       5.99|
|residual_unequal  |scheduled_12_sb |   2252|         0.35|       7.77|   6.74|   8.95|     2252|       7.77|
|residual_unequal  |scheduled_12_ss |   2252|         0.35|       7.02|   6.03|   8.15|     2252|       7.02|
|heavy_residual_2h |raw             |   2217|         1.90|      25.03|  23.27|  26.88|     2217|      25.03|
|heavy_residual_2h |index_qs_sb     |   2217|         1.90|       4.74|   3.93|   5.70|     2217|       4.74|
|heavy_residual_2h |index_qs_ss     |   2217|         1.90|       3.92|   3.19|   4.82|     2217|       3.92|
|heavy_residual_2h |time_6_sb       |   2217|         1.90|       6.68|   5.71|   7.79|     2217|       6.68|
|heavy_residual_2h |time_6_ss       |   2217|         1.90|       5.10|   4.26|   6.09|     2217|       5.10|
|heavy_residual_2h |time_12_sb      |   2217|         1.90|       6.59|   5.63|   7.69|     2217|       6.59|
|heavy_residual_2h |time_12_ss      |   2217|         1.90|       5.23|   4.38|   6.24|     2217|       5.23|
|heavy_residual_2h |time_24_sb      |   2217|         1.90|       6.90|   5.92|   8.03|     2217|       6.90|
|heavy_residual_2h |time_24_ss      |   2217|         1.90|       5.82|   4.92|   6.87|     2217|       5.82|
|heavy_residual_2h |day_sb          |   2217|         1.90|       6.13|   5.21|   7.21|     2217|       6.13|
|heavy_residual_2h |day_ss          |   2217|         1.90|       4.96|   4.13|   5.95|     2217|       4.96|
|heavy_residual_2h |scheduled_12_sb |   2217|         1.90|       6.54|   5.58|   7.65|     2217|       6.54|
|heavy_residual_2h |scheduled_12_ss |   2217|         1.90|       5.37|   4.50|   6.39|     2217|       5.37|

Scope: this conditions on the observed schedules and response mask, assuming they are exogenous in the simulations. It does not correct informative nonresponse, time-of-day shifts, or between-person invariance; it neither pools p-values nor changes the Westhoff vignette.
