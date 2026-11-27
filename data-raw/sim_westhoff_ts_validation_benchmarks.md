# Westhoff EMA: extended timestamp-aware CFA validation

Mode `benchmarks`: 113 schedules, 20 replicates per schedule/scenario, 0 bootstrap draws, 10 workers.

R 4.6.2; lavaan 0.7.3; sandwich 3.1.3; openesm 0.2.1.

The target is the static lag-zero, four-item, one-factor covariance null (2 df) across answered prompts. No metric, scalar, or pooled tests are evaluated.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 WESTHOFF_VALIDATION_MODE=benchmarks WESTHOFF_VALIDATION_SCHEDULES=113 WESTHOFF_VALIDATION_REPS=20 WESTHOFF_VALIDATION_DRAWS=0 WESTHOFF_VALIDATION_CORES=10 \
  Rscript --vanilla data-raw/sim_westhoff_ts_validation.R
```

Data and metadata are pinned to openESM Westhoff 2.0.0. Schedules are selected at evenly spaced ranks of answered-prompt counts. Coverage strata are thirds of that ordering (including ranks tied on prompt count). All methods use the same replicates within a cell. The six nulls match the [first study](sim_westhoff_ts_cfa.md). Power alternatives omit a residual covariance of .3 between the first two items. Nested runs additionally include a common 6-hour residual half-life.

This run evaluates only the non-bootstrap benchmarks.


## Calibration screening

Flag size outside 3.5–6.5% at nominal 5% and unusable fits above 5%. Rates condition on a usable test. Approximate Monte Carlo uncertainty is summarized with binomial intervals; schedules are held fixed. `common_pct` restricts to replicates usable by all non-oracle methods.

|method      | scenarios| outside_band| no_rate| failure_flags|
|:-----------|---------:|------------:|-------:|-------------:|
|day_ss      |         6|            1|       0|             0|
|index_qs_sb |         6|            1|       0|             0|
|oracle      |         4|            1|       0|             0|
|raw         |         6|            4|       0|             0|
|time_12_ss  |         6|            3|       0|             0|
|time_24_ss  |         6|            4|       0|             0|
|time_6_ss   |         6|            3|       0|             0|

With 12-hour residual half-lives, day clustered scaled-shifted rejected 10.1% and index QS–SB rejected 11.2% at nominal 5%. This scenario is a sensitivity check, not an estimate of persistence in the observed Westhoff outcomes.

## Null results

|scenario          |coverage |method      | attempted| usable| unusable_pct| reject_pct| lo_pct| hi_pct| common_n| common_pct|
|:-----------------|:--------|:-----------|---------:|------:|------------:|----------:|------:|------:|--------:|----------:|
|factor_only       |all      |raw         |      2260|   2259|         0.04|       5.49|   4.59|   6.51|     2259|       5.49|
|factor_only       |all      |oracle      |      2260|   2259|         0.04|       5.49|   4.59|   6.51|     2259|       5.49|
|factor_only       |all      |day_ss      |      2260|   2259|         0.04|       5.36|   4.46|   6.37|     2259|       5.36|
|factor_only       |all      |index_qs_sb |      2260|   2259|         0.04|       4.69|   3.86|   5.65|     2259|       4.69|
|factor_only       |all      |time_6_ss   |      2260|   2259|         0.04|       6.02|   5.07|   7.08|     2259|       6.02|
|factor_only       |all      |time_12_ss  |      2260|   2259|         0.04|       6.11|   5.16|   7.18|     2259|       6.11|
|factor_only       |all      |time_24_ss  |      2260|   2259|         0.04|       6.42|   5.44|   7.51|     2259|       6.42|
|heavy_residual_2h |all      |raw         |      2260|   2228|         1.42|      24.73|  22.95|  26.58|     2228|      24.73|
|heavy_residual_2h |all      |day_ss      |      2260|   2228|         1.42|       5.66|   4.73|   6.70|     2228|       5.66|
|heavy_residual_2h |all      |index_qs_sb |      2260|   2228|         1.42|       5.21|   4.32|   6.21|     2228|       5.21|
|heavy_residual_2h |all      |time_6_ss   |      2260|   2228|         1.42|       5.88|   4.94|   6.94|     2228|       5.88|
|heavy_residual_2h |all      |time_12_ss  |      2260|   2228|         1.42|       5.79|   4.86|   6.84|     2228|       5.79|
|heavy_residual_2h |all      |time_24_ss  |      2260|   2228|         1.42|       5.92|   4.98|   6.99|     2228|       5.92|
|iid               |all      |raw         |      2260|   2260|         0.00|       5.88|   4.95|   6.94|     2260|       5.88|
|iid               |all      |oracle      |      2260|   2260|         0.00|       5.88|   4.95|   6.94|     2260|       5.88|
|iid               |all      |day_ss      |      2260|   2260|         0.00|       6.02|   5.07|   7.08|     2260|       6.02|
|iid               |all      |index_qs_sb |      2260|   2260|         0.00|       4.42|   3.61|   5.36|     2260|       4.42|
|iid               |all      |time_6_ss   |      2260|   2260|         0.00|       5.40|   4.50|   6.41|     2260|       5.40|
|iid               |all      |time_12_ss  |      2260|   2260|         0.00|       6.02|   5.07|   7.08|     2260|       6.02|
|iid               |all      |time_24_ss  |      2260|   2260|         0.00|       6.77|   5.77|   7.88|     2260|       6.77|
|residual_12h      |all      |raw         |      2260|   2158|         4.51|      43.37|  41.27|  45.50|     2158|      43.37|
|residual_12h      |all      |oracle      |      2260|   2158|         4.51|       3.20|   2.50|   4.03|     2158|       3.20|
|residual_12h      |all      |day_ss      |      2260|   2158|         4.51|      10.06|   8.82|  11.40|     2158|      10.06|
|residual_12h      |all      |index_qs_sb |      2260|   2158|         4.51|      11.21|   9.91|  12.62|     2158|      11.21|
|residual_12h      |all      |time_6_ss   |      2260|   2158|         4.51|      28.54|  26.65|  30.50|     2158|      28.54|
|residual_12h      |all      |time_12_ss  |      2260|   2158|         4.51|      18.40|  16.78|  20.10|     2158|      18.40|
|residual_12h      |all      |time_24_ss  |      2260|   2158|         4.51|      14.60|  13.13|  16.16|     2158|      14.60|
|residual_2h       |all      |raw         |      2260|   2259|         0.04|       9.56|   8.38|  10.85|     2259|       9.56|
|residual_2h       |all      |oracle      |      2260|   2259|         0.04|       5.18|   4.30|   6.18|     2259|       5.18|
|residual_2h       |all      |day_ss      |      2260|   2259|         0.04|       6.33|   5.36|   7.41|     2259|       6.33|
|residual_2h       |all      |index_qs_sb |      2260|   2259|         0.04|       6.20|   5.24|   7.27|     2259|       6.20|
|residual_2h       |all      |time_6_ss   |      2260|   2259|         0.04|       7.17|   6.14|   8.31|     2259|       7.17|
|residual_2h       |all      |time_12_ss  |      2260|   2259|         0.04|       6.95|   5.94|   8.08|     2259|       6.95|
|residual_2h       |all      |time_24_ss  |      2260|   2259|         0.04|       7.04|   6.02|   8.17|     2259|       7.04|
|residual_unequal  |all      |raw         |      2260|   2253|         0.31|      12.07|  10.76|  13.49|     2253|      12.07|
|residual_unequal  |all      |day_ss      |      2260|   2253|         0.31|       5.64|   4.72|   6.67|     2253|       5.64|
|residual_unequal  |all      |index_qs_sb |      2260|   2253|         0.31|       5.95|   5.01|   7.01|     2253|       5.95|
|residual_unequal  |all      |time_6_ss   |      2260|   2253|         0.31|       8.52|   7.40|   9.75|     2253|       8.52|
|residual_unequal  |all      |time_12_ss  |      2260|   2253|         0.31|       7.28|   6.24|   8.43|     2253|       7.28|
|residual_unequal  |all      |time_24_ss  |      2260|   2253|         0.31|       6.97|   5.95|   8.10|     2253|       6.97|

## Non-null results

Size-matched power uses the matched null's empirical p-value cutoff. Ties at the cutoff are assigned fractional rejection probability to calibrate to 5% on that simulated null. Pilot cutoffs are unstable.

|scenario          |method      | null_usable| power_usable| cutoff| tie_weight| nominal_pct| size_matched_pct|
|:-----------------|:-----------|-----------:|------------:|------:|----------:|-----------:|----------------:|
|power_iid         |raw         |        2260|         2258|   0.04|       1.00|       23.91|            21.74|
|power_iid         |day_ss      |        2260|         2258|   0.04|       1.00|       24.18|            21.04|
|power_iid         |index_qs_sb |        2260|         2258|   0.05|       1.00|       21.79|            22.59|
|power_iid         |time_6_ss   |        2260|         2258|   0.04|       1.00|       24.76|            23.38|
|power_iid         |time_12_ss  |        2260|         2258|   0.04|       1.00|       24.89|            22.67|
|power_iid         |time_24_ss  |        2260|         2258|   0.04|       1.00|       25.42|            21.74|
|power_residual_2h |raw         |        2259|         2249|   0.02|       0.95|       28.15|            19.30|
|power_residual_2h |day_ss      |        2259|         2249|   0.04|       0.95|       20.19|            17.87|
|power_residual_2h |index_qs_sb |        2259|         2249|   0.04|       0.95|       20.68|            18.54|
|power_residual_2h |time_6_ss   |        2259|         2249|   0.03|       0.95|       23.88|            18.27|
|power_residual_2h |time_12_ss  |        2259|         2249|   0.03|       0.95|       22.41|            18.41|
|power_residual_2h |time_24_ss  |        2259|         2249|   0.03|       0.95|       22.50|            18.41|

## Calibration by coverage

|scenario          |coverage |method      | attempted| usable| unusable_pct| reject_pct| lo_pct| hi_pct| common_n| common_pct|
|:-----------------|:--------|:-----------|---------:|------:|------------:|----------:|------:|------:|--------:|----------:|
|factor_only       |longer   |raw         |       760|    760|         0.00|       5.53|   4.01|   7.40|      760|       5.53|
|factor_only       |longer   |oracle      |       760|    760|         0.00|       5.53|   4.01|   7.40|      760|       5.53|
|factor_only       |longer   |day_ss      |       760|    760|         0.00|       5.79|   4.24|   7.69|      760|       5.79|
|factor_only       |longer   |index_qs_sb |       760|    760|         0.00|       5.66|   4.12|   7.55|      760|       5.66|
|factor_only       |longer   |time_6_ss   |       760|    760|         0.00|       5.92|   4.35|   7.84|      760|       5.92|
|factor_only       |longer   |time_12_ss  |       760|    760|         0.00|       6.32|   4.69|   8.29|      760|       6.32|
|factor_only       |longer   |time_24_ss  |       760|    760|         0.00|       6.71|   5.04|   8.73|      760|       6.71|
|heavy_residual_2h |longer   |raw         |       760|    748|         1.58|      23.93|  20.91|  27.15|      748|      23.93|
|heavy_residual_2h |longer   |day_ss      |       760|    748|         1.58|       5.48|   3.96|   7.36|      748|       5.48|
|heavy_residual_2h |longer   |index_qs_sb |       760|    748|         1.58|       5.35|   3.85|   7.21|      748|       5.35|
|heavy_residual_2h |longer   |time_6_ss   |       760|    748|         1.58|       6.15|   4.54|   8.12|      748|       6.15|
|heavy_residual_2h |longer   |time_12_ss  |       760|    748|         1.58|       6.15|   4.54|   8.12|      748|       6.15|
|heavy_residual_2h |longer   |time_24_ss  |       760|    748|         1.58|       6.02|   4.42|   7.97|      748|       6.02|
|iid               |longer   |raw         |       760|    760|         0.00|       6.05|   4.46|   7.99|      760|       6.05|
|iid               |longer   |oracle      |       760|    760|         0.00|       6.05|   4.46|   7.99|      760|       6.05|
|iid               |longer   |day_ss      |       760|    760|         0.00|       6.18|   4.58|   8.14|      760|       6.18|
|iid               |longer   |index_qs_sb |       760|    760|         0.00|       4.87|   3.45|   6.65|      760|       4.87|
|iid               |longer   |time_6_ss   |       760|    760|         0.00|       5.66|   4.12|   7.55|      760|       5.66|
|iid               |longer   |time_12_ss  |       760|    760|         0.00|       6.45|   4.81|   8.43|      760|       6.45|
|iid               |longer   |time_24_ss  |       760|    760|         0.00|       6.97|   5.27|   9.02|      760|       6.97|
|residual_12h      |longer   |raw         |       760|    726|         4.47|      47.52|  43.84|  51.23|      726|      47.52|
|residual_12h      |longer   |oracle      |       760|    726|         4.47|       3.99|   2.69|   5.69|      726|       3.99|
|residual_12h      |longer   |day_ss      |       760|    726|         4.47|       9.78|   7.72|  12.18|      726|       9.78|
|residual_12h      |longer   |index_qs_sb |       760|    726|         4.47|      10.88|   8.71|  13.38|      726|      10.88|
|residual_12h      |longer   |time_6_ss   |       760|    726|         4.47|      31.40|  28.04|  34.92|      726|      31.40|
|residual_12h      |longer   |time_12_ss  |       760|    726|         4.47|      19.01|  16.22|  22.06|      726|      19.01|
|residual_12h      |longer   |time_24_ss  |       760|    726|         4.47|      14.88|  12.37|  17.68|      726|      14.88|
|residual_2h       |longer   |raw         |       760|    760|         0.00|       9.21|   7.25|  11.49|      760|       9.21|
|residual_2h       |longer   |oracle      |       760|    760|         0.00|       5.26|   3.79|   7.10|      760|       5.26|
|residual_2h       |longer   |day_ss      |       760|    760|         0.00|       6.84|   5.15|   8.88|      760|       6.84|
|residual_2h       |longer   |index_qs_sb |       760|    760|         0.00|       6.18|   4.58|   8.14|      760|       6.18|
|residual_2h       |longer   |time_6_ss   |       760|    760|         0.00|       7.24|   5.50|   9.32|      760|       7.24|
|residual_2h       |longer   |time_12_ss  |       760|    760|         0.00|       7.24|   5.50|   9.32|      760|       7.24|
|residual_2h       |longer   |time_24_ss  |       760|    760|         0.00|       7.50|   5.73|   9.61|      760|       7.50|
|residual_unequal  |longer   |raw         |       760|    759|         0.13|      12.65|  10.37|  15.22|      759|      12.65|
|residual_unequal  |longer   |day_ss      |       760|    759|         0.13|       5.93|   4.36|   7.85|      759|       5.93|
|residual_unequal  |longer   |index_qs_sb |       760|    759|         0.13|       6.72|   5.04|   8.74|      759|       6.72|
|residual_unequal  |longer   |time_6_ss   |       760|    759|         0.13|       9.62|   7.61|  11.94|      759|       9.62|
|residual_unequal  |longer   |time_12_ss  |       760|    759|         0.13|       8.04|   6.20|  10.20|      759|       8.04|
|residual_unequal  |longer   |time_24_ss  |       760|    759|         0.13|       7.25|   5.51|   9.33|      759|       7.25|
|factor_only       |middle   |raw         |       760|    760|         0.00|       5.79|   4.24|   7.69|      760|       5.79|
|factor_only       |middle   |oracle      |       760|    760|         0.00|       5.79|   4.24|   7.69|      760|       5.79|
|factor_only       |middle   |day_ss      |       760|    760|         0.00|       5.26|   3.79|   7.10|      760|       5.26|
|factor_only       |middle   |index_qs_sb |       760|    760|         0.00|       4.21|   2.90|   5.89|      760|       4.21|
|factor_only       |middle   |time_6_ss   |       760|    760|         0.00|       6.18|   4.58|   8.14|      760|       6.18|
|factor_only       |middle   |time_12_ss  |       760|    760|         0.00|       6.32|   4.69|   8.29|      760|       6.32|
|factor_only       |middle   |time_24_ss  |       760|    760|         0.00|       6.32|   4.69|   8.29|      760|       6.32|
|heavy_residual_2h |middle   |raw         |       760|    750|         1.32|      25.60|  22.51|  28.88|      750|      25.60|
|heavy_residual_2h |middle   |day_ss      |       760|    750|         1.32|       6.00|   4.41|   7.95|      750|       6.00|
|heavy_residual_2h |middle   |index_qs_sb |       760|    750|         1.32|       4.93|   3.50|   6.74|      750|       4.93|
|heavy_residual_2h |middle   |time_6_ss   |       760|    750|         1.32|       5.20|   3.72|   7.04|      750|       5.20|
|heavy_residual_2h |middle   |time_12_ss  |       760|    750|         1.32|       5.20|   3.72|   7.04|      750|       5.20|
|heavy_residual_2h |middle   |time_24_ss  |       760|    750|         1.32|       5.33|   3.84|   7.19|      750|       5.33|
|iid               |middle   |raw         |       760|    760|         0.00|       5.79|   4.24|   7.69|      760|       5.79|
|iid               |middle   |oracle      |       760|    760|         0.00|       5.79|   4.24|   7.69|      760|       5.79|
|iid               |middle   |day_ss      |       760|    760|         0.00|       5.66|   4.12|   7.55|      760|       5.66|
|iid               |middle   |index_qs_sb |       760|    760|         0.00|       4.08|   2.79|   5.74|      760|       4.08|
|iid               |middle   |time_6_ss   |       760|    760|         0.00|       5.13|   3.67|   6.95|      760|       5.13|
|iid               |middle   |time_12_ss  |       760|    760|         0.00|       5.53|   4.01|   7.40|      760|       5.53|
|iid               |middle   |time_24_ss  |       760|    760|         0.00|       6.18|   4.58|   8.14|      760|       6.18|
|residual_12h      |middle   |raw         |       760|    732|         3.68|      41.80|  38.20|  45.47|      732|      41.80|
|residual_12h      |middle   |oracle      |       760|    732|         3.68|       2.87|   1.78|   4.35|      732|       2.87|
|residual_12h      |middle   |day_ss      |       760|    732|         3.68|       9.97|   7.90|  12.38|      732|       9.97|
|residual_12h      |middle   |index_qs_sb |       760|    732|         3.68|      11.07|   8.89|  13.57|      732|      11.07|
|residual_12h      |middle   |time_6_ss   |       760|    732|         3.68|      27.73|  24.52|  31.13|      732|      27.73|
|residual_12h      |middle   |time_12_ss  |       760|    732|         3.68|      18.31|  15.57|  21.30|      732|      18.31|
|residual_12h      |middle   |time_24_ss  |       760|    732|         3.68|      14.21|  11.76|  16.95|      732|      14.21|
|residual_2h       |middle   |raw         |       760|    759|         0.13|      10.80|   8.69|  13.23|      759|      10.80|
|residual_2h       |middle   |oracle      |       760|    759|         0.13|       5.67|   4.13|   7.56|      759|       5.67|
|residual_2h       |middle   |day_ss      |       760|    759|         0.13|       6.59|   4.93|   8.59|      759|       6.59|
|residual_2h       |middle   |index_qs_sb |       760|    759|         0.13|       6.46|   4.81|   8.45|      759|       6.46|
|residual_2h       |middle   |time_6_ss   |       760|    759|         0.13|       7.38|   5.62|   9.47|      759|       7.38|
|residual_2h       |middle   |time_12_ss  |       760|    759|         0.13|       7.25|   5.51|   9.33|      759|       7.25|
|residual_2h       |middle   |time_24_ss  |       760|    759|         0.13|       7.38|   5.62|   9.47|      759|       7.38|
|residual_unequal  |middle   |raw         |       760|    756|         0.53|      13.49|  11.14|  16.14|      756|      13.49|
|residual_unequal  |middle   |day_ss      |       760|    756|         0.53|       7.28|   5.53|   9.36|      756|       7.28|
|residual_unequal  |middle   |index_qs_sb |       760|    756|         0.53|       6.75|   5.06|   8.77|      756|       6.75|
|residual_unequal  |middle   |time_6_ss   |       760|    756|         0.53|      10.05|   8.00|  12.42|      756|      10.05|
|residual_unequal  |middle   |time_12_ss  |       760|    756|         0.53|       8.73|   6.82|  10.97|      756|       8.73|
|residual_unequal  |middle   |time_24_ss  |       760|    756|         0.53|       8.86|   6.93|  11.12|      756|       8.86|
|factor_only       |shorter  |raw         |       740|    739|         0.14|       5.14|   3.66|   6.99|      739|       5.14|
|factor_only       |shorter  |oracle      |       740|    739|         0.14|       5.14|   3.66|   6.99|      739|       5.14|
|factor_only       |shorter  |day_ss      |       740|    739|         0.14|       5.01|   3.55|   6.84|      739|       5.01|
|factor_only       |shorter  |index_qs_sb |       740|    739|         0.14|       4.19|   2.87|   5.90|      739|       4.19|
|factor_only       |shorter  |time_6_ss   |       740|    739|         0.14|       5.95|   4.36|   7.91|      739|       5.95|
|factor_only       |shorter  |time_12_ss  |       740|    739|         0.14|       5.68|   4.13|   7.60|      739|       5.68|
|factor_only       |shorter  |time_24_ss  |       740|    739|         0.14|       6.22|   4.59|   8.22|      739|       6.22|
|heavy_residual_2h |shorter  |raw         |       740|    730|         1.35|      24.66|  21.57|  27.95|      730|      24.66|
|heavy_residual_2h |shorter  |day_ss      |       740|    730|         1.35|       5.48|   3.94|   7.39|      730|       5.48|
|heavy_residual_2h |shorter  |index_qs_sb |       740|    730|         1.35|       5.34|   3.83|   7.23|      730|       5.34|
|heavy_residual_2h |shorter  |time_6_ss   |       740|    730|         1.35|       6.30|   4.65|   8.32|      730|       6.30|
|heavy_residual_2h |shorter  |time_12_ss  |       740|    730|         1.35|       6.03|   4.41|   8.01|      730|       6.03|
|heavy_residual_2h |shorter  |time_24_ss  |       740|    730|         1.35|       6.44|   4.77|   8.47|      730|       6.44|
|iid               |shorter  |raw         |       740|    740|         0.00|       5.81|   4.24|   7.75|      740|       5.81|
|iid               |shorter  |oracle      |       740|    740|         0.00|       5.81|   4.24|   7.75|      740|       5.81|
|iid               |shorter  |day_ss      |       740|    740|         0.00|       6.22|   4.59|   8.20|      740|       6.22|
|iid               |shorter  |index_qs_sb |       740|    740|         0.00|       4.32|   2.98|   6.05|      740|       4.32|
|iid               |shorter  |time_6_ss   |       740|    740|         0.00|       5.41|   3.89|   7.29|      740|       5.41|
|iid               |shorter  |time_12_ss  |       740|    740|         0.00|       6.08|   4.47|   8.05|      740|       6.08|
|iid               |shorter  |time_24_ss  |       740|    740|         0.00|       7.16|   5.41|   9.26|      740|       7.16|
|residual_12h      |shorter  |raw         |       740|    700|         5.41|      40.71|  37.05|  44.46|      700|      40.71|
|residual_12h      |shorter  |oracle      |       740|    700|         5.41|       2.71|   1.64|   4.21|      700|       2.71|
|residual_12h      |shorter  |day_ss      |       740|    700|         5.41|      10.43|   8.26|  12.93|      700|      10.43|
|residual_12h      |shorter  |index_qs_sb |       740|    700|         5.41|      11.71|   9.43|  14.33|      700|      11.71|
|residual_12h      |shorter  |time_6_ss   |       740|    700|         5.41|      26.43|  23.20|  29.86|      700|      26.43|
|residual_12h      |shorter  |time_12_ss  |       740|    700|         5.41|      17.86|  15.09|  20.90|      700|      17.86|
|residual_12h      |shorter  |time_24_ss  |       740|    700|         5.41|      14.71|  12.17|  17.56|      700|      14.71|
|residual_2h       |shorter  |raw         |       740|    740|         0.00|       8.65|   6.72|  10.91|      740|       8.65|
|residual_2h       |shorter  |oracle      |       740|    740|         0.00|       4.59|   3.20|   6.36|      740|       4.59|
|residual_2h       |shorter  |day_ss      |       740|    740|         0.00|       5.54|   4.00|   7.44|      740|       5.54|
|residual_2h       |shorter  |index_qs_sb |       740|    740|         0.00|       5.95|   4.35|   7.90|      740|       5.95|
|residual_2h       |shorter  |time_6_ss   |       740|    740|         0.00|       6.89|   5.17|   8.96|      740|       6.89|
|residual_2h       |shorter  |time_12_ss  |       740|    740|         0.00|       6.35|   4.70|   8.36|      740|       6.35|
|residual_2h       |shorter  |time_24_ss  |       740|    740|         0.00|       6.22|   4.59|   8.20|      740|       6.22|
|residual_unequal  |shorter  |raw         |       740|    738|         0.27|      10.03|   7.96|  12.42|      738|      10.03|
|residual_unequal  |shorter  |day_ss      |       740|    738|         0.27|       3.66|   2.42|   5.28|      738|       3.66|
|residual_unequal  |shorter  |index_qs_sb |       740|    738|         0.27|       4.34|   2.98|   6.07|      738|       4.34|
|residual_unequal  |shorter  |time_6_ss   |       740|    738|         0.27|       5.83|   4.25|   7.77|      738|       5.83|
|residual_unequal  |shorter  |time_12_ss  |       740|    738|         0.27|       5.01|   3.55|   6.84|      738|       5.01|
|residual_unequal  |shorter  |time_24_ss  |       740|    738|         0.27|       4.74|   3.33|   6.53|      738|       4.74|

This study conditions on the observed response mask. It does not model informative nonresponse, compare day- versus time-of-day-adjusted measurement models, or supply revised pooled Westhoff p-values.
