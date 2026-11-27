# Westhoff EMA: extended timestamp-aware CFA validation

Mode `pilot`: 9 schedules, 4 replicates per schedule/scenario, 39 bootstrap draws, 10 workers.

R 4.6.2; lavaan 0.7.3; sandwich 3.1.3; openesm 0.2.1.

The target is the static lag-zero, four-item, one-factor covariance null (2 df) across answered prompts. No metric, scalar, or pooled tests are evaluated.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 WESTHOFF_VALIDATION_MODE=pilot WESTHOFF_VALIDATION_SCHEDULES=9 WESTHOFF_VALIDATION_REPS=4 WESTHOFF_VALIDATION_DRAWS=39 WESTHOFF_VALIDATION_CORES=10 \
  Rscript --vanilla data-raw/sim_westhoff_ts_validation.R
```

Data and metadata are pinned to openESM Westhoff 2.0.0. Schedules are selected at evenly spaced ranks of answered-prompt counts. Coverage strata are thirds of that ordering (including ranks tied on prompt count). All methods use the same replicates within a cell. The six nulls match the [first study](sim_westhoff_ts_cfa.md). Power alternatives omit a residual covariance of .3 between the first two items. Nested runs additionally include a common 6-hour residual half-life.

Bootstrap nuisance parameters are re-estimated on every usable outer replicate. An OU likelihood in the residual-only directions estimates a single shared residual half-life; a pairwise likelihood in the mixed factor direction estimates the factor half-life. Both include a white noise option. Inner series are generated at the exact outer timestamps under the fitted Gaussian null, with fresh static CFA fits. A +1 tail probability is available only with at least 95% usable inner draws. Bounds count all failed inner fits first as non-exceedances and then as exceedances. The outer analysis checks the procedure, not an oracle supplied with the true dynamics.

**Pilot only.** The outer sample is too small for the 3.5–6.5% screening rule to establish calibration; the inner draw count is also coarse.

## Calibration screening

Flag size outside 3.5–6.5% at nominal 5% and unusable fits above 5%. Rates condition on a usable test. Approximate Monte Carlo uncertainty is summarized with binomial intervals; schedules are held fixed. `common_pct` restricts to replicates usable by all non-oracle methods.

|method      | scenarios| outside_band| no_rate| failure_flags|
|:-----------|---------:|------------:|-------:|-------------:|
|bootstrap   |         7|            6|       0|             7|
|day_ss      |         7|            3|       0|             1|
|index_qs_sb |         7|            5|       0|             1|
|oracle      |         5|            3|       0|             1|
|raw         |         7|            4|       0|             1|
|time_12_ss  |         7|            5|       0|             1|
|time_24_ss  |         7|            4|       0|             1|
|time_6_ss   |         7|            7|       0|             1|

## Null results

|scenario          |coverage |method      | attempted| usable| unusable_pct| reject_pct| lo_pct| hi_pct| common_n| common_pct|
|:-----------------|:--------|:-----------|---------:|------:|------------:|----------:|------:|------:|--------:|----------:|
|factor_only       |all      |raw         |        36|     36|         0.00|       5.56|   0.68|  18.66|       33|       6.06|
|factor_only       |all      |oracle      |        36|     36|         0.00|       5.56|   0.68|  18.66|       33|       6.06|
|factor_only       |all      |day_ss      |        36|     36|         0.00|       8.33|   1.75|  22.47|       33|       9.09|
|factor_only       |all      |index_qs_sb |        36|     36|         0.00|       2.78|   0.07|  14.53|       33|       3.03|
|factor_only       |all      |time_6_ss   |        36|     36|         0.00|       2.78|   0.07|  14.53|       33|       3.03|
|factor_only       |all      |time_12_ss  |        36|     36|         0.00|       5.56|   0.68|  18.66|       33|       6.06|
|factor_only       |all      |time_24_ss  |        36|     36|         0.00|       5.56|   0.68|  18.66|       33|       6.06|
|factor_only       |all      |bootstrap   |        36|     33|         8.33|       6.06|   0.74|  20.23|       33|       6.06|
|heavy_residual_2h |all      |raw         |        36|     35|         2.78|      25.71|  12.49|  43.26|       21|      14.29|
|heavy_residual_2h |all      |day_ss      |        36|     35|         2.78|       2.86|   0.07|  14.92|       21|       4.76|
|heavy_residual_2h |all      |index_qs_sb |        36|     35|         2.78|       0.00|   0.00|  10.00|       21|       0.00|
|heavy_residual_2h |all      |time_6_ss   |        36|     35|         2.78|       0.00|   0.00|  10.00|       21|       0.00|
|heavy_residual_2h |all      |time_12_ss  |        36|     35|         2.78|       2.86|   0.07|  14.92|       21|       4.76|
|heavy_residual_2h |all      |time_24_ss  |        36|     35|         2.78|       2.86|   0.07|  14.92|       21|       4.76|
|heavy_residual_2h |all      |bootstrap   |        36|     21|        41.67|      14.29|   3.05|  36.34|       21|      14.29|
|iid               |all      |raw         |        36|     36|         0.00|       2.78|   0.07|  14.53|       33|       3.03|
|iid               |all      |oracle      |        36|     36|         0.00|       2.78|   0.07|  14.53|       33|       3.03|
|iid               |all      |day_ss      |        36|     36|         0.00|       5.56|   0.68|  18.66|       33|       3.03|
|iid               |all      |index_qs_sb |        36|     36|         0.00|       2.78|   0.07|  14.53|       33|       3.03|
|iid               |all      |time_6_ss   |        36|     36|         0.00|       2.78|   0.07|  14.53|       33|       3.03|
|iid               |all      |time_12_ss  |        36|     36|         0.00|       5.56|   0.68|  18.66|       33|       3.03|
|iid               |all      |time_24_ss  |        36|     36|         0.00|       5.56|   0.68|  18.66|       33|       3.03|
|iid               |all      |bootstrap   |        36|     33|         8.33|       3.03|   0.08|  15.76|       33|       3.03|
|residual_12h      |all      |raw         |        36|     33|         8.33|      48.48|  30.80|  66.46|       11|      45.45|
|residual_12h      |all      |oracle      |        36|     33|         8.33|       0.00|   0.00|  10.58|       11|       0.00|
|residual_12h      |all      |day_ss      |        36|     33|         8.33|       6.06|   0.74|  20.23|       11|       9.09|
|residual_12h      |all      |index_qs_sb |        36|     33|         8.33|       6.06|   0.74|  20.23|       11|       0.00|
|residual_12h      |all      |time_6_ss   |        36|     33|         8.33|      30.30|  15.59|  48.71|       11|      27.27|
|residual_12h      |all      |time_12_ss  |        36|     33|         8.33|      15.15|   5.11|  31.90|       11|       9.09|
|residual_12h      |all      |time_24_ss  |        36|     33|         8.33|       9.09|   1.92|  24.33|       11|       9.09|
|residual_12h      |all      |bootstrap   |        36|     11|        69.44|       9.09|   0.23|  41.28|       11|       9.09|
|residual_2h       |all      |raw         |        36|     36|         0.00|       5.56|   0.68|  18.66|       31|       6.45|
|residual_2h       |all      |oracle      |        36|     36|         0.00|       2.78|   0.07|  14.53|       31|       3.23|
|residual_2h       |all      |day_ss      |        36|     36|         0.00|       5.56|   0.68|  18.66|       31|       6.45|
|residual_2h       |all      |index_qs_sb |        36|     36|         0.00|       2.78|   0.07|  14.53|       31|       3.23|
|residual_2h       |all      |time_6_ss   |        36|     36|         0.00|       2.78|   0.07|  14.53|       31|       3.23|
|residual_2h       |all      |time_12_ss  |        36|     36|         0.00|       2.78|   0.07|  14.53|       31|       3.23|
|residual_2h       |all      |time_24_ss  |        36|     36|         0.00|       8.33|   1.75|  22.47|       31|       9.68|
|residual_2h       |all      |bootstrap   |        36|     31|        13.89|       3.23|   0.08|  16.70|       31|       3.23|
|residual_6h       |all      |raw         |        36|     35|         2.78|      22.86|  10.42|  40.14|       20|      25.00|
|residual_6h       |all      |oracle      |        36|     35|         2.78|       5.71|   0.70|  19.16|       20|      10.00|
|residual_6h       |all      |day_ss      |        36|     35|         2.78|       5.71|   0.70|  19.16|       20|      10.00|
|residual_6h       |all      |index_qs_sb |        36|     35|         2.78|       5.71|   0.70|  19.16|       20|      10.00|
|residual_6h       |all      |time_6_ss   |        36|     35|         2.78|      11.43|   3.20|  26.74|       20|      15.00|
|residual_6h       |all      |time_12_ss  |        36|     35|         2.78|       8.57|   1.80|  23.06|       20|      10.00|
|residual_6h       |all      |time_24_ss  |        36|     35|         2.78|       5.71|   0.70|  19.16|       20|      10.00|
|residual_6h       |all      |bootstrap   |        36|     20|        44.44|       0.00|   0.00|  16.84|       20|       0.00|
|residual_unequal  |all      |raw         |        36|     36|         0.00|       5.56|   0.68|  18.66|       29|       0.00|
|residual_unequal  |all      |day_ss      |        36|     36|         0.00|       0.00|   0.00|   9.74|       29|       0.00|
|residual_unequal  |all      |index_qs_sb |        36|     36|         0.00|       0.00|   0.00|   9.74|       29|       0.00|
|residual_unequal  |all      |time_6_ss   |        36|     36|         0.00|       2.78|   0.07|  14.53|       29|       0.00|
|residual_unequal  |all      |time_12_ss  |        36|     36|         0.00|       0.00|   0.00|   9.74|       29|       0.00|
|residual_unequal  |all      |time_24_ss  |        36|     36|         0.00|       0.00|   0.00|   9.74|       29|       0.00|
|residual_unequal  |all      |bootstrap   |        36|     29|        19.44|       0.00|   0.00|  11.94|       29|       0.00|

## Non-null results

Size-matched power uses the matched null's empirical p-value cutoff. Ties at the cutoff are assigned fractional rejection probability to calibrate to 5% on that simulated null. Pilot cutoffs are unstable.

|scenario          |method      | null_usable| power_usable| cutoff| tie_weight| nominal_pct| size_matched_pct|
|:-----------------|:-----------|-----------:|------------:|------:|----------:|-----------:|----------------:|
|power_iid         |raw         |          36|           36|   0.10|       0.80|       19.44|            25.00|
|power_iid         |day_ss      |          36|           36|   0.02|       0.80|       16.67|            13.89|
|power_iid         |index_qs_sb |          36|           36|   0.06|       0.80|       13.89|            16.67|
|power_iid         |time_6_ss   |          36|           36|   0.05|       0.80|       13.89|            13.89|
|power_iid         |time_12_ss  |          36|           36|   0.03|       0.80|       16.67|            13.89|
|power_iid         |time_24_ss  |          36|           36|   0.02|       0.80|       19.44|            16.67|
|power_iid         |bootstrap   |          33|           34|   0.10|       0.65|       17.65|            23.38|
|power_residual_2h |raw         |          36|           35|   0.05|       0.80|       25.71|            25.71|
|power_residual_2h |day_ss      |          36|           35|   0.04|       0.80|       20.00|            14.29|
|power_residual_2h |index_qs_sb |          36|           35|   0.06|       0.80|       20.00|            22.86|
|power_residual_2h |time_6_ss   |          36|           35|   0.05|       0.80|       22.86|            22.86|
|power_residual_2h |time_12_ss  |          36|           35|   0.05|       0.80|       22.86|            22.86|
|power_residual_2h |time_24_ss  |          36|           35|   0.04|       0.80|       17.14|            17.14|
|power_residual_2h |bootstrap   |          31|           27|   0.10|       0.55|       22.22|            24.26|

## Bootstrap outcomes

|scenario          |status                  | Freq|
|:-----------------|:-----------------------|----:|
|factor_only       |ok                      |   33|
|heavy_residual_2h |ok                      |   21|
|iid               |ok                      |   33|
|residual_12h      |ok                      |   11|
|residual_2h       |ok                      |   31|
|residual_6h       |ok                      |   20|
|residual_unequal  |ok                      |   29|
|heavy_residual_2h |static_unusable         |    1|
|residual_12h      |static_unusable         |    3|
|residual_6h       |static_unusable         |    1|
|factor_only       |too_few_valid_bootstrap |    3|
|heavy_residual_2h |too_few_valid_bootstrap |   14|
|iid               |too_few_valid_bootstrap |    3|
|residual_12h      |too_few_valid_bootstrap |   22|
|residual_2h       |too_few_valid_bootstrap |    5|
|residual_6h       |too_few_valid_bootstrap |   15|
|residual_unequal  |too_few_valid_bootstrap |    7|

|scenario          | attempted_draws| valid_draws| usable_outer| bounds_straddle_5pct| median_factor_hours| median_residual_hours|
|:-----------------|---------------:|-----------:|------------:|--------------------:|-------------------:|---------------------:|
|factor_only       |            1404|        1393|           33|                    0|                3.80|                  0.00|
|heavy_residual_2h |            1365|        1266|           21|                    0|                2.74|                  1.49|
|iid               |            1404|        1392|           33|                    0|                0.31|                  0.19|
|residual_12h      |            1287|        1108|           11|                    0|                5.61|                  9.16|
|residual_2h       |            1404|        1384|           31|                    0|                3.84|                  1.93|
|residual_6h       |            1365|        1275|           20|                    2|                4.19|                  5.14|
|residual_unequal  |            1404|        1365|           29|                    0|                4.14|                  2.60|

The current bootstrap missed the availability target in 7 of 7 null scenarios (8.3–69.4% unusable). Rates among usable fits do not validate the procedure. Before a larger rate study, diagnose the inner CFA failures and evaluate one prespecified boundary-handling policy applied identically to observed and simulated fits.

## Calibration by coverage

|scenario          |coverage |method      | attempted| usable| unusable_pct| reject_pct| lo_pct| hi_pct| common_n| common_pct|
|:-----------------|:--------|:-----------|---------:|------:|------------:|----------:|------:|------:|--------:|----------:|
|factor_only       |longer   |raw         |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|factor_only       |longer   |oracle      |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|factor_only       |longer   |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|factor_only       |longer   |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|factor_only       |longer   |time_6_ss   |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|factor_only       |longer   |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|factor_only       |longer   |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|factor_only       |longer   |bootstrap   |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|heavy_residual_2h |longer   |raw         |        12|     11|         8.33|       0.00|   0.00|  28.49|        7|       0.00|
|heavy_residual_2h |longer   |day_ss      |        12|     11|         8.33|       0.00|   0.00|  28.49|        7|       0.00|
|heavy_residual_2h |longer   |index_qs_sb |        12|     11|         8.33|       0.00|   0.00|  28.49|        7|       0.00|
|heavy_residual_2h |longer   |time_6_ss   |        12|     11|         8.33|       0.00|   0.00|  28.49|        7|       0.00|
|heavy_residual_2h |longer   |time_12_ss  |        12|     11|         8.33|       0.00|   0.00|  28.49|        7|       0.00|
|heavy_residual_2h |longer   |time_24_ss  |        12|     11|         8.33|       0.00|   0.00|  28.49|        7|       0.00|
|heavy_residual_2h |longer   |bootstrap   |        12|      7|        41.67|      14.29|   0.36|  57.87|        7|      14.29|
|iid               |longer   |raw         |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|iid               |longer   |oracle      |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|iid               |longer   |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|iid               |longer   |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|iid               |longer   |time_6_ss   |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|iid               |longer   |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|iid               |longer   |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|iid               |longer   |bootstrap   |        12|     11|         8.33|       0.00|   0.00|  28.49|       11|       0.00|
|residual_12h      |longer   |raw         |        12|     10|        16.67|      40.00|  12.16|  73.76|        3|       0.00|
|residual_12h      |longer   |oracle      |        12|     10|        16.67|       0.00|   0.00|  30.85|        3|       0.00|
|residual_12h      |longer   |day_ss      |        12|     10|        16.67|       0.00|   0.00|  30.85|        3|       0.00|
|residual_12h      |longer   |index_qs_sb |        12|     10|        16.67|       0.00|   0.00|  30.85|        3|       0.00|
|residual_12h      |longer   |time_6_ss   |        12|     10|        16.67|      10.00|   0.25|  44.50|        3|       0.00|
|residual_12h      |longer   |time_12_ss  |        12|     10|        16.67|      10.00|   0.25|  44.50|        3|       0.00|
|residual_12h      |longer   |time_24_ss  |        12|     10|        16.67|       0.00|   0.00|  30.85|        3|       0.00|
|residual_12h      |longer   |bootstrap   |        12|      3|        75.00|       0.00|   0.00|  70.76|        3|       0.00|
|residual_2h       |longer   |raw         |        12|     12|         0.00|      16.67|   2.09|  48.41|       12|      16.67|
|residual_2h       |longer   |oracle      |        12|     12|         0.00|       8.33|   0.21|  38.48|       12|       8.33|
|residual_2h       |longer   |day_ss      |        12|     12|         0.00|      16.67|   2.09|  48.41|       12|      16.67|
|residual_2h       |longer   |index_qs_sb |        12|     12|         0.00|       8.33|   0.21|  38.48|       12|       8.33|
|residual_2h       |longer   |time_6_ss   |        12|     12|         0.00|       8.33|   0.21|  38.48|       12|       8.33|
|residual_2h       |longer   |time_12_ss  |        12|     12|         0.00|       8.33|   0.21|  38.48|       12|       8.33|
|residual_2h       |longer   |time_24_ss  |        12|     12|         0.00|      25.00|   5.49|  57.19|       12|      25.00|
|residual_2h       |longer   |bootstrap   |        12|     12|         0.00|       8.33|   0.21|  38.48|       12|       8.33|
|residual_6h       |longer   |raw         |        12|     11|         8.33|      18.18|   2.28|  51.78|        6|      33.33|
|residual_6h       |longer   |oracle      |        12|     11|         8.33|      18.18|   2.28|  51.78|        6|      33.33|
|residual_6h       |longer   |day_ss      |        12|     11|         8.33|      18.18|   2.28|  51.78|        6|      33.33|
|residual_6h       |longer   |index_qs_sb |        12|     11|         8.33|      18.18|   2.28|  51.78|        6|      33.33|
|residual_6h       |longer   |time_6_ss   |        12|     11|         8.33|      18.18|   2.28|  51.78|        6|      33.33|
|residual_6h       |longer   |time_12_ss  |        12|     11|         8.33|      18.18|   2.28|  51.78|        6|      33.33|
|residual_6h       |longer   |time_24_ss  |        12|     11|         8.33|      18.18|   2.28|  51.78|        6|      33.33|
|residual_6h       |longer   |bootstrap   |        12|      6|        50.00|       0.00|   0.00|  45.93|        6|       0.00|
|residual_unequal  |longer   |raw         |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|residual_unequal  |longer   |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|residual_unequal  |longer   |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|residual_unequal  |longer   |time_6_ss   |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|residual_unequal  |longer   |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|residual_unequal  |longer   |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|residual_unequal  |longer   |bootstrap   |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|factor_only       |middle   |raw         |        12|     12|         0.00|       8.33|   0.21|  38.48|       11|       9.09|
|factor_only       |middle   |oracle      |        12|     12|         0.00|       8.33|   0.21|  38.48|       11|       9.09|
|factor_only       |middle   |day_ss      |        12|     12|         0.00|      16.67|   2.09|  48.41|       11|      18.18|
|factor_only       |middle   |index_qs_sb |        12|     12|         0.00|       8.33|   0.21|  38.48|       11|       9.09|
|factor_only       |middle   |time_6_ss   |        12|     12|         0.00|       8.33|   0.21|  38.48|       11|       9.09|
|factor_only       |middle   |time_12_ss  |        12|     12|         0.00|      16.67|   2.09|  48.41|       11|      18.18|
|factor_only       |middle   |time_24_ss  |        12|     12|         0.00|      16.67|   2.09|  48.41|       11|      18.18|
|factor_only       |middle   |bootstrap   |        12|     11|         8.33|       9.09|   0.23|  41.28|       11|       9.09|
|heavy_residual_2h |middle   |raw         |        12|     12|         0.00|      25.00|   5.49|  57.19|        9|      11.11|
|heavy_residual_2h |middle   |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|heavy_residual_2h |middle   |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|heavy_residual_2h |middle   |time_6_ss   |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|heavy_residual_2h |middle   |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|heavy_residual_2h |middle   |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|heavy_residual_2h |middle   |bootstrap   |        12|      9|        25.00|       0.00|   0.00|  33.63|        9|       0.00|
|iid               |middle   |raw         |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|iid               |middle   |oracle      |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|iid               |middle   |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|iid               |middle   |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|iid               |middle   |time_6_ss   |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|iid               |middle   |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|iid               |middle   |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|iid               |middle   |bootstrap   |        12|     12|         0.00|       0.00|   0.00|  26.46|       12|       0.00|
|residual_12h      |middle   |raw         |        12|     12|         0.00|      50.00|  21.09|  78.91|        6|      50.00|
|residual_12h      |middle   |oracle      |        12|     12|         0.00|       0.00|   0.00|  26.46|        6|       0.00|
|residual_12h      |middle   |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|        6|       0.00|
|residual_12h      |middle   |index_qs_sb |        12|     12|         0.00|       8.33|   0.21|  38.48|        6|       0.00|
|residual_12h      |middle   |time_6_ss   |        12|     12|         0.00|      41.67|  15.17|  72.33|        6|      33.33|
|residual_12h      |middle   |time_12_ss  |        12|     12|         0.00|      16.67|   2.09|  48.41|        6|       0.00|
|residual_12h      |middle   |time_24_ss  |        12|     12|         0.00|       8.33|   0.21|  38.48|        6|       0.00|
|residual_12h      |middle   |bootstrap   |        12|      6|        50.00|       0.00|   0.00|  45.93|        6|       0.00|
|residual_2h       |middle   |raw         |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_2h       |middle   |oracle      |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_2h       |middle   |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_2h       |middle   |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_2h       |middle   |time_6_ss   |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_2h       |middle   |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_2h       |middle   |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_2h       |middle   |bootstrap   |        12|      9|        25.00|       0.00|   0.00|  33.63|        9|       0.00|
|residual_6h       |middle   |raw         |        12|     12|         0.00|      33.33|   9.92|  65.11|        3|      33.33|
|residual_6h       |middle   |oracle      |        12|     12|         0.00|       0.00|   0.00|  26.46|        3|       0.00|
|residual_6h       |middle   |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|        3|       0.00|
|residual_6h       |middle   |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|        3|       0.00|
|residual_6h       |middle   |time_6_ss   |        12|     12|         0.00|       8.33|   0.21|  38.48|        3|       0.00|
|residual_6h       |middle   |time_12_ss  |        12|     12|         0.00|       8.33|   0.21|  38.48|        3|       0.00|
|residual_6h       |middle   |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|        3|       0.00|
|residual_6h       |middle   |bootstrap   |        12|      3|        75.00|       0.00|   0.00|  70.76|        3|       0.00|
|residual_unequal  |middle   |raw         |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_unequal  |middle   |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_unequal  |middle   |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_unequal  |middle   |time_6_ss   |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_unequal  |middle   |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_unequal  |middle   |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|        9|       0.00|
|residual_unequal  |middle   |bootstrap   |        12|      9|        25.00|       0.00|   0.00|  33.63|        9|       0.00|
|factor_only       |shorter  |raw         |        12|     12|         0.00|       8.33|   0.21|  38.48|       10|      10.00|
|factor_only       |shorter  |oracle      |        12|     12|         0.00|       8.33|   0.21|  38.48|       10|      10.00|
|factor_only       |shorter  |day_ss      |        12|     12|         0.00|       8.33|   0.21|  38.48|       10|      10.00|
|factor_only       |shorter  |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|factor_only       |shorter  |time_6_ss   |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|factor_only       |shorter  |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|factor_only       |shorter  |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|factor_only       |shorter  |bootstrap   |        12|     10|        16.67|      10.00|   0.25|  44.50|       10|      10.00|
|heavy_residual_2h |shorter  |raw         |        12|     12|         0.00|      50.00|  21.09|  78.91|        5|      40.00|
|heavy_residual_2h |shorter  |day_ss      |        12|     12|         0.00|       8.33|   0.21|  38.48|        5|      20.00|
|heavy_residual_2h |shorter  |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|        5|       0.00|
|heavy_residual_2h |shorter  |time_6_ss   |        12|     12|         0.00|       0.00|   0.00|  26.46|        5|       0.00|
|heavy_residual_2h |shorter  |time_12_ss  |        12|     12|         0.00|       8.33|   0.21|  38.48|        5|      20.00|
|heavy_residual_2h |shorter  |time_24_ss  |        12|     12|         0.00|       8.33|   0.21|  38.48|        5|      20.00|
|heavy_residual_2h |shorter  |bootstrap   |        12|      5|        58.33|      40.00|   5.27|  85.34|        5|      40.00|
|iid               |shorter  |raw         |        12|     12|         0.00|       8.33|   0.21|  38.48|       10|      10.00|
|iid               |shorter  |oracle      |        12|     12|         0.00|       8.33|   0.21|  38.48|       10|      10.00|
|iid               |shorter  |day_ss      |        12|     12|         0.00|      16.67|   2.09|  48.41|       10|      10.00|
|iid               |shorter  |index_qs_sb |        12|     12|         0.00|       8.33|   0.21|  38.48|       10|      10.00|
|iid               |shorter  |time_6_ss   |        12|     12|         0.00|       8.33|   0.21|  38.48|       10|      10.00|
|iid               |shorter  |time_12_ss  |        12|     12|         0.00|      16.67|   2.09|  48.41|       10|      10.00|
|iid               |shorter  |time_24_ss  |        12|     12|         0.00|      16.67|   2.09|  48.41|       10|      10.00|
|iid               |shorter  |bootstrap   |        12|     10|        16.67|      10.00|   0.25|  44.50|       10|      10.00|
|residual_12h      |shorter  |raw         |        12|     11|         8.33|      54.55|  23.38|  83.25|        2|     100.00|
|residual_12h      |shorter  |oracle      |        12|     11|         8.33|       0.00|   0.00|  28.49|        2|       0.00|
|residual_12h      |shorter  |day_ss      |        12|     11|         8.33|      18.18|   2.28|  51.78|        2|      50.00|
|residual_12h      |shorter  |index_qs_sb |        12|     11|         8.33|       9.09|   0.23|  41.28|        2|       0.00|
|residual_12h      |shorter  |time_6_ss   |        12|     11|         8.33|      36.36|  10.93|  69.21|        2|      50.00|
|residual_12h      |shorter  |time_12_ss  |        12|     11|         8.33|      18.18|   2.28|  51.78|        2|      50.00|
|residual_12h      |shorter  |time_24_ss  |        12|     11|         8.33|      18.18|   2.28|  51.78|        2|      50.00|
|residual_12h      |shorter  |bootstrap   |        12|      2|        83.33|      50.00|   1.26|  98.74|        2|      50.00|
|residual_2h       |shorter  |raw         |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|residual_2h       |shorter  |oracle      |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|residual_2h       |shorter  |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|residual_2h       |shorter  |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|residual_2h       |shorter  |time_6_ss   |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|residual_2h       |shorter  |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|residual_2h       |shorter  |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       10|       0.00|
|residual_2h       |shorter  |bootstrap   |        12|     10|        16.67|       0.00|   0.00|  30.85|       10|       0.00|
|residual_6h       |shorter  |raw         |        12|     12|         0.00|      16.67|   2.09|  48.41|       11|      18.18|
|residual_6h       |shorter  |oracle      |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|residual_6h       |shorter  |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|residual_6h       |shorter  |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|residual_6h       |shorter  |time_6_ss   |        12|     12|         0.00|       8.33|   0.21|  38.48|       11|       9.09|
|residual_6h       |shorter  |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|residual_6h       |shorter  |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|       11|       0.00|
|residual_6h       |shorter  |bootstrap   |        12|     11|         8.33|       0.00|   0.00|  28.49|       11|       0.00|
|residual_unequal  |shorter  |raw         |        12|     12|         0.00|      16.67|   2.09|  48.41|        8|       0.00|
|residual_unequal  |shorter  |day_ss      |        12|     12|         0.00|       0.00|   0.00|  26.46|        8|       0.00|
|residual_unequal  |shorter  |index_qs_sb |        12|     12|         0.00|       0.00|   0.00|  26.46|        8|       0.00|
|residual_unequal  |shorter  |time_6_ss   |        12|     12|         0.00|       8.33|   0.21|  38.48|        8|       0.00|
|residual_unequal  |shorter  |time_12_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|        8|       0.00|
|residual_unequal  |shorter  |time_24_ss  |        12|     12|         0.00|       0.00|   0.00|  26.46|        8|       0.00|
|residual_unequal  |shorter  |bootstrap   |        12|      8|        33.33|       0.00|   0.00|  36.94|        8|       0.00|

This study conditions on the observed response mask. It does not model informative nonresponse, compare day- versus time-of-day-adjusted measurement models, or supply revised pooled Westhoff p-values.
