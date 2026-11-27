# Westhoff observed outcomes: descriptive time-series sensitivity

**Exploratory comparisons, not calibrated Westhoff inference.** No pooled or invariance tests were run.

The [openESM Westhoff 2.0.0 dataset](https://openesmdata.org/datasets/0008_westhoff/) uses five semi-random prompts per day across 21 days. We fit the vignette's four-item one-factor configural covariance model (2 df) separately to each participant's complete rows. No person identifiers are reported.

```sh
Rscript --vanilla data-raw/westhoff_observed_diagnostics.R
```

## Same-participant comparison

113 attempted; 107 converged; 88 converged and admissible.

The cutoff is the nominal 5% chi-square threshold, not a validated decision rule for these data. The time-series common cohort has 88 participants and excludes MLR. The other common columns use the intersection across all methods including MLR; the last two columns show changes in either direction against raw ML. MLR is a fresh complete-row, independence-based comparator, not a serial correction or a reproduction of all FIML/Swain and screening choices in the vignette.

|method          | usable| above_nominal_5pct_cutoff| time_common_above_cutoff| common_usable| common_above_cutoff| above_only_for_raw| above_only_for_method|
|:---------------|------:|-------------------------:|------------------------:|-------------:|-------------------:|------------------:|---------------------:|
|raw             |     88|                        36|                       36|            82|                  31|                  0|                     0|
|mlr             |     82|                        33|                       NA|            82|                  33|                  3|                     5|
|day_ss          |     88|                        21|                       21|            82|                  18|                 14|                     1|
|index_qs_sb     |     88|                        21|                       21|            82|                  18|                 14|                     1|
|time_6_ss       |     88|                        22|                       22|            82|                  19|                 14|                     2|
|time_12_ss      |     88|                        22|                       22|            82|                  19|                 13|                     1|
|time_24_ss      |     88|                        22|                       22|            82|                  19|                 13|                     1|
|scheduled_12_ss |     88|                        22|                       22|            82|                  19|                 13|                     1|
|start_12_ss     |     88|                        22|                       22|            82|                  19|                 13|                     1|

### Common cohort by prompt coverage

| min_prompts| max_prompts| people| common_usable| raw_above| day_above| index_above|
|-----------:|-----------:|------:|-------------:|---------:|---------:|-----------:|
|          75|          89|     18|            15|         5|         3|           3|
|          90|          99|     44|            33|        10|         7|           7|
|         100|         105|     51|            34|        16|         8|           8|

## Dependence in CFA discrepancy directions

For each admissible fit, project centered sample-covariance moments into the two expected-information discrepancy directions. Estimate the mean signed dot product for each gap/day bin, divided by that participant's lag-zero trace. Summarize the resulting ratios across participants with available pairs. These are descriptive; centering and estimating the CFA from short series can bias them. Signed averages can hide persistent variance in particular directions or participants and do not prove cross-day independence.

|relation       |response_gap_hours | people|  pairs| median|    q25|    q75|
|:--------------|:------------------|------:|------:|------:|------:|------:|
|same day       |[0,3)              |     88|   3179|  0.017| -0.042|  0.134|
|same day       |[3,6)              |     88|   5524|  0.010| -0.044|  0.074|
|different days |[6,12)             |     88|    710| -0.007| -0.058|  0.042|
|same day       |[6,12)             |     88|   6255| -0.019| -0.059|  0.031|
|different days |[12,24)            |     88|  17911| -0.004| -0.034|  0.036|
|same day       |[12,24)            |     88|    763|  0.005| -0.069|  0.029|
|different days |[24,48)            |     88|  36341| -0.005| -0.018|  0.015|
|different days |[48,Inf)           |     88| 335614| -0.012| -0.018| -0.009|

## Clock and diurnal audit

Response time is primary, with 12-hour start- and scheduled-time alternatives for Bartlett scaled-shifted. The same item rows are retained. Alternative-clock kernels depend on pairwise distances, so they do not require reordering the responses.

|quantity                          |       0%|    10%|    50%|     90%|    100%|
|:---------------------------------|--------:|------:|------:|-------:|-------:|
|Answered prompts per person       |   75.000| 87.000| 99.000| 104.000| 105.000|
|Observed study days per person    |   19.000| 21.000| 21.000|  21.000|  21.000|
|Within-day response gaps (h)      |    0.020|  1.727|  3.062|   4.557|  12.154|
|Between-day response gaps (h)     |    8.667| 10.874| 12.262|  14.786|  72.542|
|Response minus scheduled (h)      |   -0.199|  0.051|  0.401|   1.585|   3.667|
|Response minus survey start (min) | -174.500|  1.350|  2.300|   5.567| 244.900|

|flag                                      | people|
|:-----------------------------------------|------:|
|response_before_start                     |     23|
|response_before_scheduled                 |      2|
|start_nonincreasing_in_response_order     |      2|
|scheduled_nonincreasing_in_response_order |      4|

Mean deviations from each participant's overall mean by scheduled beep (original 0–100 scale). No detrending was used.

| beep| depressed| anxious| stressed|  angry|
|----:|---------:|-------:|--------:|------:|
|    1|    -0.891|   0.417|    0.610| -0.525|
|    2|    -0.127|   0.411|    2.463|  0.474|
|    3|     0.252|   0.317|    1.960| -0.002|
|    4|     0.522|  -0.235|   -0.334|  0.201|
|    5|     0.220|  -0.903|   -4.816| -0.135|

Different nominal flags show sensitivity to the reference distribution, not changes in the fitted static model or evidence for measurement invariance.
