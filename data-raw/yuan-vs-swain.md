# Yuan 2005 vs Swain vs Bartlett small-sample corrections

This note documents the research scripts that compare Yuan's (2005) small-sample
chi-square correction, as reported by Herzog and Boomsma (2009), with the package's
existing Swain (1975) correction and Bartlett's (1950) reference factor. It also
records the separate Yuan, Yang & Jiang (2017) `e20` arm.

The package also implements Yuan, Yang & Jiang's (2017) `e20` empirical correction
of the mean-scaled Satorra–Bentler statistic. Unlike the three factors above, it is
not a closed-form multiplier: it uses 20 empirical predictors, the residual
eigenvalue spectrum, and Mardia's multivariate skewness and kurtosis. It is available
only for independent configural, unweighted, continuous listwise Wishart MLM fits
with retained raw cases. The simulation arm is therefore local only and is added to
the two-factor MLM study; it is not available for the MLR or ordinal designs.

## Correction factors

For a covariance structure model with `k` latent variables, `p` observed variables,
`d` degrees of freedom, and effective sample size `n` (`N - 1` for Wishart;
`N` for normal likelihood):

```latex
b = 1 - \frac{4k + 2p + 5}{6n} \qquad \text{(Bartlett)}
```

```latex
y = 1 - \frac{2k + 2p + 7}{6n} \qquad \text{(Yuan 2005)}
```

```latex
s = 1 - \frac{p(2p^2 + 3p - 1) - q(2q^2 + 3q - 1)}{12dn}
```

where

```latex
q = \frac{\sqrt{1 + 4p(p + 1) - 8d} - 1}{2}
```

Each factor multiplies the ordinary ML chi-square: `T_c = c * T_ML`. Because
`4k + 2p + 5 > 2k + 2p + 7` for `k > 1`, the factors satisfy
`b < y`. Yuan 2005 and Bartlett coincide exactly when `k = 1`. Swain does not use
`k`; its factor depends on `p`, `d`, and `n`. In the models studied by Herzog
and Boomsma the ordering is `b < y < s < 1`, so Swain is the least corrective
of the three (`T_MLb < T_MLy < T_MLs < T_ML`); that ordering is not universal.

For eligible ordinary ML fits, `cluster_fit(small_sample_correction = "yuan2005")`
adds Yuan 2005 statistics alongside the original fit statistics. Pool them with
`pool_cluster_chisq(fit, chisq_col = "chisq.yuan2005", use_swain = FALSE)`, which
sums the available corrected statistics. The simulation scripts also use
internal post-hoc helpers for Bartlett and for corrections to scaled tests.
The scaled arms keep the original df-weighted legacy pooling rule.

## Herzog and Boomsma (2009) worked example

Their application has `p = 25`, `d = 265`, and `N = 54` (`n = 53`). With
`T_ML = 398.291`, the Swain factor is `0.819`, giving `T_MLs = 326.240`,
`RMSEA_s = 0.066`, and a 90% CI `[0.037, 0.089]`. These Swain results are
reproduced to the reported precision and are checked
in `tests/testthat/test-yuan-correction.R` and by
`validate_hb_example()` in `data-raw/sim_hb2009_yuan.R`.

## Study families

Run these scripts from the package root. `SIM_DEFINE_ONLY=true` loads
definitions without running the grid; `SIM_REPS=100` runs a pilot. Use
`SIM_PRODUCTION=true SIM_REPS=2500 SIM_SEED=12345` for the three clustered
production grids, and `SIM_PRODUCTION=true SIM_REPS=10000 SIM_SEED=12345`
for the H&B grid. `SIM_CORES` controls forking. The pilot outputs are local;
the ordinal runner also writes a separate `data/sim_res_ordinal_yuan.rda`
after a complete production grid. Only pilots have been run for the four
non-MLM scripts in the table. The completed robust studies are separate:
[two-factor MLM](sim_res_mlm_yuan.md) and
[one-factor Gaussian companion](sim_res_robust_gaussian.md). The two-factor
MLM study has a local Yuan 2017 arm; its archived pilot and production tables
predate that arm, and a dedicated 100-replication pilot with the arm enabled has
now been run.

The archival arm label `yuan` refers to Yuan 2005, not the package's `"yuan"`
selector for Yuan 2015. Archive labels and filenames are unchanged.

| Script | Family | Arms | Notes |
| --- | --- | --- | --- |
| `sim_res_yuan.R` | ordinary ML, clustered two-level CFA | raw, swain, `yuan` (Yuan 2005), bartlett | `k` in `{1, 2}`; `k = 1` makes Yuan 2005 equal Bartlett, so the `k = 2` arm is the informative comparison |
| `sim_res_mlr_yuan.R` | robust MLR, scaled omnibus | raw, swain, `yuan` (Yuan 2005), bartlett | Yuan 2005/Bartlett applied to the scaled statistic are labelled heuristic; the `k = 2` arm again separates Yuan 2005 from Bartlett |
| `sim_res_ordinal_yuan.R` | ordinal category codes, ML and MLR | raw, swain, `yuan` (Yuan 2005), bartlett | categorical data violate the continuous-ML derivation, so all corrected arms are empirical extrapolations |
| `sim_res_mlm_yuan.R` | continuous Wishart MLM, Gaussian and t10 | SB, Swain, Yuan 2005, ML, Bartlett, MLMVS, Yuan 2017, Yuan 2015 | the Yuan 2017 and Yuan 2015 local study arms are separate Wishart MLM refits; neither is pooled, and neither local arm is run in the MLR or ordinal designs |
| `sim_hb2009_yuan.R` | single-level adaptation of H&B (2009) | T_ML, T_MLb, T_MLy, T_MLs | 24 indicators, four factors, M0-M4, `N` in `{50, 75, 100, 150, 200}`; checks the reported Swain example and compares relative bias and coverage |

The Gaussian clustered studies generate data under the configural and metric
covariance nulls. Metric fits reuse estimated reference loadings, so their
rejection rates assess the calibration of that nominal pooled procedure. The
ordinal study separates observed-score null calibration from sensitivity to
thresholding. The H&B study uses the population misspecifications in their
Table 1 and reports relative mean bias, relative SD bias, RMSEA, and 90% CI
coverage for each estimator.

## The `k = 2` design

Yuan 2005 and Bartlett are identical for `k = 1`. To make the comparison
informative, `sim_res_yuan.R` and `sim_res_mlr_yuan.R` add an eight-indicator,
two-factor within model (`fw1 =~ y1 + y2 + y3 + y4`, `fw2 =~ y5 + y6 + y7 +
y8`) with correlated within factors (`rho = .30`). The grid keeps `J` in `{10, 50}`
and `n_j` in `{20, 50}` for `k = 2`, and the full `n_j = 500` cells for `k = 1`,
so the two arms are comparable in cost.

## Yuan 2017 arm

`sim_res_mlm_yuan.R` adds a separate local `Yuan2017` arm to the two-factor
Gaussian/t10 MLM study. Each replication refits all 50 clusters in one public
`cluster_fit()` call with `estimator = "MLM"`, `likelihood = "wishart"`,
listwise missingness, expected/structured information, and
`small_sample_correction = "yuan2017"`. The archived normal-likelihood SB,
Swain, Yuan 2005, ML, Bartlett, and MLMVS arms are unchanged.

The arm requires a converged, structurally admissible, independent, single-group,
single-level covariance model with retained unweighted continuous cases,
positive df, and `p < N`. Observed means may vary freely, but fixed exogenous
moments, custom NACOV, equality/inequality constraints, and bounds are rejected.
It uses `(N - dot)/(N - 1)` on the Wishart SB statistic and a nominal
chi-square tail. The same fits retain the Wishart SB statistic as `SB_wishart`,
so the contrast against `SB_wishart` isolates `e20` from the likelihood
convention; the contrasts against the archived normal-likelihood SB and Swain
arms also mix the `N` versus `N - 1` scaling. All three contrasts restrict
both sides to the arm's availability cohort. It is not pooled and has no
corrected RMSEA. The arm's availability table aggregates package-available,
matched, and unavailable counts across replications and reports the most
common ineligibility reason. At `p = 8` and small `n`, the Table 2
extrapolation note is descriptive, not an ineligibility flag. The archived pilot
and production tables predate this arm and do not include it; a dedicated pilot
with the arm enabled is reported in the [MLM study note](sim_res_mlm_yuan.md).

## Pilot check of the H&B design

A 100-replication pilot (`SIM_REPS=100 SIM_CORES=16`) reproduces the ordering in
H&B: the correction factors satisfy `b < y < s < 1` in every M0-M4 condition, and
the empirical relative mean bias satisfies `T_MLb < T_MLy < T_MLs` in all 25 cells.
At the null model (M0) with `N = 50`, the 90% CI coverage of the true RMSEA is
0.19 for uncorrected ML, 0.88 for Bartlett, 0.91 for Yuan 2005, and 0.88 for Swain;
at `N = 200` it is 0.89, 0.95, 0.97, and 0.96. The uncorrected statistic is
badly anticonservative at small `N`. The package's lower bound is truncated at
zero, so the ideal coverage at M0 is 95%, not 90%; the M0 rows are therefore not
directly comparable to H&B's Tables 3-5, which use an untruncated noncentrality
interval. For the misspecified models (M1-M4), where the ideal is 90%, the pilot
tracks H&B's ordering and approximate coverage (for example M4 at `N = 50`: 0.70,
0.80, and 0.89 versus H&B's 0.76, 0.83, and 0.89 for Bartlett, Yuan 2005, and
Swain). The pilot fits use the Wishart likelihood with `n = N - 1`, matching the
`N - 1` statistic in H&B; bias and coverage are evaluated against the minimum
discrepancy of the implemented population model (0.239, 0.469, 1.340, 2.266 for
M1-M4), which is close to but not identical to H&B's rounded Table 1 values
(0.241, 0.480, 1.349, 2.264). This is the pattern H&B report, and it is the
reason Swain remains the package's default. Fits with nonconvergence or an
improper solution are dropped and reported through `Valid_Reps` rather than
replaced by fresh draws as in H&B. The fits start from lavaan's defaults;
H&B started from population values.
`validate_hb_example()` reproduces the reported Swain factor, statistic, RMSEA, and
interval before the grid runs. The 10,000-replication production grid has
not been run; pilot output stays in `data-local/`.

## Calibration of the clustered studies

Earlier Gaussian ML and MLR pilot rates are superseded: matrix recycling mixed
item intercepts across observations within a cluster. Both scripts now use the
same generator, which applies one intercept per cluster and item and constructs
factor contributions from the loading matrix. Before simulation, both scripts
verify that the fitted within-factor syntax reproduces the population covariance
at `k = 1` and `k = 2`, with free or population-fixed loadings.

Gaussian rejection rates are conditional on all four arms being usable on the
same clusters for that likelihood and constraint. Report those rates beside
`Valid_Reps_<likelihood>_<constraint>`, the fraction of paired replications.
`Valid_Reps` requires paired results for all likelihood and constraint
combinations. Compare the rates with 0.05 rather than ranking corrections by
how much they reduce rejection.

The ordinal calibration design sets item-specific cluster shifts to zero.
Conditional on a cluster's shared shift, its observed item scores are exchangeable
and have compound-symmetric covariance, which satisfies the one-factor
configural and metric covariance models. The calibration and latent-response
sensitivity designs each have 48 cells, including small and unbalanced
conditions. With item-specific shifts, thresholding can violate the
observed-score models, so rejection in the sensitivity design is not a size
estimate. Use the ordinal matched-cohort contrasts for method comparisons and
report their paired fractions; the full-cluster summaries show how often every
planned cluster contributes. The ordinal model has one factor, so Yuan 2005 and
Bartlett coincide.

### Gaussian ML pilot

In the corrected 100-replication pilot, the Wishart configural rejection
rates below are averages across design cells within each factor count.
Within each cell the four arms use the same contributing clusters and
replications.

| Factors | Raw | Swain | Yuan 2005 | Bartlett |
| --- | ---: | ---: | ---: | ---: |
| 1 | 10.8% | 4.4% | 3.4% | 3.4% |
| 2 | 67.0% | 19.9% | 4.0% | 1.8% |

These averages hide variation across cells. In the balanced two-factor cell
with 10 clusters of 20, all 100 replications were usable and rejection was
80%, 9%, 2%, and 1%, respectively. In the unbalanced two-factor cell with 50
clusters and nominal size 50, only 29 of 100 replications supported a matched
comparison. The Yuan 2005 rejection rate there was 2 of 29, so the estimate is
conditional on substantial attrition. The nominal target is 5%.

### Gaussian MLR pilot

In the corrected 100-replication pilot, the scaled configural test remained
liberal under the Gaussian covariance null. These are equal-cell averages
of rejection rates on matched replications:

| Factors | Likelihood | Raw | Swain | Yuan 2005 | Bartlett |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | Normal | 25.6% | 16.7% | 14.1% | 14.1% |
| 1 | Wishart | 29.4% | 20.2% | 16.5% | 16.5% |
| 2 | Normal | 85.9% | 64.8% | 54.1% | 50.2% |
| 2 | Wishart | 87.8% | 71.4% | 61.6% | 56.0% |

None of the four arms was close to the 5% target on average. The nominal
metric tests were also liberal on average. Across the grid, 95.5% of
replications had matched results for all four likelihood/constraint
combinations; that fraction dropped to 38% for two factors in the
unbalanced cell with 50 clusters and nominal size 50. The configural rates
in that cell are conditional on 44 usable replications for normal scaling
and 40 for Wishart scaling.

### Ordinal observed-score null pilot

The 100-replication ordinal pilot completed all 96 cells. The table gives
equal-cell average rejection rates across the 48 observed-score null cells.
Within each cell, rates are calculated on replications where all four arms
pooled the same available clusters.

| Estimator | Likelihood | Constraint | Raw | Swain | Yuan 2005 = Bartlett |
| --- | --- | --- | ---: | ---: | ---: |
| ML | Normal | Configural | 56.3% | 49.5% | 47.1% |
| ML | Wishart | Configural | 53.2% | 46.1% | 42.9% |
| MLR | Normal | Configural | 35.3% | 28.4% | 25.3% |
| MLR | Wishart | Configural | 38.0% | 31.0% | 27.8% |
| ML | Normal | Metric | 57.8% | 51.1% | 48.2% |
| ML | Wishart | Metric | 54.6% | 47.9% | 46.1% |
| MLR | Normal | Metric | 44.9% | 36.3% | 31.1% |
| MLR | Wishart | Metric | 47.8% | 39.8% | 34.6% |

All arms exceeded the nominal 5% rate on average. The four-arm configural
match rate averaged 95.5–96.1%, with individual cells as low as 65%; metric
arms matched in all replications under the available-cluster policy.
Every usable MLR pool had a positive finite scaling factor, and Yuan 2005 and
Bartlett agreed exactly. The separate latent-response sensitivity results
are excluded from the table.

## Interpretation caveats

See the separate [Yuan 2015 production results](yuan2015-study-results.md)
for the follow-up comparison on 24-indicator Gaussian Wishart ML models.

The Yuan 2005 factor is derived for ordinary ML covariance structure models. Applying it to
the robust scaled statistic (`sim_res_mlr_yuan.R`) or to ordinal category codes
(`sim_res_ordinal_yuan.R`) is a labelled heuristic; those arms are descriptive and
do not establish a valid robust or categorical correction. Swain is the package's
established correction, and the H&B single-level study is the direct validation of
the formulas. Yuan 2017 is also restricted to continuous Wishart MLM; the MLR and ordinal
designs do not include it.
