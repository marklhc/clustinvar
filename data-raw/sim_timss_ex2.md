# TIMSS Example 2: Gaussian exact-fit calibration

This simulation asks how often the school-level and pooled **absolute-fit** tests reject at nominal .05 when the wording-adjusted model in `~/ild_invariance/manuscript/ex2.qmd` is exactly true. It does not test equality of loadings or intercepts, assess power, or calibrate tests for ordinal responses, missing data, or the TIMSS survey design.

## Design

- Fix the school sizes to the `n_j` column, in CSV order, of `~/ild_invariance/manuscript/figures/timss2019_schools.csv`. There are 282 complete-case schools and 7,312 students; school sizes range from 5 to 56 (median 26.5), with eight at or below nine and three at or above 50. The CSV's empirical fit results and flags are not used.
- Generate independent Gaussian observations in every school from the same nine-item, one-factor population with zero means and unit factor and marginal item variances. Loadings for ASBM02A–I are `(.864, -.558, -.660, .655, .908, .728, .857, .855, .831)`, with original item directions. Residual variances are one minus the squared loadings; the only nonzero off-diagonal residual covariance is B–C (`.386`). The anchor comes from an unweighted ordinary Wishart CFA with unit factor variance on the correlation matrix of complete-case responses centered within `IDSCHOOL` in the U.S. fourth-grade TIMSS 2019 student file (`asgusam7.sav`). The loadings and B–C covariance are rounded standardized estimates, not the observed correlations or a claim about heterogeneity across schools. The microdata are not needed to reproduce the simulation.
- Following `~/ild_invariance/analysis/timss2019_invariance.R`, screen out schools with `N <= 9` or a rank-deficient/non-positive-definite sample covariance **before** fitting. Do not import the original data's covariance or admissibility exclusions: Gaussian draws can give different results. Fit each remaining school separately with the B–C residual covariance free (26 covariance df).
- Fit ordinary Wishart ML once per school. Compare its raw statistic, Swain, and Yuan (2005) using the repository's correction and pooling code. Also apply the repository's Yuan, Tian & Yanagihara (2015) arithmetic to the same Wishart statistic as a **research-only extrapolation**: most schools are below the public cutoff of 50. This arm uses the nominal tail of the sum of corrected statistics at summed df, outside public Yuan 2015 pooling. No eligibility records are manufactured; the count at `N >= 50` is descriptive only.
- Fit normal-likelihood MLM on the same data, with free means, and compare the Satorra–Bentler mean-scaled statistic with and without Swain. For the omnibus, use `pool_cluster_chisq()` with the Example 2 legacy rule: put local statistics back on the unscaled scale, sum, then divide by the df-weighted mean scaling factor. Do not simply sum the scaled statistics. Yuan corrections are not applied to MLM.

## Reproduce from the clustinvar source root

Requires the package's runtime dependencies and `pkgload` to run against the current source. The default is one replication on one worker (smoke only). The arguments are replication count, optional new output directory, worker count, seed, and optional school-size CSV path.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript --vanilla data-raw/sim_timss_ex2.R

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript --vanilla data-raw/sim_timss_ex2.R 100 /tmp/opencode/timss-ex2-pilot 4 201902
```

Use one worker on Windows. Independent replication streams are fixed by the seed and replication index, not by the worker count. Without an output directory the runner prints a summary only; with one it also saves run metadata and three CSVs:

- `schools.csv`: size, screening result, ordinary and MLM fit status, nominal p-values for available arms before matching, and common-cohort membership. The school slot is the row index in the source CSV. Failed fits or invalid base statistics/scales are distinguished from valid-statistic fits that fail admissibility; missing corrections are visible as missing tails after an admissible base fit.
- `replications.csv`: available school counts per arm before matching, common contributor counts (including `N >= 50`), within-replication rejection fractions, and pooled nominal p-values and rejection indicators. All six arms use the same admissible, valid common cohort for both rejection summaries. No p-value screening or multiplicity adjustment is used.
- `summary.csv`: averages of the nonempty replications' school rejection fractions (schools weighted equally within a replication), pooled rejection rates over available replications, and Monte Carlo SEs from the SD of the corresponding replication-level values divided by the square root of their count. SEs with one replication are unavailable; a zero plug-in SE from all or no rejections does not establish certainty. Full and partial refer to retention **after** structural screening; an empty common cohort gives no pooled or individual rejection rate for that replication. The reported rates are conditional on the matched contributors, not on all schools passing the structural screen.

The pooled tails are nominal. In particular, a fixed school-size distribution with many small schools can accumulate small per-school calibration errors in a large omnibus. A small pilot can flag such discrepancies but does not precisely estimate a rejection rate near .05.

## Pilot results

The 100-replication run used seed `201902`, R 4.6.2, and lavaan 0.7-3.
Every replication yielded a pool, with 263–273 common contributing schools
(mean 269.62). No replication retained every screened school. The three
schools meeting the Yuan 2015 sample-size cutoff contributed in every
replication; the research arm also used the smaller matched schools.

| Method | School rejection (MCSE, percentage points) | Pooled rejection | Pooled 95% MC interval |
|:--|--:|--:|--:|
| Wishart ML | 28.15% (0.25) | 100/100 | 96.3–100.0% |
| Wishart ML + Swain | 8.41% (0.17) | 94/100 | 87.5–97.2% |
| Wishart ML + Yuan 2005 | 6.30% (0.15) | 46/100 | 36.6–55.7% |
| Wishart ML + Yuan 2015 (research extrapolation) | 5.68% (0.15) | 22/100 | 15.0–31.1% |
| MLM | 38.17% (0.29) | 100/100 | 96.3–100.0% |
| MLM + Swain | 17.35% (0.23) | 100/100 | 96.3–100.0% |

Pooled intervals are pointwise Wilson intervals across the 100 independent
replications. Neither correction brought the pooled rejection rate near
5%. The extrapolated Yuan 2015 statistic was closest to 5% at the school
level but still rejected 22% of pools. For the manuscript's analysis,
Swain reduced the school-level MLM rejection rate substantially, but the
Swain–SB omnibus rejected in all 100 correctly specified Gaussian
replications. A small nominal omnibus p-value therefore cannot by itself
establish misfit in this design. The pilot does not evaluate calibration
for the ordinal TIMSS responses.
