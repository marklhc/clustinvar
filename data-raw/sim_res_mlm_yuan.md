# Targeted continuous-data MLM study

This null simulation asks whether multiplying the Satorra–Bentler (SB) test by
Swain's or the Yuan 2005 ordinary-ML small-sample factor improves calibration, locally
and after legacy pooling. The corrected robust arms are **heuristics**, not
theoretically justified robust corrections. A separate local arm applies the
Yuan, Yang & Jiang (2017) `e20` correction to the Wishart MLM SB statistic;
it is not pooled and is unavailable for the MLR or ordinal designs. This study
changes neither package behavior nor archived package data.

## Design and analysis

- Every cluster has the same two-factor covariance: four indicators per
  factor, all loadings 1, factor variances 1, factor correlation .30, and
  independent residual variances .50. The Gaussian arm draws directly from
  this covariance. The multivariate t10 arm multiplies each *row* of the
  corresponding Gaussian draw by `sqrt(8 / chi-square(10))`, so the population
  covariance is the same. No ordinal outcomes, missingness, reused reference
  estimates, or equality constraints.
- Each replication generates and fits 50 independent clusters, all with the
  same n (20, 50, or 500). J = 1, 10, and 50 use prefixes of those same fits.
  Local summaries use all 50 slots, not only the first cluster or an average
  over the three prefixes.
- The covariance-only CFA has 19 df. One complete-data, normal-likelihood ML
  optimization per cluster supplies the raw statistic and SB test under
  lavaan's MLM information settings (expected/structured). The `smoke` command
  checks the fitted population covariance, the generated covariance, the
  recovered tests against fresh MLM and MLMVS fits, and the pooling formulas
  against `pool_cluster_chisq()` and a fresh unconstrained multigroup MLMVS fit.
- The SB, SB+Swain, and SB+Yuan 2005 arms use exactly the same admissible, valid
  clusters and the same scaling factors and model df. If a fit is excluded,
  the available-prefix test uses the remaining clusters and **their** df.
  Uncorrected raw ML and SB+Bartlett are diagnostic references on that same
  cohort. The corrections use the normal-likelihood n denominator.
- The separate `Yuan2015` arm is also local only. It is the package's heuristic
  Yuan, Tian & Yanagihara (2015) factor applied to the same Wishart MLM
  statistic, obtained from a second `cluster_fit()` call with
  `small_sample_correction = "yuan2015"` on the same data and options. It has
  its own cohort (`usable` with a finite corrected statistic). Its head-to-head
  contrasts with Yuan 2017 (and with SB_wishart, SB, and Swain) use the common
  cohort on which both corrections are finite. The package labels the scaled
  extension heuristic, so the arm is a comparison, not a validated correction.
  Like Yuan 2017 it never enters `mlm_pool()`, the legacy pool, or a corrected
  RMSEA. `yuan2015_availability.csv` has the same columns as the Yuan 2017 table.
- The separate `Yuan2017` arm is local only. Each replication refits all 50
  clusters in one public `cluster_fit()` call with `estimator = "MLM"`,
  `likelihood = "wishart"`, `missing = "listwise"`, `information = "expected"`,
  `h1.information = "structured"`, `constraint = "none"`, and
  `small_sample_correction = "yuan2017"`. It keeps the archived SB/Swain/Yuan
  2005/ML/Bartlett/MLMVS arms unchanged and uses its own availability cohort:
  `usable` clusters with a finite corrected statistic. The factor is
  `(N - dot)/(N - 1)` on the Wishart SB statistic, and its p-value is the
  nominal chi-square tail on `df.scaled`. The same fits retain the Wishart SB
  statistic as `SB_wishart`, so the `Yuan2017`-vs-`SB_wishart` contrast
  isolates `e20` from the likelihood convention. Every Yuan 2017 paired
  contrast, including the two against the archived SB and Swain arms,
  restricts both sides to that availability cohort. Because the archived SB
  and Swain arms use normal likelihood (`N` scaling) while Yuan 2017 and
  `SB_wishart` use Wishart (`N - 1`) scaling, those two contrasts also mix
  the likelihood convention with `e20`; read them against `SB_wishart` for
  the same-fit effect. `Yuan2017` never enters `mlm_pool()`, the legacy pool,
  or a corrected RMSEA. The `yuan2017_availability.csv` table aggregates
  attempted, available, matched, and unavailable counts across replications
  for each prefix, with the most common ineligibility reason.
- The legacy pool first multiplies each local (possibly corrected) SB
  statistic by its SB scale, sums, and divides by the df-weighted mean SB
  scale. The reference df are summed over included clusters. Raw ML simply
  sums its local statistics. The secondary, uncorrected MLMVS arm separately
  uses the subset with validated trace moments: it sums the first and second
  moments and uses their global Satterthwaite scale and df. It is not a sum
  of the locally adjusted `MLMVS` statistics and does not determine the
  primary cohort.
- Rejection is at nominal α = .05. `available` rates condition on a computable
  pool; `full` rates further require every cluster in the prefix. These are
  different conditional estimands, neither of which counts unavailable pools
  as non-rejections. Full-prefix rejection estimates may be absent or very
  imprecise when admissibility is low. Local and pooled MCSEs use replication
  as the independent unit; paired differences use the within-replication
  rejection difference on the common cohort. A replication with a zero
  denominator contributes a zero residual to the plug-in MCSE, which is the
  expected contribution for the implemented ratio estimator; a fully empty cohort
  reports `NA`. Zero observed discordances or rejections can give a zero plug-in
  MCSE, not evidence of exact calibration.

## Running and interpreting output

From the root with `pkgload` and the package dependencies installed:

```sh
Rscript data-raw/sim_res_mlm_yuan.R smoke
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MLM_CORES=32 \
  Rscript data-raw/sim_res_mlm_yuan.R pilot
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MLM_CORES=32 \
  Rscript data-raw/sim_res_mlm_yuan.R production
```

The pilot uses 100 replications per cell and seed 69177; production uses 2,500
and seed 69178. They are independent and should not be combined. An optional
`tiny` run exercises the output path with two replications per cell. Cell and
replication RNG streams are fixed independently of the number of workers.
The default output is `data-local/sim-res-mlm-yuan-{tiny,pilot,production}/`;
override it with `MLM_OUT`. Each run records a manifest and atomically saves
per-cell batches of up to 100 replications. Rerunning with matching inputs in
the same directory skips those batches. The manifest now records
`version = 3` because the Yuan 2017 and Yuan 2015 arms add local columns
and summary tables; a version-1 or version-2 run directory is refused, so
use a fresh `MLM_OUT` for runs that include the arms. If an interrupted
process leaves
`.lock`, only remove it after confirming that the PID in `.lock/pid` is no
longer running.

- `availability.csv`: attempted, converged, admissible, valid, and
  common-cohort cluster counts, plus available and full replications by J.
- `yuan2017_availability.csv`: per-J attempted, package-available, matched, and
  unavailable counts for the local Yuan 2017 arm, with the most common
  ineligibility reason. This arm is not pooled.
- `yuan2015_availability.csv`: the same table for the local Yuan 2015 arm.
- `rates.csv` and `paired.csv`: eligible denominators, rejection rates and
  paired changes, MCSEs, and discordance counts. The separate `local_rates.csv`
  and `local_paired.csv` use all cluster slots. Legacy rows use the primary
  `usable` cohort; the `Yuan2017` and `SB_wishart` rows and the three Yuan
  2017 paired contrasts use the Yuan 2017 availability cohort; the `Yuan2015`
  rate row uses its own `usable & Yuan2015_available` cohort, and its four
  paired contrasts use the common cohort on which both corrections are finite.
- `rates.csv` and `local_rates.csv` also show the mean statistic-to-df ratio,
  moments and quantiles of the centered statistic divided by the reference
  SD, the corresponding exact chi-square reference-mixture quantiles, and
  probability-integral-transform quantiles (uniform under calibration).
  `scales.csv` describes the local SB scaling factors on the primary cohort.
- `summary.rds` contains the combined tables. The cell/batch RDS files retain
  cluster positions, validity and admissibility flags, warnings/errors,
  statistics and scales, trace moments, and pooled results for audit.

## Yuan 2017 arm status

The `Yuan2017` arm is implemented and checked by the smoke run. A dedicated
pilot (`data-local/sim-res-mlm-yuan-pilot-y17/`, 100 replications per cell,
seed 69177) now includes it; its results are reported below. Do not read the
archived pilot and production tables as including Yuan 2017: those runs predate
this arm and have no `Yuan2017` columns. The arm is an empirical
finite-sample adjustment to the Wishart MLM SB statistic, not a robust or
categorical correction. At `p = 8` and small `n`, the extrapolation note flags
that the condition is outside the paper's Table 2 calibration ranges; that note is
not an eligibility failure.

## Yuan 2017 pilot results (100 replications per cell)

This run enables the `Yuan2017` arm. The archived normal-likelihood arms
reproduce the earlier pilot's rates exactly, so the run adds columns and paired
contrasts rather than changing the legacy arms. `SB_wishart` is the uncorrected
Wishart SB statistic from the same fit, so its contrast with `Yuan2017` isolates
`e20` from the likelihood convention; Swain and Yuan 2005 are the archived
normal-likelihood arms.

Local available-cohort rejection rates (nominal 5%):

| Distribution | n | SB_wishart | Yuan2017 | Swain | Yuan 2005 | Available |
|---|---:|---:|---:|---:|---:|---:|
| Gaussian | 20 | 38.7% | 6.7% | 13.5% | 9.7% | 4571/5000 |
| Gaussian | 50 | 13.2% | 6.0% | 7.9% | 6.9% | 5000/5000 |
| Gaussian | 500 | 5.2% | 4.6% | 4.8% | 4.7% | 5000/5000 |
| t10 | 20 | 42.1% | 7.2% | 14.1% | 10.2% | 4321/5000 |
| t10 | 50 | 13.0% | 4.2% | 7.0% | 6.1% | 4994/5000 |
| t10 | 500 | 5.2% | 4.5% | 4.9% | 4.9% | 5000/5000 |

Paired Yuan2017-minus-comparator differences (percentage points, paired
MCSE):

| Distribution | n | vs SB_wishart | vs SB | vs Swain |
|---|---|---:|---:|---:|
| Gaussian | 20 | −32.0 (0.7) | −25.8 (0.6) | −6.7 (0.3) |
| Gaussian | 50 | −7.3 (0.3) | −5.9 (0.3) | −1.9 (0.2) |
| Gaussian | 500 | −0.6 (0.1) | −0.5 (0.1) | −0.2 (0.1) |
| t10 | 20 | −34.9 (0.7) | −28.2 (0.6) | −6.9 (0.4) |
| t10 | 50 | −8.8 (0.4) | −7.6 (0.4) | −2.8 (0.2) |
| t10 | 500 | −0.7 (0.1) | −0.6 (0.1) | −0.4 (0.1) |

The arm removes most of the small-`n` inflation on the Wishart SB statistic:
at `n = 20` the mean statistic-to-df ratio falls from 1.50 to 1.03
(Gaussian) and from 1.54 to 1.06 (t10). At `n = 500` all corrected arms
are within about 1.4-1.6 MCSE of the nominal rate. Two deviations remain: at
`n = 20` the rate is still above 5% (6.7% and 7.2%, about 4-5 MCSE), and at
`n = 50` it is slightly above 5% for Gaussian (6.0%, about 2.8 MCSE) and
slightly below for t10 (4.2%, about 2.9 MCSE). The Wishart refit's
availability is within one cluster per cell of the archived `usable` cohort, and
the most common ineligibility reason is the same structural admissibility
requirement.

## Yuan 2015 comparison (same pilot draws)

A later pilot (`data-local/sim-res-mlm-yuan-pilot-y15/`, same seed and design)
adds the Yuan 2015 arm on identical Wishart MLM fits. The Yuan 2017, SB_wishart,
and archived normal-likelihood rates reproduce the previous pilot exactly.
Yuan 2015 is the package's heuristic scaled extension. Its rates use its own
cohort, `usable & Yuan2015_available`; in the saved pilot this differs from the
archived `usable` cohort by at most one cluster per cell (t10, n = 20: 4,321 vs
4,322). Its finite values also appear for some inadmissible fits, but those are
excluded from `usable` and do not affect these rates. The head-to-head contrasts
with Yuan 2017 use the common cohort, `usable & Yuan2015_available &
usable_yuan2017`.

| Distribution | n | SB_wishart | Yuan2015 | Yuan2017 | Swain | Yuan 2005 |
|---|---:|---:|---:|---:|---:|---:|
| Gaussian | 20 | 38.7% | 12.9% | 6.7% | 13.5% | 9.7% |
| Gaussian | 50 | 13.2% | 8.1% | 6.0% | 7.9% | 6.9% |
| Gaussian | 500 | 5.2% | 4.8% | 4.6% | 4.8% | 4.7% |
| t10 | 20 | 42.1% | 13.5% | 7.2% | 14.1% | 10.2% |
| t10 | 50 | 13.0% | 7.1% | 4.2% | 7.0% | 6.1% |
| t10 | 500 | 5.2% | 5.0% | 4.5% | 4.9% | 4.9% |

Paired Yuan2015-minus-comparator differences (percentage points, paired
MCSE), on the common cohort:

| Distribution | n | vs SB_wishart | vs Yuan2017 | vs Swain |
|---|---|---:|---:|---:|
| Gaussian | 20 | −25.8 (0.6) | +6.2 (0.3) | −0.5 (0.1) |
| Gaussian | 50 | −5.2 (0.3) | +2.1 (0.2) | +0.2 (0.1) |
| Gaussian | 500 | −0.4 (0.1) | +0.2 (0.1) | +0.0 (0.0) |
| t10 | 20 | −28.6 (0.7) | +6.3 (0.4) | −0.6 (0.1) |
| t10 | 50 | −5.9 (0.4) | +2.9 (0.2) | +0.1 (0.0) |
| t10 | 500 | −0.3 (0.1) | +0.4 (0.1) | 0.0 (0.0) |

On this pilot, Yuan 2015 removes most of the SB_wishart inflation but much less
than Yuan 2017. At n = 20 its rejection rate is about 0.6 percentage points
below Swain and about 3 points above Yuan 2005. It rejects 6.2 to 6.3 points
more often than Yuan 2017. At n = 50 and n = 500 it
is close to Swain. Yuan 2015's n = 50 t10 rate (7.1%) is above nominal. Yuan 2017 is closer to 5%
at n = 20 and n = 50 in both distributions; at n = 500 the two are within about
0.5 points of each other and Yuan 2015 is slightly closer for Gaussian data. These are pilot estimates on
the usable cohort. Yuan 2015 is the package's heuristic extension, so none of
these rates establish a validated scaled-statistic correction.

## Pilot results (100 replications per cell)

At J = 50 every replication had a computable primary pool. Percentages below
are conditional on the available cohort, not on all 50 clusters passing.

| Distribution | n | Full usable prefixes | SB | SB+Swain | SB+Yuan 2005 | MLMVS |
|---|---:|---:|---:|---:|---:|---:|
| Gaussian | 20 | 2/100 | 100% | 93% | 65% | 100% |
| Gaussian | 50 | 100/100 | 87% | 35% | 21% | 77% |
| Gaussian | 500 | 100/100 | 7% | 4% | 4% | 6% |
| t10 | 20 | 0/100 | 100% | 99% | 83% | 100% |
| t10 | 50 | 94/100 | 96% | 43% | 29% | 77% |
| t10 | 500 | 100/100 | 8% | 6% | 5% | 5% |

At n = 20, the usable local counts were 4,572/5,000 (Gaussian) and 4,322/5,000
(t10). Local SB, SB+Swain, and SB+Yuan 2005 rates were 32.5%, 13.5%, and 9.7%
(Gaussian) and 35.4%, 14.1%, and 10.2% (t10). Yuan 2005 reduced the J = 50 rate
relative to Swain by 28 percentage points (paired MCSE 4.5 points) and 16
points (paired MCSE 3.7 points), respectively, but remained far above the
5% nominal level. The J = 50 standardized Yuan 2005 statistics still had means
of 2.06 and 2.72 against reference means of zero. The full-prefix conditional
estimand is not usefully estimated in either n = 20 pilot cell.

## Production results (2,500 independent replications per cell)

The pilot and production manifests record the package sources at `23d8b79`
and the runner in this directory. Use those matching sources to resume a
saved run; the runs predate the public Yuan 2005 selector.

All 150 batches completed (750,000 attempted local fits). Every J = 10 and
J = 50 replication had a computable primary pool. The table reports the
available-cohort J = 50 rejection rates. The last column is the paired
Yuan 2005-minus-Swain difference and its MCSE, both in percentage points.

| Distribution | n | Full usable prefixes | SB | SB+Swain | SB+Yuan 2005 | MLMVS | Paired difference (MCSE) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Gaussian | 20 | 29/2500 | 100.00% | 93.76% | 65.28% | 100.00% | −28.48 (0.90) |
| Gaussian | 50 | 2464/2500 | 86.72% | 32.80% | 19.52% | 74.68% | −13.28 (0.68) |
| Gaussian | 500 | 2500/2500 | 8.24% | 6.04% | 5.32% | 7.16% | −0.72 (0.17) |
| t10 | 20 | 0/2500 | 100.00% | 98.76% | 84.08% | 100.00% | −14.68 (0.71) |
| t10 | 50 | 2348/2500 | 95.16% | 48.80% | 31.28% | 75.12% | −17.52 (0.76) |
| t10 | 500 | 2500/2500 | 7.92% | 5.84% | 5.40% | 5.08% | −0.44 (0.13) |

The production results confirm the pilot pattern. At n = 20, local
SB/Swain/Yuan 2005 rates were 32.91%/13.88%/10.00% (Gaussian; 113,969 usable
clusters) and 36.20%/14.88%/10.61% (t10; 108,090 usable clusters). At J = 10,
Yuan 2005 already rejected 24.52% (Gaussian) and 31.44% (t10). Pooling magnified
what looked like a smaller residual error locally: at J = 50 the mean Yuan 2005
statistic-to-df ratios were 1.102 and 1.137, and the standardized 95th
percentiles were 3.97 and 4.55, versus about 1.67 for the matched references.
At n = 500, J = 50 Yuan 2005 rates were within one MCSE of 5% in both cells.
Uncorrected global MLMVS did not fix the small-n inflation.

The n = 20 J = 50 results should not be interpreted as full-cohort test
performance: median usable counts were 46 and 43, and only 29 Gaussian
replications qualified for the full-prefix analysis (Yuan 2005 rejected 19/29;
MCSE 8.83 percentage points). No t10 replication qualified. No usable SB
cluster lacked validated MLMVS components in this run.
