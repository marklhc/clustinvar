# Targeted continuous-data MLM study

This null simulation asks whether multiplying the Satorra–Bentler (SB) test by
Swain's or the Yuan 2005 ordinary-ML small-sample factor improves calibration, locally
and after legacy pooling. The corrected robust arms are **heuristics**, not
theoretically justified robust corrections. This study changes neither package
behavior nor archived package data.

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
  rejection difference on the common cohort. Zero observed discordances or
  rejections can give a zero plug-in MCSE, not evidence of exact calibration.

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
the same directory skips those batches. If an interrupted process leaves
`.lock`, only remove it after confirming that the PID in `.lock/pid` is no
longer running.

- `availability.csv`: attempted, converged, admissible, valid, and
  common-cohort cluster counts, plus available and full replications by J.
- `rates.csv` and `paired.csv`: eligible denominators, rejection rates and
  paired changes, MCSEs, and discordance counts. The separate `local_rates.csv`
  and `local_paired.csv` use all cluster slots on the primary cohort.
- `rates.csv` and `local_rates.csv` also show the mean statistic-to-df ratio,
  moments and quantiles of the centered statistic divided by the reference
  SD, the corresponding exact chi-square reference-mixture quantiles, and
  probability-integral-transform quantiles (uniform under calibration).
  `scales.csv` describes the local SB scaling factors on the primary cohort.
- `summary.rds` contains the combined tables. The cell/batch RDS files retain
  cluster positions, validity and admissibility flags, warnings/errors,
  statistics and scales, trace moments, and pooled results for audit.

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
