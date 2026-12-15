# One-factor Gaussian robust-test companion archive

This null simulation extends `sim_res` and `sim_res_mlr` without changing
their generators or bundled data. It is not an extension of the two-factor
Gaussian/t10 experiment in `sim_res_mlm_yuan.R`. This study estimates empirical
size under Gaussian sampling, not robustness to nonnormality.

For a separate Yuan 2015 comparison against `sim_res`, see the
[configural Wishart replay](sim-res-yuan2015-replay.md).

## Design

- Reproduce the original draw order and one-factor, four-indicator,
  two-level DGP. All loadings are 1, the within-factor variance is 1, the
  between-factor variance is .25, item residual variances are .50, and the
  item-specific cluster intercept variances are .10. Both within-cluster
  covariance nulls hold; scalar invariance does not.
- Cross J = 10 or 50, base n = 20, 50, or 500, and balanced or unbalanced
  sizes. In the unbalanced cells, half the clusters have n/5 observations
  and half have 9n/5. J = 10 and J = 50 are separate data sets, not prefixes.
  The unbalanced base-n = 20 cells exclude all n = 4 clusters before
  optimization: `cluster_fit()` requires more observations than indicators.
- Each cell and replication uses the original seed mapping:
  `12345 + replication + 2500 * (design_row - 1)`. The pilot is the first
  100 replications in each production cell. Do not combine the two runs or
  treat them as independent. The bundled archives contain summaries, not
  replicate records. The original simulation scripts are used for draw
  checks; fixed-seed analysis checks exercise their fitting/pooling paths
  with the current package. These checks do not claim bitwise replay on the
  historical source and dependencies. The original ML mean RMSEA archive
  was migrated algebraically; the original MLR production source identity
  and the reason for one incomplete task were not retained.

## Estimands

All fits use complete continuous observations, no sampling weights, lavaan
mimic, listwise handling, and either normal or Wishart likelihood.
Configural fits estimate all within-cluster model parameters separately.
The metric arm fixes each cluster's loading ratios to its replication's
multilevel reference estimate. It is an absolute-fit test with estimated
reference parameters, not a nested difference test or a distributed MD test.

| Label | Local lavaan test | Pooled analysis |
|---|---|---|
| ML | Standard, expected information | Legacy, both constraints |
| MLR | Yuan–Bentler Mplus, observed/Hessian information | Legacy scaled, both constraints; expected-information retries retained only for the legacy-eligibility analysis |
| MLM | Satorra–Bentler, expected/structured information | Legacy scaled, both constraints |
| MLMV | Scaled and shifted, expected/structured information | Uncorrected sum of local tests and reported dfs, configural only; exploratory |
| MLMVS | Mean/variance adjusted, expected/structured information, unrounded fractional df | Uncorrected global Satterthwaite, configural only; also the distinct exploratory sum of local tests and dfs |

The MLR helper uses the same two-level reference options as `sim_res_mlr`.
The other tests use the original ordinary ML multilevel reference. The robust
family tests run on **single-level** cluster fits; the expected-information
ML optimization is reused for the MLM-family tests after validation against
fresh fits. Local covariance-model df is 2 configural and 5 with loadings
fixed. The legacy metric pooling reference subtracts the three loadings
estimated once in the reference model *after* computing the pooled scaling
factor. The resulting tail areas are nominal.

ML, MLR, and MLM use uncorrected (`base`), Swain, and Yuan 2005 small-sample arms.
Factors are computed per cluster using the selected family's df and n
(normal) or n−1 (Wishart). Legacy scaled pools leave the local scales
unchanged when applying a factor to the statistic. Both robust-plus-factor
arms are heuristic, and the Yuan 2005 factor is not the Yuan–Bentler test. With one
factor, Bartlett and Yuan 2005 coincide exactly and are not separate arms.

The MLMV and MLMVS Swain/Yuan 2005 results are **local sensitivity diagnostics**,
including for metric fixed-reference fits. The factor multiplies the whole
reported statistic, including the MLMV shift; each statistic retains its own
reported reference df, fractional and unrounded for MLMVS. This mirrors the
package's local convention, not a new mean/variance correction. No corrected
MLMV/MLMVS pool or constrained robust MLMV/MLMVS pool is computed. For global
MLMVS, the implementation sums the raw discrepancies and the validated first
and second trace moments, then uses the global Satterthwaite scale and df.
This preserves the raw discrepancy and is not a sum of the local adjusted
statistics. Global effective df, the sum of local effective dfs, and the
summed structural dfs are recorded separately. The reference is approximate.

## Cohorts and uncertainty

- `admissible_paired` is the primary cohort. Contributors have a valid test,
  a structurally admissible fit, and the requested information setting.
  Legacy-method comparisons require all three treatments on the same
  cluster IDs; MLMV/MLMVS base pools use their own eligible clusters.
- `common_methods` intersects the eligible cluster IDs across estimators
  within each likelihood and constraint. Cross-estimator rate differences
  on different native cohorts are not paired comparisons.
- `legacy_paired` ignores structural admissibility and allows the archived
  MLR expected-information retry. This is the comparison with the bundled
  legacy archives, not the primary estimate.
- `available` conditions on a computable pool; `full_size_eligible`
  also requires every structurally size-eligible cluster, while
  `full_requested` requires every cluster originally requested. For the
  unbalanced base-n = 20 cells, `full_requested` has no denominator.
  A missing pool is never a non-rejection. These are conditional estimands.
  Local summaries include all eligible slots, with the replication as
  the independent unit for Monte Carlo errors.
- `fit_returned` counts fits retained by the package after convergence and
  basic test checks; it is not a raw optimizer convergence count if a
  rejected fit was discarded. Finite valid statistics are checked again
  from the named test records, including the scale/shift and moment identities.

## Run and inspect

Run from the package root with `pkgload` and the package dependencies:

```sh
Rscript --vanilla data-raw/sim_res_robust_gaussian.R smoke
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RG_CORES=48 \
  Rscript --vanilla data-raw/sim_res_robust_gaussian.R pilot
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RG_CORES=48 \
  Rscript --vanilla data-raw/sim_res_robust_gaussian.R production
```

The `tiny` mode does two replications per cell and exercises the same output
path. Defaults are `data-local/sim-res-robust-gaussian-{tiny,pilot,production}/`
or use `RG_OUT`. Atomic per-cell batches of 50 replications are skipped on a
matching resume. A manifest fixes code and input hashes, RNG, and runtime
identity. If interrupted, only remove `.lock` after confirming its recorded
PID has stopped. Worker count does not enter the RNG mapping.

- `replay.csv`: fixed-seed raw/Swain archive-path and Yuan 2005 package-path checks.
- `availability.csv`, `errors.csv`, and `timings.csv`: eligibility and failure
  diagnostics and batch timings. `errors.csv` records reference and fitting
  errors; batch records retain per-cluster diagnostics and warnings.
- `rates.csv` and `paired.csv`: available/full denominators, rejection rates
  at .05 with replication-level MCSE, and within-replication correction
  contrasts with discordance counts. The rates include standardized tails
  and their matching chi-square reference-mixture quantiles.
- `local_rates.csv`: pooled-across-slots local rejection rates, with
  replication-level MCSEs, including the labelled-by-estimator MLMV/MLMVS
  sensitivity results. Read metric MLMV/MLMVS entries only as diagnostics.
- `summary.rds` contains the tables. Batch files contain unaggregated local
  records, pool contributions and replicate-level status for reanalysis.

Production requires smoke parity, pilot completion in all 12 cells, no
unexplained systematic failure, and a feasible timing/storage projection.
Small-cell deviations from .05 are scientific results, not failures of the
pipeline. The pilot is too small to establish precise calibration.

To audit a completed run without fitting new models, use a checkout whose
sources match the run's manifest. Both reported runs used the package sources
at `23d8b79` and the companion runner in this directory. The audit verifies
the generation hashes, so it rejects a later package checkout even though it
does not fit models. For the existing production run, from the package root:

```sh
repo="$PWD"
audit_dir=$(mktemp -d)
git archive 23d8b79 | tar -x -C "$audit_dir"
cp data-raw/sim_res_robust_gaussian.R data-raw/check_sim_res_robust_gaussian.R \
  "$audit_dir/data-raw/"
cd "$audit_dir"
Rscript --vanilla data-raw/check_sim_res_robust_gaussian.R \
  "$repo/data-local/sim-res-robust-gaussian-production"
```

## Pilot results

All 12 cells completed (100 replications per cell). Valid statistic
fractions ranged from 99.1% to 100% among size-eligible slots. There were no
reference/arm errors or retest errors. There were 261 MLR fallback slots
across likelihood and constraint arms. Legacy ML/MLR base and Swain
rejection rates differed from the bundled rates by 2.4 percentage points
on average in absolute terms. This is a small nested replay sample, not
re-estimation of the archive. The pilot took about 12 minutes of batch time
with 48 workers, projecting about 5 hours and 0.66 GiB of compressed batches
for production.

At J = 50 and balanced n = 20, the primary MLM pool was computable in all
100 replications. The following percentages condition on **available
admissible clusters**.

| Likelihood | Constraint | MLM | MLM+Swain | MLM+Yuan 2005 | Yuan 2005 minus Swain (paired MCSE) |
|---|---|---:|---:|---:|---:|
| Normal | Configural | 48% | 17% | 7% | −10 (3.0) pp |
| Wishart | Configural | 60% | 30% | 17% | −13 (3.4) pp |
| Normal | Metric | 81% | 33% | 20% | −13 (3.4) pp |
| Wishart | Metric | 91% | 62% | 29% | −33 (4.7) pp |

Only 11/100 replications had all 50 admissible configural MLM fits, versus
91/100 for metric. The local normal/configural rates on 4,803 usable slots
were 9.9%, 7.7%, and 6.8%; the larger pooled gap shows how residual
miscalibration can accumulate across clusters. Under normal/configural n =
20, the uncorrected MLMV local sum, MLMVS local sum, and global MLMVS pools
rejected in 53%, 49%, and 45% of replications, respectively. The separate
local-only Swain/Yuan 2005 sensitivities at that setting were 6.2%/5.4% for
MLMV and 6.2%/5.5% for MLMVS. These local numbers are not evidence for
corrected mean/variance-adjusted pools. Full tables and the audit are in
`data-local/sim-res-robust-gaussian-pilot/`.

## Production results

All 600 batches completed in 5.12 hours of batch time. This is 30,000
replications and 900,000 planned cluster slots before crossing likelihoods and
constraints. The audit confirmed 99.24%–100% valid statistic availability
among size-eligible slots across arms and cells, no retest errors, and 5,818
MLR fallback slots across likelihood and constraint arms. One replication
(cell 9, replication 2433, seed 34778) failed in both multilevel references
with a lavaan EM error. This is the same incomplete task recorded by the
historical MLR archive. The current run captures the error; the historical
run did not, so the historical cause cannot be established independently.
None of the affected arms contributed a p-value. Legacy ML/MLR base and
Swain rates differed from the bundled rates by 0.04 percentage points on
average in absolute terms, with a maximum difference of 2.16 points.

At J = 50 and balanced n = 20, all 2,500 replications had a computable
available-cohort MLM pool:

| Likelihood | Constraint | MLM | MLM+Swain | MLM+Yuan 2005 | Yuan 2005 minus Swain (paired MCSE) |
|---|---|---:|---:|---:|---:|
| Normal | Configural | 40.40% | 16.76% | 9.84% | −6.92 (0.51) pp |
| Wishart | Configural | 54.40% | 25.56% | 16.76% | −8.80 (0.57) pp |
| Normal | Metric | 77.52% | 37.12% | 18.40% | −18.72 (0.78) pp |
| Wishart | Metric | 90.92% | 57.16% | 32.44% | −24.72 (0.86) pp |

Only 329/2,500 configural replications had all 50 admissible fits, versus
2,238/2,500 for metric. The local normal/configural MLM rates on 119,996 slots
were 9.87%, 7.71%, and 6.92%. Even after the Yuan 2005 correction, the mean pooled
statistic was 1.048 times its reference df in that cell, enough to leave
rejection near double the 5% target. At balanced n = 50, normal/configural
pooled rates were 13.92%, 7.60%, and 6.00%; at n = 500 they were 6.20%, 5.84%,
and 5.64%. The unbalanced n = 20 cell is not the same small-cluster comparison:
the n = 4 half was excluded, so its normal/configural pool reflects the
remaining n = 36 clusters and rejected 15.84%, 9.36%, and 7.00%.

At balanced n = 20 and J = 50, uncorrected normal/configural MLMV local-sum,
MLMVS local-sum, and MLMVS global tests rejected 49.28%, 45.32%, and 32.64% on
their native admissible cohorts. On the common-estimator cohort the rates
were 45.36%, 41.88%, and 29.28%, respectively. Moment matching did not
restore calibration. Local-only Swain/Yuan 2005 sensitivities were 6.34%/5.67%
for MLMV and 6.33%/5.69% for MLMVS; there is no corresponding corrected
pool in this study.

Production tables, batches, and `audit.txt` are in
`data-local/sim-res-robust-gaussian-production/`.
