# Complete-data information-matrix sensitivity study

## Question and design

Does the small-sample behavior of numeric-score robust ML change when the
information matrix is varied **within the same test formula**? How does local
calibration differ from pooled cluster inference?

`sim_res_ordinal_information.R` generates independent groups of four exchangeable
items with standardized latent-response loadings .7, unit factor variance, and
residual variance .51. There are no random group intercepts or item shifts.
The continuous responses and their five-category versions are analyzed together.
Category probabilities are `.2,.2,.2,.2,.2` (symmetric) or
`.6,.2,.1,.07,.03` (skewed), using population-normal-quantile thresholds.
Exchangeability guarantees a compound-symmetric within-group score covariance,
which belongs to the fitted one-factor covariance model. Means are unrestricted.
This is an observed-score covariance-null calibration study, not a test of
cross-group loading invariance or a replication of Rhemtulla et al. (2012).

Four generating conditions cross local sizes 50/500 and the two shapes.
Each replication generates 50 groups; prefixes of **the same dataset** supply
J=1/10/50 analyses. The continuous and ordinal datasets are paired. Prefixes
are not independent Monte Carlo replications. Continuous samples under the two
shape labels are separate normal-control realizations; the shape label affects
only the thresholds used to obtain their ordinal counterparts.

Six explicit information settings cross expected, observed Hessian, or observed
H1 information with structured/unstructured H1 moments. The regular
`standard`, `satorra.bentler`, `yuan.bentler`, `yuan.bentler.mplus`,
`scaled.shifted`, and `mean.var.adjusted` tests are evaluated. For Yuan–Bentler,
`omega.information` follows the selected information type and its H1 information
is explicitly unstructured. These are inference settings on ordinary ML fits;
an expected-information Yuan–Bentler Mplus test is not labeled default MLR.

An ordinary ML fit is optimized once per group/response. Copies have their
test/inverse-information caches cleared and are retested through `lavTest()`.
All six settings and all tests were checked against independently fitted
`cfa()` objects; MLM/MLR/MLMV/MLMVS shortcut statistics were also checked.
No information fallback or redraw is used. Warnings, errors, convergence,
post-check admissibility, scaling factors, shifts and trace estimates are saved
per group. Nonfinite/nonpositive scaling factors are invalid.

## Pooling and Swain

The primary algorithm under evaluation is the package's configural aggregation:

\[
D=\sum_j d_j,\qquad \bar c=\frac{\sum_j c_jd_j}{D},\qquad
T_{\mathrm{package}}=\frac{\sum_j c_jS_j}{\bar c}.
\]

Conventional ML sums its statistics. A diagnostic comparator sums adjusted
statistics directly against a chi-square with summed reference df. Neither
aggregation establishes exact finite-sample calibration. In particular,
package aggregation of shifted/Satterthwaite statistics is an algorithm
diagnostic, **not a validated joint mean-and-variance-adjusted test**.

Swain is applied locally to conventional ML and the three mean-scaled tests,
using local size, four observed variables, and the ordinary covariance-model
df of two. It is excluded for shifted/Satterthwaite tests. Its robust/ordinal
combinations are empirical extensions. The same already-fitted statistics feed
raw and Swain calculations; there is no second fit or substitution of raw
statistics when corrected statistics are missing.

Available-statistic and admissible-only policies are separate. Each has
available-replication and full-cluster scopes. Failures are excluded from the
appropriate denominator, not counted as nonrejections. Available-policy
comparisons can involve different contributing groups. Information contrasts
therefore also require exactly matched group IDs within replication.

## Run and provenance

Executed with R 4.6.2, lavaan 0.7.3, seed 20261118, 100 replications per
condition (400 generated datasets, 40,000 group/response ML fits):

```sh
INFO_REPS=100 INFO_CORES=8 INFO_OUTPUT=data-local/ordinal-information-100 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript data-raw/sim_res_ordinal_information.R
```

Elapsed wall time was about 13.7 minutes. Local records for all inference
settings are retained in 400 atomic replication checkpoints. `manifest.rds`
records the model, settings, versions, and script/package source hashes.
Cell streams and replication substreams use L'Ecuyer-CMRG; changing worker
count does not change draws. Rerunning validates and reuses checkpoints.
The caller's RNG kind/seed are restored. A changed manifest requires a new
output directory. Original production/pilot archives and bundled data are
not modified by this study.

Outputs in `data-local/ordinal-information-100/`:

- `cell-XX-rep-XXXX.rds`: RNG state, per-group records and pooled results.
- `results.rds`: generation provenance, pooled replication results, marginal
  summaries and paired information-matrix contrasts.
- `summary.csv`, `contrasts.csv`: convenient long-format tables.

## Results: local tests

The following are equal-replication averages of valid local rejection
fractions at alpha .05, using all 50 planned groups and the available policy.
They condition on test availability, and are not pooled omnibus rejection
rates. Up to 5,000 local fits contribute per condition/method.

| Test / information | n=50 symmetric | n=50 skewed | n=500 symmetric | n=500 skewed |
|---|---:|---:|---:|---:|
| Conventional ML | .0642 | .1371 | .0678 | .1342 |
| Yuan–Bentler Mplus, observed Hessian/structured (MLR-style) | .0974 | .1621 | .0574 | .0606 |
| Yuan–Bentler Mplus, expected/structured | .0588 | .1015 | .0518 | .0532 |
| Satorra–Bentler, expected/structured (MLM-style) | .0578 | .0665 | .0526 | .0492 |
| Scaled/shifted, expected/structured (MLMV-style) | .0514 | .0552 | .0516 | .0464 |
| Satterthwaite, expected/structured (MLMVS-style) | .0508 | .0552 | .0516 | .0464 |

Local rejection MCSEs are calculated from replication-level fractions, so they
respect the dataset as the Monte Carlo unit. At n=50, the MLR-style MCSEs are
.0046 (symmetric) and .0056 (skewed).

On **matched valid local groups**, expected versus Hessian information for
the Mplus test changes rejection as follows:

- Symmetric: .0558 versus .0974; expected-minus-Hessian difference -.0416,
  MCSE .0031, 4,982 matched groups.
- Skewed: .0880 versus .1620; difference -.0739, MCSE .0038, 4,833 matched
  groups. These matched-cohort rates differ from the marginal table above.

Thus information choice explains an appreciable part of the small-sample
difference, but expected information alone does not fully calibrate the
Mplus-variant test on skewed ordinal scores. At n=500 the robust local
differences are much smaller. Conventional ML remains inflated with skewed
scores, which a vanishing small-sample multiplier cannot repair.

## Results: current package pooling

All entries below use J=50, the available-statistic policy and available
replications (100 usable replications per row). Different tests can retain
different groups. These are exploratory rates with substantial Monte Carlo
uncertainty, not precision estimates of size.

| Method | n=50 symmetric | n=50 skewed | n=500 symmetric | n=500 skewed |
|---|---:|---:|---:|---:|
| Conventional ML | .20 | .87 | .13 | .87 |
| Yuan–Bentler Mplus, observed Hessian/structured | .19 | .58 | .06 | .09 |
| Yuan–Bentler Mplus, expected/structured | .12 | .37 | .05 | .08 |
| Satorra–Bentler, expected/structured | .12 | .23 | .05 | .08 |
| Satorra–Bentler, expected/structured + Swain | .07 | .12 | .05 | .05 |

At n=50, the MLR-style pooled rates have 95% Wilson intervals of
[.125,.278] (symmetric, .19) and [.482,.672] (skewed, .58). The corresponding
expected-information intervals are [.070,.198] and [.282,.468]. The
Satorra–Bentler + Swain intervals are [.034,.137] and [.070,.198].
At a reported rate of .05, 100 replications give a Wilson interval of about
[.022,.112]; this pilot cannot establish fine distinctions near nominal size.

Other Swain comparisons at n=50:

| Test / information | Symmetric raw / Swain | Skewed raw / Swain |
|---|---:|---:|
| Conventional ML | .20 / .13 | .87 / .82 |
| Yuan–Bentler Mplus, Hessian/structured | .19 / .14 | .58 / .48 |
| Yuan–Bentler Mplus, expected/structured | .12 / .07 | .37 / .25 |

Unstructured information is not uniformly preferable. The observed
Hessian/unstructured Mplus arm retains only 40.48 groups on average in the
skewed n=50 condition, versus 48.34 with Hessian/structured and 49.66 with
expected/structured. Its apparently lower omnibus rate is not evidence of
better unconditional calibration.

## Availability and interpretation

In the skewed n=50 ordinal condition, 33 of 5,000 base fits did not converge;
215 failed the convergence/post-check admissibility criterion. For the
Mplus test, 34 expected-information results versus 166 Hessian-information
results were invalid (these counts include the nonconverged fits). The
Hessian-based arm consequently has only 18 full-cluster replications, versus
70 for expected information. Conditional full-cluster rejection rates should
not be compared as if they were based on the same replication sample.

Among the 26 replications with **identical available cohorts** for the Mplus
information contrast, expected/Hessian pooled rejection is .2308/.5769;
paired difference -.3462, paired MCSE .0951. For symmetric scores, 83
replications match and the rates are .0964/.1807; paired difference -.0843,
MCSE .0307. These comparisons are conditional on matching/usability.

Local mean/variance adjustment does not automatically yield calibrated pooling:
the expected-information shifted/Satterthwaite local rates are near .05, but
their current-package pooled diagnostic rates at n=50 are .11 for symmetric
scores and .17/.18 for skewed scores. Summing local adjusted statistics gives
different rates, and is also only an approximate comparator. A principled
global adjustment would need its own derivation/validation.

The initial 20-replication pilot understated some pooled rejection rates. This
larger controlled pilot supports **testing information settings explicitly**,
retaining Swain as a qualified sensitivity arm, and treating pooled calibration
as a separate problem. It does not support a universal switch to expected
information, and says nothing about FIML under MAR because the data are complete.

## Verification

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript data-raw/test-sim-res-ordinal-information.R
```

208 assertions passed: fresh-fit equivalence, estimator-shortcut equivalence,
manual/package pooling and Swain equivalence, unavailable-cohort handling,
RNG restoration/substream stability, Wilson boundaries, checkpoint round-trip,
and corruption rejection. A four-dataset smoke archive was also resumed with
the fitting function replaced by an error, confirming that restart performed
no refits. No public package API is changed.
