# Matched omnibus comparison from saved ordinal-score checkpoints

## Aim and scope

This reanalysis expands the existing 100-replication information study to
compare omnibus rejection rates across conventional ML, Satorra–Bentler (SB),
Yuan–Bentler (YB and Mplus variant), and MLMVS with global Satterthwaite
pooling. It reuses saved local records and performs **no refits**. The source
experiment uses numeric scores for five-category ordinal responses; it is not
an ordinal-likelihood/WLSMV study.

The primary comparison uses shortcut-like information settings: expected and
structured information for ML, SB, and MLMVS; observed-Hessian and structured
information for YB and YB-Mplus. The source information setting is preserved
on every row. Set `POOL_REPROCESS_ALL_SETTINGS=true` to run all six saved
information settings. Each robust test uses lavaan's ML estimator with its
named test formula; the test formula and information choice are distinct
factors, not estimator-shortcut labels.

The null is correct within-cluster one-factor covariance fit. It is not loading
invariance across clusters or an ordinal threshold-invariance hypothesis.
Primary tests use the original normal-likelihood convention and no Swain
correction, consistent with the saved simulation.

## Methods

For each local-test family the processor compares:

- ML: sum of raw chi-square statistics against summed structural df.
- SB, YB, and YB-Mplus: the existing df-weighted legacy scale pooling and a
  sum-of-local-adjusted-statistics diagnostic.
- MLMVS: legacy scale pooling, the sum-local-adjusted diagnostic, and global
  Satterthwaite using saved raw statistics and direct trace moments.

The global MLMVS calculation is the explicit experimental approximation
`C = sum(trace2) / sum(trace1)`, `nu = sum(trace1)^2 / sum(trace2)`, and
`T_global = sum(raw_T) / C`. It is not assumed to be calibrated or superior.

The processor emits method-specific available cohorts and a `matched_all`
cohort. For each replication, information condition, J prefix, and admissibility
policy, `matched_all` uses the intersection of cluster IDs across every
candidate method and both paired response types. Failed tests are unavailable,
not nonrejections. `admissible` and statistic validity are recorded as separate
cohort policies. Rejection rates include denominators and Wilson intervals;
paired contrasts report MCSEs and discordant decisions.

## Reproduction

```sh
# Fast functional smoke test on two immutable checkpoints
POOL_REPROCESS_LIMIT=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript data-raw/reprocess-ordinal-pooling-comparison.R

# Primary matched comparison over the full saved archive (default)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript data-raw/reprocess-ordinal-pooling-comparison.R

# Optional broader information-setting sensitivity
POOL_REPROCESS_ALL_SETTINGS=true OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript data-raw/reprocess-ordinal-pooling-comparison.R
```

The source archive under `data-local/ordinal-information-100/` is read-only.
Derived files are written to `data-local/ordinal-pooling-comparison-reanalysis/`
(`comparison-reanalysis.rds`, `pools.csv`, `summary.csv`, `contrasts.csv`). The
RDS records source checkpoint MD5s, processor MD5, the source manifest,
software versions, method settings, and arithmetic anchor checks. The processor
checks archived legacy pooling results for exact cohort/statistic/df/p-value
agreement and verifies the J=1 global/local identity.

## Archived-study results

The primary analysis produced 96,000 pool/cohort rows from 400 dataset
replications, with 9,582 available-case legacy-pooling checks agreeing with the
original stored results. No original checkpoints were changed. The output
contains 1,920 rejection-summary strata and paired method/response contrasts.

Illustrative **ordinal-score, J=50, matched-available-cohort** rejection rates
(100 independent datasets per cell):

| Design cell | ML raw sum | SB legacy | YB legacy | YB-Mplus legacy | Global MLMVS | MLMVS legacy |
|---|---:|---:|---:|---:|---:|---:|
| n=50, symmetric | .07 | .02 | .24 | .08 | .02 | .02 |
| n=500, symmetric | .13 | .05 | .06 | .06 | .05 | .05 |
| n=50, skewed | .44 | .00 | .41 | .12 | .00 | .00 |
| n=500, skewed | .87 | .08 | .09 | .09 | .05 | .05 |

The sum-adjusted MLMVS comparator in these four cells was respectively `.02`,
`.05`, `.00`, and `.06`. Every displayed matched row used all 100 replications;
the underlying average contributing cluster count at J=50 was about 48.8 in
the symmetric n=50 cell, 44.8 in the skewed n=50 cell, and 50 in n=500 cells.
Wilson intervals and exact matched
denominators are in `summary.csv`.

These sharply differing rates are **descriptive and uncertain** at 100
replications. In particular, the ordinary YB and sum-local-adjusted diagnostics
can be severely liberal in some skewed small-cluster cells, while some MLMVS/SB
methods are conservative. The global and legacy MLMVS rejection proportions
coincide in these selected J=50 cells, which is not evidence of general
equivalence: local scales are similar here and the intervals are wide. The
results do not identify a universally suitable robust test or establish
finite-sample calibration for global Satterthwaite.

## Interpretation and next study

The paired continuous control and ordinal-score responses, nested J prefixes,
and cluster prefixes are correlated; the independent unit for omnibus rejection
rates is the generated dataset. The original 100 replications are a pilot, not a
confirmatory study. A prespecified validation study needs thousands of fresh,
independent datasets per primary condition (about 7,300 usable replications for
a 95% half-width near .005 at rejection probability .05). Prioritize
heterogeneous cluster sizes and local scales, maintain full-cohort availability
accounting, and add power conditions only after the covariance null and
alternative are precisely specified.

Actual categorical estimators, shared-parameter invariance tests, missing-data
designs, shifted MLMV, and Swain-plus-MLMVS remain separate research extensions.
