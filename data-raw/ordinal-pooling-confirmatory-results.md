# Confirmatory ordinal-score pooling runs: equal vs unequal cluster sizes

## Design and provenance

Two independent batches were completed, each with 2,000 replications in each
of four generating cells (8,000 datasets per arm), paired continuous-control
and five-category numeric ordinal-score responses, and nested J = 1/10/50
prefixes. The equal-size batch used seed `310515` and is archived at
`data-local/ordinal-pooling-extension-v2-confirmatory/`. The corrected
unequal-size batch used seed `310517` and is archived at
`data-local/ordinal-pooling-extension-unequal-v3-confirmatory/`. Both manifests
record R/lavaan versions, RNG streams, fit settings, and source MD5s; every
replication has an atomic checkpoint. The unequal v3 manifest records runner
MD5 `e8c4f2e2b2ab7190dcd6852b0cac55b7`, whose exact script source is recoverable
from commit `3d87e84`; the equal v2 manifest records
`c3d643d2902d83c37db200eb1d25d254`, whose exact script snapshot was not
recovered. The corrected current runner MD5 is
`c024b0fdbfa065723cab87d12eedbbff`. The correction makes legacy pooling use
the selected test's effective df and reconstructs the pooled numerator from
the selected local statistics, matching `pool_cluster_chisq()`. A read-only
check of all 8,000 checkpoints per arm found that every available local record
for the legacy ML/SB/YB tests has effective df equal to structural df; the
largest absolute `T * scaling - raw_T` discrepancy was `1.16e-11`. Thus the
corrected scale weights and reference dfs agree with the saved runs. A
conservative floating-point bound on the numerator reconstruction leaves all
saved legacy pooled p-values on the same side of .05 (minimum remaining margin
`7.0e-08` in the equal arm and `1.4e-06` in the unequal arm); the reported
rejection rates are unchanged. The equal-size data path matches the audited
parent generator exactly. No source archive was changed.

Unequal sizes were drawn independently per replication from
`n_j * {0.5, 1, 1.5}` with equal probabilities. Thus the expected cluster size
and expected total N remain those of the corresponding equal-size cell; the
size distribution is centered on nominal n_j. Example checkpoints contain
only sizes 25/50/75 for nominal n_j=50 and 250/500/750 for nominal n_j=500.
Observed means across the ordinal J=50 study were 49.89, 50.08, 501.37, and
500.67, respectively; these summarize all generated cluster sizes, including
clusters later unavailable in a cohort. Smoke checks confirmed the unchanged equal-size
generator matches the archived generator exactly, and the unequal-size
checkpoints preserve each drawn cluster n and total N.

These are ML fits with separately selected test formulas (ML, SB, YB,
YB-Mplus, and experimental/global MLMVS). The primary table uses the runner's
`canonical_shortcut_like` comparison: `expected_structured` for ML/SB/MLMVS
and `hessian_structured` for YB variants. Swain is off. The global MLMVS test
uses raw-statistic sums and direct trace moments; it remains an approximate,
experimental method.

## Primary result: ordinal J=50, matched available cohorts

The matched cohort is the common cluster-ID intersection across all candidate
methods and both response types within each replication. There were 2,000
usable dataset-level omnibus results for every displayed row. Intervals are
Wilson 95% CIs. The arm difference is `unequal - equal`; the difference MCSE
uses the independent-stream standard error, not a paired contrast.

| Cell | Method | Equal rate (95% CI) | Unequal rate (95% CI) | Difference | Difference MCSE |
|---|---|---:|---:|---:|---:|
| n=50 symmetric | ML | .093 (.081, .107) | .046 (.037, .056) | -.048 | .008 |
| n=50 symmetric | SB | .030 (.023, .038) | .017 (.012, .023) | -.014 | .005 |
| n=50 symmetric | YB | .260 (.241, .280) | .227 (.209, .246) | -.033 | .014 |
| n=50 symmetric | YB-Mplus | .116 (.103, .131) | .065 (.055, .076) | -.052 | .009 |
| n=50 symmetric | Global MLMVS | .022 (.016, .029) | .013 (.008, .018) | -.010 | .004 |
| n=500 symmetric | ML | .152 (.137, .168) | .178 (.162, .195) | .026 | .012 |
| n=500 symmetric | SB | .047 (.039, .057) | .060 (.050, .071) | .013 | .007 |
| n=500 symmetric | YB | .058 (.049, .069) | .076 (.065, .088) | .018 | .008 |
| n=500 symmetric | YB-Mplus | .057 (.048, .068) | .073 (.062, .085) | .016 | .008 |
| n=500 symmetric | Global MLMVS | .047 (.039, .057) | .057 (.048, .068) | .010 | .007 |
| n=50 skewed | ML | .386 (.365, .408) | .296 (.276, .316) | -.090 | .015 |
| n=50 skewed | SB | .002 (.001, .005) | .002 (.001, .004) | -.001 | .001 |
| n=50 skewed | YB | .374 (.353, .395) | .303 (.283, .323) | -.071 | .015 |
| n=50 skewed | YB-Mplus | .118 (.104, .132) | .086 (.074, .099) | -.032 | .010 |
| n=50 skewed | Global MLMVS | .001 (.000, .004) | .002 (.001, .004) | .001 | .001 |
| n=500 skewed | ML | .866 (.850, .880) | .885 (.870, .898) | .019 | .010 |
| n=500 skewed | SB | .050 (.041, .060) | .050 (.041, .060) | .000 | .007 |
| n=500 skewed | YB | .076 (.065, .088) | .091 (.079, .104) | .015 | .009 |
| n=500 skewed | YB-Mplus | .074 (.063, .086) | .083 (.071, .095) | .009 | .008 |
| n=500 skewed | Global MLMVS | .047 (.038, .057) | .048 (.039, .058) | .002 | .007 |

## Interpretation

Under the canonical shortcut-like comparison, the unequal-size global MLMVS
rate differs little from equal-size pooling at n=500: .057 versus .047 for
symmetric scores and .048 versus .047 for skewed scores. Differences are small
relative to their independent-arm MCSEs. The apparent .084-versus-.047 result
from the earlier draft mixed information settings and used the superseded
unequal-size batch; it was not a valid like-for-like comparison and is excluded
here. The expected total N is preserved in the corrected arm, and the current
confirmatory results do not show a clear size-heterogeneity effect on global
MLMVS at these settings. This is not evidence of general calibration.

ML is strongly liberal for the numeric ordinal-score covariance null, and
YB-Mplus shows substantial rejection in the n=50 skewed condition under both
size regimes. SB/YB and global MLMVS are close to .05 in several n=500 cells,
but that does not validate them for other settings. The equal-size and
unequal-size arms use independent seeds, so differences are unpaired. Paired
continuous/ordinal outcomes and nested J values are also not additional
independent replications.

Availability is important for the unequal arm. At J=50, full-cohort
availability for the canonical matched cohort was 588/2,000 in symmetric n=50
versus 71/2,000 in the unequal-size arm, and 9/2,000 in skewed n=50 versus
0/2,000 unequal-size. n=500 had full availability in 2,000 equal-size versus
2,000/2,000 (symmetric) and 1,998/2,000 (skewed) unequal-size. The rejection
estimates in the table use available matched clusters (all 2,000 datasets have
at least one common contributing cluster); the output separately reports
full-cohort-conditional rates and denominators. Do not treat unavailable fits
as nonrejections. In n=50 skewed data, the matched cohort averages 45.24
clusters per equal-size dataset and 42.45 per unequal-size dataset, so those
rates describe a selected available subset rather than complete-cohort
performance. Checkpoint `size_draw`, `mean_size`, `min_size`, and `total_n`
describe the entire generated 50-cluster dataset; they are not recalculated for
the selected prefix or surviving matched cohort.

## Files and next step

The equal-size results use the expected-information family as represented by
the canonical method-specific settings; the YB tests use Hessian/structured
information and other methods use their documented canonical setting. This
comparison is deliberately called `canonical_shortcut_like`, not a single
shared information setting. A separate all-expected/structured sensitivity is
available in `pools.csv` and `summary.csv`; do not combine the two in one table.

Each results bundle contains the full method/cohort records, summaries,
contrasts, manifest, and source hashes. The output is derived entirely from the
new checkpoints; it is not a replacement for the earlier exploratory batch
whose unequal sizes were drawn on a common absolute scale rather than centered
on each nominal n_j. That earlier directory is superseded and should not be
used for the equal-vs-unequal comparison.

Although each condition has 2,000 independent replications, the observed
between-arm difference needs replication with fresh seeds before a calibration
claim. In particular, independently validate the global MLMVS result for
heterogeneous n_j while preserving expected total N, and examine sensitivity to
the size distribution and information setting. The approximate global
Satterthwaite test remains experimental.
