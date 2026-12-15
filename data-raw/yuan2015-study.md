# Yuan2015 calibration study — production prototype

This is a follow-up to the
[published pilots](https://github.com/marklhc/clustinvar/releases/tag/yuan2015-pilots-v1),
not a production result or a proposal to change the package defaults. It
does not depend on the pilot directory or download anything. Both scripts
are research code excluded from the R package build.

## Fixed design and estimands

- Independent Gaussian clusters, 24 standardized continuous indicators,
  configural CFA, ordinary listwise Wishart ML with no mean structure.
  One factor has 24 indicators (252 df); six factors have four indicators
  each, pairwise factor correlations .30, and 237 df. Population loadings
  are .76, residual variances .4224, and factor variances one.
- Primary pool has 50 clusters. Sample sizes are all 50, alternating
  50/100 (odd/even), or all 75. The latter has the same total N and
  mean N as the alternating cell at J = 50, but no imbalance. Optional
  J = 1 and 10 prefixes are secondary and reuse the same fitted records.
  J = 1 equal-50 and alternating are identical; mean N is not matched
  at that prefix.
- Population scenarios are exact fit everywhere, a sparse alternative
  (slots 5 and 6 in each block of ten, 10/50 overall and 5/25 in each
  alternating-N stratum), and an alternative everywhere. At J = 1 the
  sparse scenario is the null; at J = 10 two slots are perturbed.
  The alternative adds one omitted positive residual covariance between
  indicators 1 and 2. Tune separately by factor design to minimized
  population Wishart ML discrepancy F₀ = .06. The runner checks
  positive definiteness, admissible convergence, full derivative rank,
  expected df, the null F₀ near zero, and the alternative F₀ within
  1e-8. See `population.csv` for the perturbation and checks. This
  matches global discrepancy, not local residual correlation. The
  diagnostic `F0_offset` sums (N−1) times F₀ over retained perturbed
  slots; it is not used to assign noncentral reference distributions.
- Compare raw, Swain, Herzog–Boomsma Yuan 2005, and Yuan2015 from **one** local
  lavaan fit. All use unadjusted upper reference tails and reject at
  p < .05. Use the same independent normal draws for the paired truths
  and sizes within a model/replicate/slot, truncating rows for lower N;
  slots are independent. Independent L'Ecuyer-CMRG streams are assigned
  to model-by-replicate task IDs before scheduling and are distinct from
  the pilots; production and smoke have distinct seed IDs. Replicates
  are not independent across paired sizes, scenarios, or prefixes.
- **Primary:** exact-fit rejection at nominal .05 among matched full
  J = 50 pools, separately for each factor-by-N design. All four
  methods use the same slots and the same replicate experiments. Sum
  local statistics and df, then evaluate the chi-square reference.
  Report the signed deviation from .05 and paired contrasts in rejection;
  a smaller rejection rate alone does not establish better calibration.
  This estimand is conditional on full availability: always report its
  fraction of **all attempted** experiments alongside. No replacing,
  rerunning, or filling in unavailable fits for inference.
- **Secondary:** matched partial, native full, native partial, and
  empty availability are separate. Matched uses the intersection of
  valid contributors; native uses each method's own valid contributors
  (not a blanket admissibility gate). Empty pools have no p-value.
  Record local structural admissibility and correction availability
  separately. Paired partial contrasts require both pools partial; their
  masks may differ for native methods or across scenarios. Native
  contrasts need not compare either a common slot set or the primary
  full-pool cohort.
- Report rejection counts, denominator, binomial Monte Carlo SE, and
  pointwise 95% Wilson intervals (also for availability). Report
  directional discordance, paired difference (second minus first),
  paired Monte Carlo SE, and conservative pointwise 95% intervals from
  two 97.5% Clopper–Pearson discordance intervals. No simultaneous
  inference across cells. Alternative rejection and its paired change
  from null are **nominal**, not size-matched power. No cutoff training,
  validation or power estimates here. A later power analysis would need
  independent null cutoff training and validation, matching the same
  model/N design and eligibility cohort, and uncertainty for estimated
  cutoffs. At fixed N and identical contributors the methods are
  positive constant rescalings, so calibrated full-pool rankings cannot
  distinguish their power; heterogeneous N can change rankings.

## Run, validate and reproduce

Run from the package source root on Linux with `sha256sum`, installed
package dependencies and `pkgload`. Forking is optional. Use the same
thread settings and R/dependencies on resume. To run and verify the
prototype, including stopping and resuming:

```sh
D=$(mktemp -d /tmp/opencode/yuan2015-study-smoke.XXXXXX)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla data-raw/yuan2015-study-run.R smoke "$D/run" 2 prefixes 1
Rscript --vanilla data-raw/yuan2015-study-summarize.R "$D/run"
Rscript --vanilla data-raw/yuan2015-study-run.R smoke "$D/run" 1 prefixes
Rscript --vanilla data-raw/yuan2015-study-summarize.R "$D/run" "$D/summary"
```

Initialization refits a few draws through the public fresh-data API
only as a parity guard, not as study fits. For both models it checks all
four families at equal-50 null, alternating sparse, and equal-75 all-alt:
local N, admissibility, df, statistic and p-value, then public pooled
sums, tails and keyed IDs for native and common noncontiguous/reordered
subsets. Every checkpoint validates fit keys, df, independent multiplier
arithmetic, and Yuan2015 admissibility. Analysis checks synthetic
full/partial/empty and differing native masks, and prefix aliases.
Smoke has two attempts per factor design and is for plumbing only.

The checkpoint check that Yuan2015 is recorded only for admissible fits is a
study-era rule. Later package versions intentionally compute Yuan 2015 for
structurally inadmissible fits, so run these runners only against the frozen
`RUN/source` tree to reproduce the archived results, not a later checkout.

**Do not launch production without authorization.** After review and
authorization, use `production` instead of `smoke`, a fresh output
directory (e.g. `data-local/yuan2015-study-production-v1`), and `primary`
(default) or `prefixes` as predeclared. A fifth argument limits *new
checkpoint blocks per invocation*; it does not change the design.
Production presets 2,500 attempts per factor-by-N-by-scenario design,
5,000 paired tasks and 1,250,000 unique local fits: each task uses
50/75 at odd slots and 50/75/100 at even slots, for both population
truths. Both sparse and optional prefix cells require no extra study
fits. With all 2,500 available, the Monte Carlo SE at .05 is about
0.44 percentage points; availability losses increase it. Runtime has
not been benchmarked at production scale. Start with a bounded batch
once authorized, record time/storage, and budget for 500 sequential
blocks of 10 tasks each (at most 10 concurrent tasks with this layout).
The summarizer holds pool records in memory (360,000 primary-only or
1,080,000 with prefixes), not the full original data or all fit objects.

The run manifest includes all task/stream mappings, design configuration,
population roots, source hashes and snapshot, R/dependency versions,
hashes of installed package metadata/code/data/native libraries, and
available BLAS/LAPACK identification. For the implemented fit paths,
`RUN/source` is a source tree with both runners, the protocol and package
runtime sources/data; it can be used as the working directory instead
of a branch checkout. `session.txt` records the runtime environment.
The snapshot does not archive a dependency installer, R binary,
container, or system libraries; numerical/platform differences and
private package API changes can prevent resume or parity. Replay on a
different environment is a new run, not a continuation.

Blocks store compact local statistics/df, flags and notes, not raw
samples or fitted lavaan objects. Each block is checksummed and committed
by directory rename on the same filesystem. A normal rerun validates
the manifest, source, dependency fingerprint and existing blocks before
computing missing blocks by ID. An interruption reruns at most the
uncommitted block. Use one writer; if an abrupt kill left `.run-lock`,
remove it only after verifying that no writer or child worker remains.
Any `.staging-*` block from an abrupt kill is ignored and can then be
removed. An interrupted initialization before the manifest is published
requires a fresh output directory; corrupted committed blocks are
rejected, not silently rebuilt. Validation without a summary directory
accepts a partial run and reports how many blocks exist; publication of
summaries requires all blocks.

Outputs: `primary.csv` and `primary-paired.csv` contain the matched
full J = 50 null cells; `pool-summary.csv`, `paired-methods.csv`, and
`paired-scenarios.csv` keep scenario, scope, cohort and availability
state explicit. `pools.rds` includes contributor IDs (slot masks), N
stratum counts and pooled tails; `fit-availability.csv` counts unique
local fits by model/N/population truth, not all uses of those fits.
