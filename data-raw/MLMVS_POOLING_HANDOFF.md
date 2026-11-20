# Handoff: global Satterthwaite pooling for MLMVS

## Objective

Implement an explicit, experimental global Satterthwaite pooling mode for
independent, separately fitted configural clusters. First reanalyse the saved
simulation checkpoints, then implement and validate the package path. Preserve
the existing pooling default and existing numerical results.

This document began as an implementation handoff. The opt-in calculation and
saved-checkpoint reanalysis described below have now been implemented. Their
completion does **not** establish nominal finite-sample calibration; the method
remains experimental pending larger independent simulation validation.

## Workspace and current state

- Worktree: `/home/marklai/scratch/clustinvar-ordinal-simulation`.
- Branch: `research/ordinal-simulation-pr`.
- Last commit at handoff: `1b56077 Restrict ordinal production to canonical settings`.
- The main workspace `/home/marklai/scratch/clustinvar` is a different checkout.
  Perform this work in the ordinal-simulation worktree.
- Read that worktree's `AGENTS.md` and inspect Git status before changing files.
- The files below were untracked at the original handoff and have since been
  added to the branch:
  - `data-raw/sim_res_ordinal_robust_followup.R`
  - `data-raw/sim_res_ordinal_information.R`
  - `data-raw/sim_res_ordinal_information.md`
  - `data-raw/test-sim-res-ordinal-information.R`
- This handoff is under `data-raw/`, which is already excluded from package builds.
- Do not commit or push unless requested. Do not regenerate bundled simulation
  data as a side effect of this implementation.
- Last verified environment: R 4.6.2 and lavaan 0.7.3. Verify the actual loaded
  versions rather than relying on these numbers for another environment.
- Positron was unavailable. Prefer its interpreter tools if a session is now
  available; otherwise use `Rscript` from the worktree root.

## Methodological decision

The user explicitly consulted `@methodologist`. The conclusion was that
independent local MLMVS statistics can be combined, but two distinct targets
must be separated:

1. Sum locally standardized discrepancies, `sum(S_j)`, with reference df
   `sum(nu_j)`.
2. Preserve the sum of raw discrepancies, `sum(T_j)`, and apply one global
   Satterthwaite adjustment.

The second is the implementation target because it matches the package's pooled
raw-discrepancy objective. The first is a research comparator. Neither is
universally superior by construction.

### Authoritative formulas

For each independent cluster, the raw statistic has an asymptotic quadratic-form
approximation with mean `m1_j = tr(U_j Gamma_j)` and variance
`2*m2_j = 2*tr((U_j Gamma_j)^2)`.

Local MLMVS is pure scaling:

```text
c_j  = m2_j / m1_j
nu_j = m1_j^2 / m2_j
S_j  = T_j / c_j
```

For the global test:

```text
T_raw_sum = sum(T_j)
M1 = sum(m1_j)
M2 = sum(m2_j)
C = M2 / M1
nu_global = M1^2 / M2
S_global = T_raw_sum / C
p = pchisq(S_global, df = nu_global, lower.tail = FALSE)
```

Keep three df quantities distinct:

```text
D_model      = sum(d_j)        # ordinary structural covariance-model df
nu_local_sum = sum(nu_j)       # df for sum-adjusted comparator
nu_global    = M1^2 / M2       # reference df for the new test
```

For unrounded local MLMVS, checked reconstruction is possible:

```text
T_j  = c_j * S_j
m1_j = c_j * nu_j
m2_j = c_j^2 * nu_j
```

Prefer directly extracted raw statistics and traces. Do not use the second-moment
reconstruction for rounded-df conventions. Lavaan's Mplus-style rounding can
break it; an integer-valued df alone does not establish whether rounding occurred.

### Why current pooling is different

Current scaled pooling in `R/pool_cluster_chisq.R` uses:

```text
c_bar = sum(c_j * nu_j) / sum(nu_j)
T_legacy = sum(c_j * S_j) / c_bar
df_legacy = sum(nu_j)
```

This is generally not the global Satterthwaite formula. Do not relabel it or
silently change it for existing calls.

### Important limitations

- Moment matching is not an exact finite-sample calibration theorem.
- The clean starting regime is fixed J with increasing local n_j. Increasing J
  with fixed small n_j can amplify biased local moment estimates.
- The null is correct covariance-model fit in every contributing cluster,
  not equality of cluster loadings.
- Shared estimated reference parameters or cross-cluster equality constraints
  require a joint treatment. Subtracting `n_constrained` from effective df does
  not solve this.
- Numeric ordinal scores can satisfy robust moment assumptions without being
  multivariate Gaussian or having Wishart sample covariances.
- A shifted MLMV statistic is NOT pure scaling:
  `S_j = T_j/c_j + b_j`; reconstructing raw T requires `c_j*(S_j-b_j)`.
- Exclude Swain from the initial global mode. Do not pass adjusted df to the
  covariance-model Swain formula or consume `.swain` columns.
- Do not carry the legacy RMSEA/CFI/TLI formulas into this mode by substituting
  effective df for structural df.

## Phase 1 — Reanalyse saved records before refitting

### Inputs

Primary archive:

```text
data-local/ordinal-information-100/
  manifest.rds
  cell-XX-rep-XXXX.rds
  results.rds
  summary.csv
  contrasts.csv
```

The 400 replication checkpoints retain per-cluster records. `results.rds`
contains pooled results and summaries, not all local records.

Each checkpoint's `local` data frame includes:

```text
response, cluster, n_j, setting, test, converged, admissible, valid,
T, df, p, scaling, shift, trace1, trace2, raw_T, raw_df,
warnings, error, constant_items, min_eigenvalue
```

Select `test == "mean.var.adjusted"` for this analysis. In those records,
`T`/`df` are the local adjusted statistic/effective df, whereas
`raw_T`/`raw_df` are the ordinary ML quantities.

Study design: four independent generating conditions cross n_j=50/500 and
symmetric/skewed five-category scores. Each has 100 dataset replications and
50 independently generated groups. Continuous and ordinal responses are paired;
J=1/10/50 are prefixes of the same dataset. The four items are exchangeable,
so the observed-score one-factor covariance null holds exactly.

Read `data-raw/sim_res_ordinal_information.md` for generation, provenance,
information settings, diagnostics, and prior results. The existing 20-replication
follow-up is preliminary; use the 100-replication information archive here.

### Deliverables

Create a separate reprocessing script and separate derived output directory,
for example:

```text
data-raw/reprocess-ordinal-mlmvs-pooling.R
data-local/ordinal-mlmvs-pooling-reanalysis/
```

Do not edit original manifests, checkpoints, or original summary files.
Record source-checkpoint checksums and processing code/version provenance in
the derived results. Source the information runner only with
`INFO_DEFINE_ONLY=true` so that loading helpers cannot launch new simulations.

Compare all of the following on identical cohorts:

1. Existing package algorithm.
2. Sum-adjusted statistics against `sum(nu_j)`.
3. Global Satterthwaite using direct raw statistics/traces.
4. Reconstructed global result using `c_j`, `nu_j`, and `S_j`; this should agree
   numerically with item 3 under the archive's unrounded convention.

Retain response, condition, information setting, replication, J, requested IDs,
contributing IDs, cohort policy, and scope. Keep full-requested-cohort analyses
distinct from available-statistic and admissible-only sensitivities. Compare
methods on matching IDs; failures are not nonrejections.

Report rejection rates, Wilson intervals, replication-level paired differences
and MCSEs, moment diagnostics, and actual denominators. Shared J prefixes are
not independent replications. Avoid zero-width Wald CI claims at boundaries.

Acceptance: calculations reconstruct existing legacy/sum-adjusted outputs,
direct/reconstructed global calculations agree, and original archive checksums
are unchanged. Report what the new method actually does, even if calibration
does not improve. One hundred replications cannot establish size near .05.

## Phase 2 — Package API and support contract

### Proposed interface

Use an explicit argument such as:

```r
pool_cluster_chisq(fits, pooling = "satterthwaite", use_swain = FALSE)
```

Recommended choices: `pooling = c("legacy", "satterthwaite")`, with legacy
the default. Append the argument in a position that preserves existing
positional argument semantics; update generic and S3 method signatures
consistently. The exact argument name is a design proposal, not existing API.

Do not auto-switch algorithms merely because provenance mentions MLMVS.

### Initial supported scope

- `cluster_fit` objects, `constraint == "none"`, known `n_constrained == 0`.
- Independent, separately estimated configural covariance blocks.
- Effective ML with exactly one selected robust family:
  `mean.var.adjusted` on the ordinary `standard` base statistic.
- Recognize explicit `estimator="ML", test="mean.var.adjusted"` as well as
  the `MLMVS` shortcut when resolved settings/components agree.
- Homogeneous, known information/H1/likelihood/df-rounding conventions.
- Complete numeric analysis data, no ordered/polychoric estimation.
- Unrounded fractional-df convention initially.
- Explicit `use_swain = FALSE`. Because the current default is TRUE, provide
  an actionable error rather than silently ignoring the argument.
- Homogeneous normal/Wishart conventions must be verified against their actual
  lavaan statistic/trace normalization. Gate support on successful numerical
  benchmarks; do not assume both conventions are interchangeable.

Initially reject `cluster_lrt`, provenance-free data frames, constrained models,
reference-reuse modes, mixed/shifted test families, rounded-df paths, FIML and
unsupported fit-index requests. Old objects lacking required metadata should
continue to work with legacy pooling and fail clearly only when opting in.

Require every explicitly requested cluster to have usable components initially.
Users can intentionally choose IDs through `clusters=`; do not silently reduce
the cohort inside this new mode. Available-statistic research analyses remain
separately labeled sensitivities, not the strict public default.

## Phase 3 — Implementation boundaries

### A. Extract and retain lightweight test components

Inspect these files/functions:

| File / function | Responsibility |
|---|---|
| `R/cluster-fit.R::.fit_one_cluster()` | Extract named lavaan test record from the final fit actually retained, after any fallback. |
| `R/fit-measures.R::.fit_provenance()` | Record resolved inference settings and data/rounding identity; keep old provenance consumers compatible. |
| `R/cluster-fit-shared.R` | Carry components through result assembly independently of displayed measures. |
| `R/fit_cluster_data.R` | Data-frame fitting loop; preserve pre-deletion observation information and per-cluster component records. |
| `R/fit_cluster_mcfa.R` | Lavaan-object fitting loop; ensure equivalent record propagation for supported configural fits. |
| `R/classes.R::new_cluster_fit()` | Store a cluster-keyed, lightweight component attribute. |
| `R/classes.R::.select_cluster_rows()` | Preserve alignment under cluster selection and row reordering. |

Extract from `lavInspect(fit, "test")[["mean.var.adjusted"]]` and its named
ordinary base record, not an arbitrary first robust test or generic column
whose selected family may be ambiguous. Cross-check displayed fit measures
where they exist; component capture must not depend on the user's requested
`fit_measures` or `return_lavaan = TRUE`.

Suggested component schema (final naming may follow project conventions):

```text
raw_statistic, model_df, adjusted_statistic, reference_df,
scaling_factor, trace1, trace2, selected_test, base_test,
df_convention, lavaan_version, effective_information,
effective_observed_information, effective_h1_information,
likelihood, missing_mode, categorical, observations_deleted,
fallback_status, component_status
```

Existing `.fit_provenance()` lacks several of these facts. The package can
retry robust fits with expected information; therefore requested options are
not adequate provenance. Capture the effective fit's settings.

`missing="listwise"` alone is not proof of complete input data: fitting loops
may already have dropped rows before `.fit_one_cluster()`. Preserve information
from before that filtering. Check completeness on model-relevant variables.

Use named IDs, not numeric list positions. Validate unique IDs and membership
even when `clusters=NULL`. A plain data-frame subset may retain a larger
attribute; align by names and validate rather than assuming list position.
Failed clusters need explicit lightweight missing-component entries, not an
accidental deletion from the list. Do not save S4 models or input data in the
component attribute.

### B. Add arithmetic and eligibility helpers

Separate pure numeric moment aggregation from object/provenance validation.
The internal arithmetic helper can accept synthetic components for testing;
the public method should require verified fitting provenance.

Require finite nonnegative raw T and positive finite first/second traces for
nonsaturated blocks. Validate scale/statistic/df identities within justified
floating-point tolerances. Reject invalid nonsaturated components rather than
quietly dropping them. Use numerically stable calculations for the ratio and
effective df; detect overflow/nonfinite totals.

A verified saturated block has raw T=0 and structural df=0 and contributes
zero T and zero moments. It need not have an estimable robust scale. Distinguish
this from missing robust statistics in a nonsaturated fit. All-saturated input
has no test: report zero raw discrepancy/structural df and undefined scale,
effective test df, and p-value with a diagnostic; do not divide zero by zero.

### C. Integrate before the legacy computation

In `R/pool_cluster_chisq.R`, branch before legacy column selection and df
summation. In `pool_cluster_chisq.cluster_fit()`, bypass the existing
`n_constrained` subtraction and Stage C/D fit-index path for the new mode.
Do not fall back to legacy output if the requested method is ineligible.

Do not broaden `.robust_provenance_guard()` to make MLMVS eligible for existing
robust RMSEA/CFI/TLI calculations; this is a separate test-statistic feature.

### D. Define outputs and printing

Retain the `cluster_fit_pooled` shape and a recognizable selected-statistic
column/`chisq_col` attribute, with explicit method metadata. Report:

```text
global adjusted statistic, raw sum, global scale,
df = global effective reference df,
structural model df, sum of local effective df,
M1, M2, p.value, requested/contributing/testable counts, n_total,
included cluster IDs, pooling method and component provenance
```

Return `rmsea = NA_real_` with a clear method note. Reject requested RMSEA
intervals and optional fit indices in this mode initially. Update
`print.cluster_fit_pooled()` so it identifies the approximate global
Satterthwaite method and distinguishes effective/structural df. The existing
printer assumes an RMSEA field exists.

## Phase 4 — Tests and numerical benchmarks

Use meaningful statistical invariants, not tests that only repeat implementation.

1. **J=1:** global statistic, scale, effective df and p-value reproduce local
   unrounded MLMVS.
2. **Equal local scales:** global, sum-adjusted, and legacy results coincide.
3. **Heterogeneous scales:** for local moments `(m1,m2)=(2,2)` and `(8,32)`,
   local scales are 1/4 and effective df are 2/2; verify
   `C=3.4`, `nu_global=100/34`, unlike legacy scale 2.5 and df 4.
4. Direct traces and unrounded scale/df reconstructions agree.
5. Rounded-df reconstruction, shifted tests, mixed provenance, reference reuse,
   missing data, absent metadata and Swain requests fail specifically.
6. Saturated and all-saturated cases, invalid factors, missing components,
   numerical extremes and inconsistent test identities follow the contract.
7. ID selection/reordering/duplicates and failed clusters preserve alignment.
8. Fits with `return_lavaan=FALSE` and custom display measures still support the
   new mode when otherwise eligible.
9. Existing legacy outputs/default calls, old objects, LRT methods and fit-index
   requests retain their current behavior.
10. Real lavaan fixture: independently parameterized multigroup model with no
    cross-group constraints agrees with the independent-block construction
    under matched information and normalization. Verify normal and Wishart
    conventions separately before advertising either.

Do not infer that global is automatically better: if independent raw blocks
were exactly scaled chi-square with different scales, sum-adjusted would be
exact while global Satterthwaite would still be an approximation.

Run the new targeted test file, existing pooling/fit-index tests, and the full
testthat suite after package changes. Regenerate roxygen documentation with the
project's established tooling, then perform standard package build/check as
appropriate. For research-only Phase 1, run relevant research regression checks
and archive immutability/reconstruction checks without unnecessary refitting.

Existing research verification command:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  Rscript data-raw/test-sim-res-ordinal-information.R
```

At handoff, 208 assertions passed, plus a successful no-refit restart of all
400 information-study checkpoints. This is **not** validation of the proposed
global method; it validates the source archive and existing sensitivity runner.

## Phase 5 — Documentation and empirical validation

Update the pooling roxygen/man page, NEWS, and a technical vignette/example.
Show explicit `use_swain=FALSE` and eligible configural fitting options. Explain
effective versus structural df, strict cohort handling, supported conventions,
and the absence of RMSEA. Label the method experimental/approximate.

Write a derived research report covering Phase 1, including all denominators
and uncertainty. Do not imply 100 replications establish nominal size.
Before recommending the public feature, prespecify a larger validation study:

- About 1,900 independent datasets per condition yield MCSE .005 near size .05;
  about 7,600 yield .0025. Use a precision target, not only a round replication
  count.
- Include heterogeneous sample sizes, covariance structures and nonnormality;
  evaluate increasing J at fixed small local n.
- Include power against explicitly defined observed-score covariance
  alternatives; low rejection alone may mean conservatism.
- Keep fitting/summarization provenance, exact RNG states and resumable batches.
- Validate any empirically selected procedure on independent replications.

Do not launch a costly new production grid merely to implement the arithmetic.
Archive reanalysis, software invariants, and joint-model numerical benchmarks
are the immediate deliverables.

## References and evidence strength

- Satterthwaite (1946), *An Approximate Distribution of Estimates of Variance
  Components*, DOI: `10.2307/3002019`.
- Satorra & Bentler (1994), *Corrections to test statistics and standard errors
  in covariance structure analysis*.
- Savalei (2014), *Understanding Robust Corrections in Structural Equation
  Modeling*, DOI: `10.1080/10705511.2013.824793`.
- Savalei & Rosseel (online 2021/issue 2022), *Computational Options for Standard
  Errors and Test Statistics with Incomplete Normal and Nonnormal Data in SEM*,
  DOI: `10.1080/10705511.2021.1877548`.

The global formulas follow from independent quadratic-form moment additivity.
These references do not establish small-sample calibration of this proposed
package feature. Check the source and installed lavaan implementation when
documenting exact conventions; do not fabricate stronger literature support.

## Completion checklist for the implementing agent

- [x] Saved-archive comparison completed, with unchanged source checksums.
- [x] Global/direct/reconstructed and comparator formulas verified.
- [x] New opt-in API and strict support/selection contract implemented.
- [x] Lightweight components survive both fitting paths and selection.
- [x] Structural/effective df and unavailable fit indices are explicit.
- [x] Analytic, real-fit, provenance and legacy regression checks pass.
- [x] Package docs and derived research report explain evidence and limitations.
- [ ] Validate size/power with larger independent simulation replications before
      recommending the method as calibrated for a design.
- [x] Final response identifies files, commands, results and any remaining
      validation limitations; no claim of a production rerun unless one occurred.
