# Ordinal-score simulation

`sim_res_ordinal.R` complements the continuous ML and MLR simulations. It fits
**ML and MLR to numeric category codes**, rather than fitting an ordinal-response
likelihood. The main question is how the current continuous-score procedure
behaves after discretization.

## Design

The 48 primary cells cross:

- `J = 10, 50`;
- `n_j_base = 20, 50, 500`;
- balanced sizes or half `n_j_base/5` and half `9*n_j_base/5`;
- four or five categories;
- symmetric or positively skewed marginal category distributions.

| Categories | Symmetric probabilities | Skewed probabilities |
|---|---|---|
| 4 | .25, .25, .25, .25 | .60, .25, .10, .05 |
| 5 | .20, .20, .20, .20, .20 | .60, .20, .10, .07, .03 |

The latent-response model retains the original unit loadings, within-factor
variance 1, between-factor variance .25, item-specific cluster-shift variance
.10, and residual variance .50. Thresholds equal population normal quantiles
times `sqrt(1.85)`. Probabilities are population-marginal; realized cluster
probabilities vary with their factor and item shifts. There is no empirical
within-cluster standardization, forced occupancy, or category collapsing.

Eight additional controls, enabled by default, set item-specific cluster-shift
variance to zero, use thresholds scaled by `sqrt(1.75)`, and retain `J=50`,
balanced sizes 50/500, both category counts and both shapes. Exchangeable items
then have compound-symmetric score covariances within each cluster, satisfying
both observed-score covariance models. Use `SIM_CONTROLS=false` for only the
48 primary cells. `SIM_CONTINUOUS=true` also analyzes each dataset's underlying
continuous responses as a matched bridge.

## Analysis and interpretation

Both ML and MLR cross normal/Wishart likelihood conventions, configural/metric
constraints, and raw/Swain statistics: 16 method outputs per response dataset.
Each is pooled using both the package's available-cluster policy and an
admissible-only sensitivity policy. MLR uses the Yuan–Bentler Mplus test,
observed information and the Hessian, following `sim_res_mlr.R`. Separate ML
and MLR references are fitted, with estimator/test provenance checked before
accepting a pool. Normal-likelihood references supply loadings for both local
likelihood conventions, matching the existing generators.

**Latent-response invariance does not guarantee observed-score invariance after
thresholding.** Primary-cell rejection rates combine calibration and possible
observed-score misspecification; they are not automatically Type I error.
The zero-item-shift controls help distinguish these mechanisms. Wishart is
only an N-1 covariance-scaling convention for these discrete scores. Swain,
especially on MLR statistics, is an exploratory extension. Pooled MLR RMSEA
is the selected scaled-statistic RMSEA, not `rmsea.robust`.

Empty categories alone do not exclude numeric-score fits. Constant items,
singular covariances, convergence failures and invalid scaling factors are
recorded. In unbalanced base-size-20 cells, half the clusters have size 4 and
cannot be fitted by the current four-item fitting path. These remain explicit
stress conditions. Partial-cohort metric pools still use loadings from the
all-data reference and are approximate retained-cohort analyses.

Yuan, Yang & Jiang's (2017) `e20` correction is not available in this study:
it requires continuous listwise Wishart MLM data, whereas these responses are
numeric category codes fitted with ML or MLR.

## Running

Run from this worktree's package root:

```sh
# One skewed five-category dataset, both estimators; no files written.
SIM_DEFINE_ONLY=true Rscript -e 'source("data-raw/sim_res_ordinal.R"); sanity_check_ordinal()'

# Initial feasibility run, followed by a separate pilot archive.
SIM_REPS=20 SIM_CORES=4 SIM_OUTPUT=data-local/ordinal-feasibility Rscript data-raw/sim_res_ordinal.R
SIM_REPS=100 SIM_CORES=4 SIM_OUTPUT=data-local/ordinal-pilot Rscript data-raw/sim_res_ordinal.R

# Full 2,500-replication production run.
SIM_PRODUCTION=true SIM_CORES=8 Rscript data-raw/sim_res_ordinal.R
```

`SIM_CELLS=1,7,25,31` selects specific immutable cell IDs. Source in define-only
mode and call `ordinal_design()` to inspect the complete mapping.

Checkpoints use one L'Ecuyer-CMRG stream per cell and one substream per
replication. Rerunning the same command resumes missing batches. Changing
worker count or selected cells preserves draws; configuration/code/version
changes require a separate output directory. `SIM_SEED` defaults to 12345 and
`SIM_BATCH` to 25. A single process should write a given output directory.

Before reuse and summary generation, checkpoint validation checks replication
IDs/ranges, unique response-method keys and metadata, statistic/cohort
consistency, thresholds, and exact expected RNG states. Usable schema-2 rows
must have a verified estimator/test/likelihood provenance flag and a blank
error. Invalid checkpoints stop the run rather than being silently accepted or
redrawn. Earlier checkpoints remain readable under the earlier checks.
`completion.rds` distinguishes completion of the current selected cells from
the entire configured grid, and lists completed replication ranges by cell.
`execution-requests.rds` logs cell selections without making selection part of
generation compatibility, so subsequent invocations can accumulate more cells.

The default 56-cell production design has 140,000 attempted ordinal datasets
and 36.8 million planned local fitting calls before structural skips.
The optional continuous bridge doubles analysis cost. Budget using pilot timing
and memory measurements; the script does not launch production when sourced
in define-only mode.

## Outputs

The output directory contains:

- `manifest.rds`: design, probability vectors, method registry, code hashes,
  R/lavaan versions, commit and RNG settings;
- `cell-...-reps-....rds`: replicate RNG states, thresholds, per-cluster category
  counts, covariance rank/eigenvalue diagnostics, reference statuses/options,
  local fit statistics/provenance, per-cluster retention/convergence and actual
  information settings, warnings, errors, printed diagnostics and timing.
  Full lavaan models and their data are stripped before checkpointing;
- `summary.rds`: long-format results by cell, method, response and scope
  (available versus full-cluster replications), with attempted/usable counts,
  rejection rates, MCSEs, Wilson intervals, statistic/df moments and RMSEA;
- `paired-comparisons.rds`: rejection differences and paired MCSEs for ML–MLR,
  normal–Wishart and raw–Swain contrasts, restricted to identical contributing
  cluster IDs within the same replication;
- `response-comparisons.rds`: ordinal-minus-continuous contrasts on the same
  method and replication, restricted to identical contributing cluster IDs
  (NULL when no continuous bridge was requested);
- `completion.rds` and `execution-requests.rds`: validated coverage and execution
  selections, with separate `selected_complete` and `grid_complete` flags.

Both contrast tables have distinct `matched_cohort` and `full_cluster` rows.
Each row reports its own usable denominator, cohort mismatches, paired rates,
discordant rejection counts, paired MCSE, and unadjusted 95% paired Wald
interval. Marginal rates on that same paired cohort have Wilson intervals.
Wald intervals are approximate and can degenerate at a boundary when all
observed differences agree; `boundary_mcse` flags this. The binomial Wilson
intervals should also be inspected, particularly in small pilots.

Failures are not counted as nonrejections. All available and full-cluster
denominators are explicit. Raw and Swain statistics can have different
availability and are summarized independently. With varying df, the reference
variance benchmark is `2*mean(df) + var(df)` rather than `2*mean(df)`.

Local convergence counts are obtained from each retained lavaan object via
`lavInspect(fit, "converged")`, not `fitMeasures()`. `n_converged` counts
**successfully retained converged fits** across the planned cluster attempts;
`n_converged_contributing` counts these among contributing clusters. A discarded
fit has unknown optimizer convergence, not demonstrated nonconvergence.
Per-cluster records explicitly distinguish retained fits, structural skips,
fit-measure failures, and unresolved unretained outcomes. The package does not
currently expose every initial/retry failure cause; its generic failure notes
must not be interpreted as specific optimizer or scaling-factor diagnoses.

Available-policy, full-cluster, and admissible-only results condition on
different events and can describe different replication populations. Admissible
filtering does not by itself demonstrate calibration. Interpret response
contrasts alongside the continuous baseline: the null-bridge pilot also showed
inflation in some continuous MLR size-50 conditions. Small symmetric response
differences and residual size-500 differences need their uncertainty reported;
these are exploratory cellwise comparisons, without multiplicity adjustment.

## Compacting and reprocessing existing archives

```sh
Rscript data-raw/compact-sim-res-ordinal.R data-local/ordinal-null-bridge-250
Rscript data-raw/test-sim-res-ordinal.R
```

Compaction does not simulate or refit. It extracts lightweight fit diagnostics,
removes model-bearing table attributes, validates each replacement, and
atomically replaces one checkpoint at a time. `compaction.rds` retains
before/after checksums and sizes, supports interrupted restarts, and records
processing code hashes. Original generation manifests remain unchanged;
processing provenance is attached separately to regenerated summaries. Small
pre-migration summary, paired-comparison, and response-comparison tables are
kept as `*-before-lightweight.rds` (including
`response-comparisons-before-lightweight.rds`).
Compaction leaves legacy records at their original schema if they lack the
evidence required for schema 2; it does not infer missing verification.
The discarded full models are reproducible from saved RNG states but are not
backed up. The initial feasibility run's unsupported convergence counts are
marked missing; missing optimizer states are never reconstructed as false.

Generation-code changes still require a new output directory for fitting.
To reprocess saved data alone, source in define-only mode and call
`ordinal_summarize_archive(output, cells = ...)`; this validates the saved data
and preserves generation provenance rather than claiming a rerun with new code.

Only a complete production grid writes the separate bundled object
`data/sim_res_ordinal.rda`. The continuous generators and bundled `sim_res` and
`sim_res_mlr` objects are unchanged by this archive tooling.
Production mode requires 2,500 replications, seed 12345, controls enabled,
and ordinal-only responses. For other settings use non-production mode with
a separate output directory; its summaries are saved there without writing
the bundled dataset.
