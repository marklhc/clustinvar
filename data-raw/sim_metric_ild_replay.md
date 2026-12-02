# Simulation 2 distributed Wishart replay

Use `sim_metric_ild_replay.R` to regenerate the original evaluation and
independent null-calibration draws. It reads the manuscript's DGP and configural
design code plus the archived run's condition keys and subset membership. It
does not reuse old LRs or call a joint estimator.

From the package worktree, supply the full commit SHA containing the profile
implementation and an unused output path:

```sh
Rscript data-raw/sim_metric_ild_replay.R \
  --analysis=/path/to/manuscript/analysis \
  --from=/path/to/complete/original/run \
  --out=/path/to/new/replay \
  --revision=FULL_CLUSTINVAR_COMMIT_SHA \
  --conditions=hom_j50t30 --pilot-reps=1
```

Omit `--conditions` and `--pilot-reps` for the full replay. Use `--cores=N`
on Unix to fork workers. Resume an incomplete replay with `--resume` and the
same inputs and options (core count may change). The script installs the
specified Git revision into a temporary library and checks the revision,
input checksums, and R/lavaan versions before reusing checkpoints. Before
writing any output, it verifies that the installed revision can return the
expected regular and unrestricted LRs on a small known-valid fixture.

Each draw uses `y1`, 20 scoring updates per start, and alternate MD starts
in `y2`–`y6` order. The screened cohort uses the same archived IDs under
`require` and `allow`. Full-cohort regular results and unscreened unrestricted
results use all original IDs. Failure is missing, not a joint LR or a
replacement denominator. The same code handles evaluation and calibration.
Calibration uses finite LRs from the matching independent null stream and
the same cohort and policy; for nonnull designs its reference is homogeneous.

`rep_results.csv` distinguishes regular and nominal sensitivity tails.
`lr_policy_summary.csv` reports availability, matching calibration counts,
and bounds over all evaluation draws. Checkpoints retain the retry and
nonpositive variance diagnostics. Joint lavaan comparisons are separate
benchmarks, not inputs to these files.

Run `Rscript data-raw/check_sim_metric_ild_replay.R` from the repository
root against the installed package to check the preflight and missing-LR
calibration rules.

Two 8-cluster × 60-occasion homogeneous benchmarks (lavaan 0.7-3)
gave distributed/joint LR pairs of 24.56328/24.56328 and
28.56328/28.56328 (35 df). In one local run, fitting both endpoints took
1.31–1.51 s distributed and 0.37–0.42 s joint; these small cases are not a
scaling benchmark for 200 clusters.
