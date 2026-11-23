# Archived study: direct empirical Bayes for small-cluster configural fit

**Status:** closed 2026-11-23. Frozen formal validation completed
2026-11-22T02:33:12Z. This directory is the archival record; it is not an
active research line.

## What this study was

Can a small cluster's one-factor (configural) covariance structure be tested by
borrowing a covariance target from well-observed donor clusters, transforming the
focal covariance toward that target, and calibrating the resulting discrepancy by a
conditional bootstrap? The tested statistics were `direct_eb_ml` (direct
empirical-Bayes transformed ML discrepancy) and `original_Q_fit`.

## What was found

The frozen formal validation (`B = 399`, 2,000 targets per cell, nominal
alpha = .05, prespecified band [.03, .07]) produced **severe
anti-conservatism with no detectable power**:

- All eight null cells rejected at **19.65%–27.01%** (`direct_eb_ml`) and
  **17.45%–25.84%** (`original_Q_fit`) against nominal 5%.
- `direct_eb_ml` was more liberal than `original_Q_fit` in all ten cells
  (+0.76 to +4.12 percentage points).
- The residual-covariance alternative rejected at .2291/.2332 (`direct_eb_ml`)
  and .2170/.2031 (`original_Q_fit`), indistinguishable from the null cells.
- Fixed-panel same-target contrast (alternative minus the same target's mean
  across four null profiles): **+0.0068** (`direct_eb_ml`), **+0.0029**
  (`original_Q_fit`).
- Matched interior-null reference: true-null rejection **4.53%** / **4.90%**;
  AUC **.4770** / **.4786**. Near 5% calibration by construction, but no
  discrimination.

The bootstrap machinery was mechanically flawless (100% availability, zero
bootstrap failures, zero unresolved outcomes), so the distortion is not a bootstrap
budget or refit-failure artifact.

## Contents

| Path | What it is |
|---|---|
| `SOURCE.txt` | repository, branch, commit, provenance |
| `MANIFEST.csv` | path, bytes, SHA-256 for all 2,528 archived files |
| `git/regularized-cluster-fit.bundle` | full Git history of the study worktree |
| `data-raw.tar.zst` | compressed archive of the untracked `data-raw/` tree (5.4 GB, 2,528 files) |
| `RESTORE.md` | restore and verification instructions |
| `reproduction/reproduce-archive-tables.R` | regenerates the headline tables from the archived outputs |
| `reproduction-output/` | the regenerated tables, as produced on 2026-11-23 |
| `RETROSPECTIVE.md` | what was tried, why it failed, and what it means for a pure configural test |

The frozen design and the run record live inside `data-raw/`:

- `data-raw/regularized-cluster-direct-eb-validation-protocol.md` — frozen
  design (alpha = .05, band [.03, .07], B = 399, master seed 11182026L).
- `data-raw/regularized-cluster-direct-eb-validation-source-freeze.txt` —
  frozen source hashes, R 4.6.2, RNG kind, 52 cores.
- `data-raw/regularized-cluster-direct-eb-validation-manifest.csv` —
  panel sizes and profile list.
- `data-raw/regularized-cluster-results.md` — results handoff, including
  "Formal conditional size/power validation complete".
- `data-raw/formal-run-logs/` — 571 driver logs and 568 `.done` markers.

## Verification performed at archive time

1. The tarball was extracted from scratch and all 2,528 files matched
   `MANIFEST.csv` (`sha256sum -c`).
2. `reproduction/reproduce-archive-tables.R` regenerated the main-panel size
   table exactly (max absolute difference 0), the fixed-panel contrast
   (+0.0068 / +0.0029), the matched-null ROC (AUC .4770 / .4786), and the
   Neyman–Pearson ceiling table in about 4 seconds, without refitting any model.
3. The Git bundle restores the study commit
   `2e303508e2e506d91207737faacccfe934477f80`.

## Known reproduction caveats

- The formal run itself is **not** reproducible here: it required about
  3.23e8 optimizer fits and 71 hours on 52 threads. Only the reported
  summaries are archived.
- The matched-null ROC true-null rates in `reproduction-output/` are 4.53%
  and 4.90%. The planning conversation recorded 4.50% and 4.73% for the same
  quantity; the difference is a quantile/tie convention, not a different result.
  The AUC values reproduce to three decimals.
- The power numbers in `reproduction-output/` use the **composite
  likelihood-ratio approximation** with df = 2 (noncentral chi-square), not the
  Neyman–Pearson ceiling. A later audit showed that the exact finite-sample
  simple-pair ceiling for the same alternative is 8.5%/10.3%/11.8%/13.1% at
  n = 5/10/15/20 (full data), so the df = 2 values (5.50%/6.01%/6.53%/7.05%)
  are **lower than the attainable maximum** and are not a valid bound.
  `RETROSPECTIVE.md` carries the correction. The planning conversation's
  approximate 8%/13% figures were closer to the exact ceiling, and no conclusion
  changes: the alternative is undetectable at individual-cluster scale.

## Where the new work continues

`research/pure-configural-small-clusters` in the main repository
(`clustinvar`), starting from `master` `e45f70b`. That branch carries only this
archive index, the retrospective, and the reproduction script, and begins the
pure configural small-cluster study.
