# Phase 4 closeout: signed cohort tetrad screen

**Decision: do not promote.** The formal run was valid and independently
audited, but the signed screen failed two prespecified size gates. Both
misses were conservative. No gate was changed, no extra cohorts were
generated, and no public test was added.

## Frozen run

- Reviewed inputs: `0a29574a345af4aae794fb6bbd518217a6cbc6b4`.
- Execution and freeze attestation: `4cf87f09476fddf25c661bf88e5714f54265cb5c`.
- [Protocol](phase4-validation-protocol.md), [cell manifest](phase4-cell-manifest.csv),
  and [driver](phase4-validation.R).
- 440 cells, 1,900 attempted independent cohorts per cell, 836,000 total.
  Runtime: 56.873 s wall time and 56.796 CPU seconds.

## Prespecified decisions

The signed screen passed **26 of 28** size gates. The two failures were
core nulls with \(J=25\); each had 1,900 available decisions. The gate
used the unrounded conditional rejection rate, not the interval.

| Cell | Scenario | Rejected | Rate | 95% Clopper–Pearson interval | Required |
|---|---|---:|---:|---:|---:|
| CELL-002 | Homogeneous | 45 | 2.37% | 1.73%–3.16% | 3%–7% |
| CELL-006 | Heterogeneous loadings | 55 | 2.89% | 2.19%–3.75% | 3%–7% |

No primary signed null exceeded 7%. An upper-only gate does not establish
near-nominal calibration: for example, the heterogeneous-scale null at
\(J=10\) rejected 3/1,900 (0.16%) and passed its upper-only gate.

All five signed operational-power gates passed. These cells had common
scales and all clusters affected:

| Case | \(J\) | Observed power | Minimum |
|---|---:|---:|---:|
| O30 | 25 | 67.89% | 65% |
| O20 | 50 | 75.42% | 70% |
| D20 | 100 | 67.84% | 60% |
| F50 | 100 | 48.68% | 40% |
| O30 | 50 | 97.32% | 90% |

All 328 availability checks and all 328 failure-rate checks passed.
Both statistics returned available decisions on every nonsingular cohort.
The rank-one diagnostics had no available decisions; finite numerical
returns were recorded separately as roundoff artifacts, not rejections.
No matched-audit nominal rejection rate exceeded 7%. The matched audit
was diagnostic only and does not override the primary gates.

## What the result supports

The screen had useful power for the five prespecified coherent departures,
but it did not achieve the required size calibration across the core grid.
The weak all-affected W alternative reached only 10.32% signed rejection at
\(J=100\) with common scales. Exact cancellation, one affected cluster, and
inadmissible covariances with all tetrads zero remain limitations. This is
not a comprehensive configural goodness-of-fit test or a way to identify
individual misfitting clusters.

## Audit and archive

The independent post-run audit verified the execution commit, input hashes
and snapshots, and all 440 seeds. It independently reconstructed all
1,424 rate rows from the saved cohort p-values, including intervals,
matched-null cutoffs, ties, and cutoff sensitivity, and confirmed the gate
decisions without rerunning the study.

The [rates](phase4-formal-output/rates.csv),
[gate decisions](phase4-formal-output/gates.csv), and
[run metadata](phase4-formal-output/run-metadata.txt) are retained on the
research branch alongside the run's input snapshots and
[SHA-256 manifest](phase4-formal-output/SHA256SUMS). The individual cohort
p-values (`cohort-p-values.rds`) remain outside Git, in the local archive
at `~/scratch/clustinvar-research-archive/pure-configural-phase4/` together
with the complete output snapshot. From that archive directory, run
`sha256sum -c SHA256SUMS` to check all six original outputs. No simulation
rerun is needed to verify their integrity.
