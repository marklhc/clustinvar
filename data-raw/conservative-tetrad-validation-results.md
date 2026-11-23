# Independent validation closeout: conservative cohort tetrad screen

**Decision: promote the conservative screen, under the narrow claim below.**
The formal run was valid and independently audited, and every prespecified gate
passed. The [Phase 4 verdict](phase4-validation-results.md) is unchanged: that
study failed its own 3% floor. This result is a separate, narrower claim.

## Frozen run

- Reviewed and frozen inputs: `9602888` (protocol, seed manifest, generator,
  driver, and read-only Phase 4 matched-null references).
- Execution commit: `d974f72`, which added only the preflight sign-off.
- Frozen statistic: `957459f`, prototype md5
  `df69d3521d479817214ab4b60df39ee3`.
- 440 cells, 1,900 attempted independent cohorts per cell, 836,000 total.
  Runtime: 57.14 s wall time and 57.07 CPU seconds.
- New cell seeds came from master seed `20261126L` and are disjoint from every
  Phase 3, Phase 4, and benchmark seed. The design columns, cluster sizes,
  scale schedules, placements, and matched-null witnesses are unchanged.

## Prespecified decisions

The one-sided 95% exact upper bound was at most .07 in **18 of 18** primary
signed null cells. No lower floor was applied. The largest bound was .0635
(`CELL-028`, 103/1,900). All cells had 1,900 available decisions.

| Cell | Scenario | \(J\) | Rejected | Rate | Upper 95% |
|---|---|---:|---:|---:|---:|
| CELL-002 | Homogeneous | 25 | 54 | 2.84% | .0355 |
| CELL-003 | Homogeneous | 50 | 72 | 3.79% | .0459 |
| CELL-004 | Homogeneous | 100 | 91 | 4.79% | .0568 |
| CELL-006 | Heterogeneous loadings | 25 | 62 | 3.26% | .0402 |
| CELL-007 | Heterogeneous loadings | 50 | 64 | 3.37% | .0413 |
| CELL-008 | Heterogeneous loadings | 100 | 63 | 3.32% | .0407 |
| CELL-014 | Mixed signs | 25 | 59 | 3.11% | .0384 |
| CELL-015 | Mixed signs | 50 | 70 | 3.68% | .0448 |
| CELL-016 | Mixed signs | 100 | 82 | 4.32% | .0516 |
| CELL-018 | Near-boundary uniqueness .01 | 25 | 73 | 3.84% | .0465 |
| CELL-019 | Near-boundary uniqueness .01 | 50 | 76 | 4.00% | .0482 |
| CELL-020 | Near-boundary uniqueness .01 | 100 | 74 | 3.89% | .0471 |
| CELL-022 | Near-boundary uniqueness .05 | 25 | 48 | 2.53% | .0320 |
| CELL-023 | Near-boundary uniqueness .05 | 50 | 76 | 4.00% | .0482 |
| CELL-024 | Near-boundary uniqueness .05 | 100 | 84 | 4.42% | .0528 |
| CELL-026 | Exact boundary, positive definite | 25 | 63 | 3.32% | .0407 |
| CELL-027 | Exact boundary, positive definite | 50 | 83 | 4.37% | .0522 |
| CELL-028 | Exact boundary, positive definite | 100 | 103 | 5.42% | .0635 |

All five signed operational-power gates passed. These cells had common scales and
all clusters affected:

| Case | \(J\) | Observed power | Minimum |
|---|---:|---:|---:|
| O30 | 25 | 69.63% | 65% |
| O20 | 50 | 77.05% | 70% |
| D20 | 100 | 66.37% | 60% |
| F50 | 100 | 48.21% | 40% |
| O30 | 50 | 97.37% | 90% |

All 138 availability checks passed at 100%. The four rank-one null cells remained
structurally unavailable for both statistics and were excluded from the gates.

## Diagnostics and limits

The matched-null audit reproduced all 544 diagnostic rows, including the strict
order-statistic cutoffs, ties, and cutoff sensitivity. No nominal-cutoff audit rate
exceeded .07. Under the matched cutoffs, one audit cell per statistic exceeded
.07; those rows are diagnostic only and changed no gate.

The same five departures under strong between-cluster scale heterogeneity rejected
far less often: signed power was 18.68% (F50, \(J=100\)), 20.05% (O30, \(J=25\)),
27.47% (D20, \(J=100\)), 28.74% (O20, \(J=50\)), and 56.84% (O30, \(J=50\)).
The corresponding scale-heterogeneous nulls were conservative, from 0.37% at
\(J=10\) to 3.16% at \(J=100\). The pass does not extend to those stress
settings, and a non-rejection there is not evidence of configural fit.

## What the result supports

For cohorts of independent clusters with four complete Gaussian indicators, at
least five observations per cluster, and common indicator scale, the signed cohort
screen is a conservative test for a nonzero mean tetrad. It has useful power for
the five prespecified coherent departures at \(J=25,50,100\).

This is not a comprehensive configural goodness-of-fit test, a calibrated level-.05
test under arbitrary heterogeneity, a way to locate a misfitting cluster, or
evidence of good fit after a non-rejection. The cellwise upper bounds are not
simultaneous intervals or guarantees outside the tested grid. Exact cancellation,
one affected cluster, and inadmissible covariances with all tetrads zero remain
limitations.

## Audit and archive

The independent post-run audit verified the frozen input hashes and snapshots, the
execution commit, and all 440 recorded seeds. It reproduced all 1,424 rate rows,
all 544 matched diagnostic rows, the upper-bound gate decisions, the five power
gates, and the 138 availability decisions from the saved cohort p-values without
rerunning the study.

The [rates](conservative-tetrad-formal-output/rates.csv),
[gate decisions](conservative-tetrad-formal-output/gates.csv), and
[run metadata](conservative-tetrad-formal-output/run-metadata.txt) are retained on
the research branch with the run's input snapshots and
[SHA-256 manifest](conservative-tetrad-formal-output/SHA256SUMS). The individual
cohort p-values (`cohort-p-values.rds`) remain outside Git, in the local archive
at `~/scratch/clustinvar-research-archive/pure-configural-conservative/` with the
complete output snapshot. From that directory, run `sha256sum -c SHA256SUMS` to
check all six outputs.
