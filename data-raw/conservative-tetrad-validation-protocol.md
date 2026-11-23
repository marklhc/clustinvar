# Independent validation of a conservative cohort tetrad screen

**Status: lead-approved 2026-11-23 for execution preparation; not yet run.**
The [Phase 4 result](phase4-validation-results.md) remains a failed validation
under its original criteria. It motivates this narrower claim but contributes
no cohorts, seeds, or decisions to the new validation. Formal execution requires
the preflight sign-off in the freeze section.

## Claim and frozen statistic

The candidate is a screen for a nonzero mean tetrad across a prespecified
cohort of independent clusters, with four complete Gaussian indicators and
at least five observations per cluster. The intended-use grid is
\(J=25,50,100\), with common indicator scale across clusters; loadings and
residual variances may differ as in the specified designs. Strong
between-cluster scale heterogeneity and \(J=10\) are stress diagnostics,
not intended-use settings. Results cannot establish calibration or useful
power under arbitrary heterogeneity, locate a misfitting cluster, or rule
out departures after a non-rejection.

Keep the Phase 4 signed statistic, equal cluster weights, \(F_{2,J-2}\)
reference, and decision \(p<.05\). Use the same first four Helmert contrasts;
the additional rows at \(n_j>5\) do not contribute. The one-sided product
test is descriptive; there is no combined decision or alternative route to
promotion. No statistic, reference, threshold, or cluster preprocessing is
tuned in this study.

## Independent design

Reuse the **design**, not the data, in the
[Phase 4 manifest](phase4-cell-manifest.csv), including its fixed cluster
sizes, scale schedules, alternative placements, and matched one-factor
covariance witnesses. Run all 440 cells with 1,900 new independent cohorts
per cell (836,000 total). At a true rate of .05 the per-cell Monte Carlo
standard error is .005. There is no within-cohort resampling.

The 18 primary null cells cross \(J=25,50,100\) with homogeneous,
heterogeneous loadings, mixed signs, near-boundary uniqueness .01 and .05,
and positive-definite exact boundary. The other ten nonsingular null cells
are descriptive stress cases. The four rank-one null cells are structurally
unavailable for both statistics and excluded from gates. Report all
alternative cells, including weak W, exact cancellation, sparse departures,
and the zero-tetrad violation H, regardless of gate outcomes.

Use a fresh master seed `20261126L` and the same explicit RNG kinds as Phase 4.
Assign new cell seeds without replacement in frozen manifest order; reject
the candidate seed vector if it contains any Phase 3, Phase 4, or benchmark
seed, and deterministically draw the next vector until it is disjoint.
Commit the resulting vector before sampling. Reset to the assigned seed
at each cell and retain the Phase 4 batching and draw order. Distinct seeds
are not a proof of mathematically nonoverlapping streams. Matched calibration
and audit arms use fresh independent cohorts, not observations shared with
each other or with the alternatives.

## Gates and reporting

Let \(N\) be attempts, \(A\) available decisions, and \(R\) rejections,
separately by statistic and cell. Pass only if **every** gate below passes,
with no rounding, averaging, or retries based on outcomes.

| Gate | Prespecified rule |
|---|---|
| False positives | In each of the 18 primary null cells, the **one-sided 95% exact Clopper–Pearson upper bound** for the signed conditional rejection probability \(R/A\) must be \(\le .07\). No lower floor; \(A=0\) fails. At full availability this permits at most 114/1,900 rejections (6.00% observed). The 7% tolerance is not a level-.05 guarantee. |
| Signed power | At the nominal reference, use operational power \(R/N\) in the five common-scale, all-affected cells: O30 at \(J=25\) \(\ge .65\); O20 at \(J=50\) \(\ge .70\); D20 at \(J=100\) \(\ge .60\); F50 at \(J=100\) \(\ge .40\); O30 at \(J=50\) \(\ge .90\). |
| Availability | For each statistic separately, require \(A/N\ge .995\) in the 18 primary null cells and all common-scale alternative cells at \(J=25,50,100\). Report availability in every other cell. A DGP or driver defect invalidates the run rather than counting as a tolerated failure. |
| Runtime | Retain the Phase 4 budget of 2 CPU-hours and 60 minutes wall-clock. Check the new driver on a separate-seed benchmark before sampling. |

The false-positive bounds are cellwise, not simultaneous confidence
intervals or a guarantee outside the tested grid. The pass rule requires
clearing the upper tolerance in every primary null cell. Report both
conditional and operational rates for both statistics, two-sided 95%
Clopper–Pearson intervals for null rates, and two-sided 95% Wilson intervals
for alternative rates. A conditional rate and interval are unavailable
when \(A=0\); structural unavailability is not evidence of calibration.

Use the [Phase 4 matched-null diagnostic](phase4-validation-protocol.md#4-reporting-and-failure-rules)
unchanged: available calibration p-values, strict order-statistic cutoff,
independent matched audit, and cutoff sensitivity. Report nominal audit
rates exceeding .07 as limitations; diagnostics neither rescue nor
override a primary gate. Report strong-scale stress results prominently,
including power as well as false positives.

## Freeze and decision

Before execution, obtain approval of the scope, upper confidence-bound gate,
and retained power and availability gates. Commit the approved protocol,
new manifest, separate driver and output location, code hashes, and review
record. Verify gate boundaries with synthetic counts, check that old and
new seed vectors are disjoint, and obtain preflight sign-off. Do not rerun
or overwrite Phase 4. After execution, independently audit the saved
cohort p-values and decisions before considering any public test.

If all gates pass, the supported claim is limited to a conservative screen
with useful power in the designated designs. If any gate fails, archive
the new result without promotion. Do not add cohorts or change the gates
after seeing outcomes.

## Sign-off

- Lead approval of scope, upper-bound gate, power, and availability: **Mark Lai / 2026-11-23**.
- Tester preflight: **PASS at `9602888` / 2026-11-23**.
- Frozen execution inputs: **`9602888`**; formal output: `conservative-tetrad-formal-output/`.
- Pre-execution attestation: this approved protocol and seed manifest were
  committed before any formal cohort was generated or inspected.
- Post-run tester audit: **VALID, all gates passed / 2026-11-23**; see the
  [result closeout](conservative-tetrad-validation-results.md).
