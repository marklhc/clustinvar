# Phase 4: formal validation of the signed cohort tetrad screen

**Status:** lead-approved freeze candidate; not yet run. The statistic and
prototype are frozen. The lead approved the acceptance criteria, seed manifest, and
run configuration on 2026-11-23. The protocol is not frozen for execution until
the methodologist and tester sign-offs in §7 are recorded. Phase 3 was exploratory;
its results motivate this design but do not count toward any Phase 4 gate. Do not tune
the test on either grid.

## 1. Frozen test and scope

For a prespecified cohort of \(J\) independent clusters, the pure-configural null is
\[
H_0:\quad \Sigma_j=\lambda_j\lambda_j^\top+\operatorname{diag}(\psi_j),
\qquad \psi_j\ge0,\quad j=1,\ldots,J.
\]
Loadings, residual variances, means, and scales are free across clusters. A
loading rotation that stays one-factor is a null case. The validation design
uses four indicators and complete iid Gaussian observations within each cluster.

- **Primary:** signed cluster-robust Hotelling \(T^2=J\bar t^\top S^{-1}\bar t\),
  with equal cluster weights and \(S\) the sample covariance of the cluster
  contributions. The identity \(\tau_{1234}+\tau_{1342}=\tau_{1243}\) leaves
  two linearly independent tetrads; keep the prototype's first two,
  \((\tau_{1234},\tau_{1243})\). Compare \((J-2)T^2/[2(J-1)]\) to
  \(F_{2,J-2}\); reject at \(p<.05\). The alternative is two-sided in the
  signed vector; the \(F\) calculation uses the upper tail.
- **Secondary:** average the sign-invariant within-cluster products of
  independent tetrad-vector estimates over disjoint pairings, retaining
  negative observed products. Studentize the cohort mean and use the upper
  tail of \(t_{J-1}\) at .05. Report separately. No combined 5% decision
  without a separately calibrated joint rule.
- **Data used:** for \(n_j\ge5\), take only the first four orthonormal
  Helmert contrasts. The reduction discards \(n_j-4\) observation degrees
  of freedom per cluster: one for the mean and \(n_j-5\) unused contrasts.
  In the frozen ordering only the first five raw rows enter those contrasts;
  larger \(n_j\) does not provide extra contrasts or weight.
- **Source:** [`tetrad-aggregate-prototype.R`](tetrad-aggregate-prototype.R),
  commit `957459f`. The Phase 3 run used base R only, seed `20261123L`,
  and took about 17 s; these are not Phase 4 seeds or a runtime budget.
  The approved environment is R 4.6.2 (2026-10-29), x86_64-pc-linux-gnu,
  reference BLAS 3.10.0
  (`/usr/lib/x86_64-linux-gnu/blas/libblas.so.3.10.0`). `extSoftVersion()`
  reports no separate LAPACK, so R's internal LAPACK is used. RNG kinds are
  Mersenne-Twister / Inversion / Rejection. There are no add-on package
  dependencies. Record `sessionInfo()` and this environment in the run manifest.

This is an **asymptotic Gaussian-design cohort screen for a nonzero mean
tetrad**. The \(F\) reference is a finite-sample approximation, not a
level-.05 guarantee under arbitrary heterogeneity. The asymptotic argument
requires a nondegenerate aggregate covariance and no dominating cluster.
The screen does not locate a departure, rule out cancelling or sparse
departures, or test comprehensive configural goodness-of-fit.

## 2. Phase 3 evidence (not validation)

See the [prototype report](tetrad-aggregate-prototype.md), §§3–9. Across
homogeneous, heterogeneous-loading, heterogeneous-scale, and mixed-sign
nulls, observed rejection rates ranged from .003 to .055. In particular,
scale heterogeneity and small \(J\) could produce substantial conservatism.

| All clusters affected | Signed rejection at \(J=10/25/50/100/500\) |
|---|---|
| W | .022/.048/.067/.097/.423 |
| F50 | .037/.102/.243/.466/.997 |
| D20 | .045/.156/.359/.660/.999 |
| O20 | .083/.362/.771/.981/1.000 |
| O30 | .153/.706/.973/1.000/1.000 |
| H | Near nominal; all population tetrads zero |

The balanced-cancellation study gave signed .032/.047 and product .034/.042
at \(J=25/100\). The \(J=25\) prototype used a 13/12 split with equal
perturbation magnitudes, so it was only approximately balanced. With one
affected cluster, signed rejection was .018–.052 and product .015–.042.

The Phase 3 known-mean, full-data simple-pair oracle ceilings at
\(J=10/25/50/100/500\) were W .208/.361/.567/.822/1.000,
F50 .717/.967/.9995/1.000/1.000, and O30 1.000 throughout (prototype
report §9 and its companion ceiling table). They use \(5J\) observations,
not \(4J\) contrasts, and a specified admissible null, not a proven
least-favorable null. They are benchmarks, not targets or evidence of
attainable power. See also the [Phase 2 power bounds](pure-configural-power-bounds.md).

## 3. Whole-cohort grid

Use \(J\in\{10,25,50,100\}\). Within each design cycle \(n_j\) through
\(5,6,\ldots,10\) by cluster index; use the same size vector in matched
reference arms. Fix all design assignments before sampling and generate
independent whole cohorts within and across cells. A cohort, not a cluster
or contrast, is one Monte Carlo decision. Do not select clusters by
observed fit, contribution, or convergence.

Target approximately 1,900 independent cohorts per primary null cell:
\(\sqrt{.05(.95)/1900}=.005\). Freeze exact counts for all arms before
running. There is no within-cohort resampling, so the plan's \(B\ge399\)
resampling rule does not apply.

### Null cells

Let \(S_0\) use loadings \((.8,.7,.6,.5)\) and residual variances .36.
Cross each row with all \(J\), except that matched references follow their
alternative's grid. The primary size gates apply to rows marked primary.

| Scenario | Construction | Role |
|---|---|---|
| Homogeneous | \(S_0\) throughout | Primary — calibration |
| Heterogeneous loadings | Alternate \(S_0\) and the one-factor covariance with loadings \((.64,.82,.51,.75)\), residual variances .50 | Primary — calibration |
| Heterogeneous scales | \(s_j^2 S_0\); fixed \(s_j\) equally spaced on the log scale from .5 to 2 | Primary — validity |
| Mixed signs | Reverse indicator 1 in alternating \(S_0\) clusters | Primary — calibration |
| Near boundary | In \(S_0\), set \(\psi_{j1}=.01\) or .05 in every cluster, one cell per value | Primary — validity |
| Exact boundary, positive definite | Set \(\psi_{j1}=0\) in every cluster; keep other residual variances at .36 | Primary — validity |
| Exact boundary, singular | Set all entries of \(\psi_j\) to zero with the \(S_0\) loadings; generate directly from a single Gaussian factor without adding jitter | Diagnostic — degeneracy and availability |
| Matched true-null oracle | For every alternative cell, replace each affected covariance by a prespecified admissible one-factor KL projection; keep unaffected covariances, scales, means, and sizes matched | Diagnostic — calibration and size-adjusted power |

Check covariance admissibility and positive definiteness before the run,
except for the intentionally rank-one null. Verify and freeze the matched
null covariances before generating formal cohorts. The matched reference
uses the known simulation design, not a null fitted to the observed cohort.

### Alternative cells

Covariances below are those of the frozen prototype. For the D/O rows,
start from diagonal 1 and off-diagonals .49, with item blocks \(\{1,2\}\)
and \(\{3,4\}\).

| Case | Departure | Coverage |
|---|---|---|
| W | Add .12 to \(\sigma_{12}\) and \(\sigma_{21}\) of \(S_0\) | Weak control |
| F50 | Two unit-variance orthogonal factors; loading rows \(.8(1,.5)/\sqrt{1+.5^2}\) in block 1 and the reverse in block 2; residual variances .36 | Cross-loadings |
| D20 | Add .20 within blocks and .05 across blocks | Dense residual covariance departure |
| O20 | Add .20 within blocks and subtract .10 across blocks | Opposing residual covariances |
| O30 | Add .30 within blocks and subtract .15 across blocks | Strong opposing residual covariances |
| H | \(hh^\top+\operatorname{diag}(-.50,.75,.75,.75)\), \(h=(\sqrt{1.5},.5,.5,.5)\) | Positive definite, inadmissible one-factor representation, all tetrads zero |
| Balanced cancellation | Alternate positive and negative W-type perturbations about \(S_0\); balance the two sign groups' total population tetrads as below | Exact signed cancellation; nonzero cluster tetrads |
| One affected | Only the first cluster uses W or O30; the remainder use \(S_0\) | Sparse endpoint; not a cluster-level test |

Cross W/F50/D20/O20/O30 with all \(J\), affected counts \(\{J,\lfloor
J/2\rfloor,1\}\) (affected clusters first; others \(S_0\)), and common
scales \(s_j=1\) or the heterogeneous scale schedule above. The one-affected
W/O30 rows identify cells already in that crossing, not extra replicates.
Cross H (all affected) and balanced cancellation with all \(J\) and both
scale schedules. For cancellation, start at magnitudes .12, compare the
sign groups' sums of \(s_j^4\), and reduce the magnitude in the group with
the larger sum by the ratio of the smaller to the larger sum. This keeps
the cohort mean tetrad exactly zero also at odd \(J\) and under unequal scales.
Verify the population tetrad and positive-definiteness conditions before freezing.

## 4. Reporting and failure rules

- \(J<3\) is an input error; \(n_j<5\) is also outside the design. Audit
  these preconditions separately, not as cohort rejection outcomes.
- A singular or ill-conditioned signed covariance that the frozen `solve()`
  cannot invert gives `NA` and counts as `failed_signed`. Do not regularize,
  retry with fewer clusters, or introduce an unapproved conditioning cutoff.
- Zero product variance gives `NA` and counts as `failed_product`. Treat
  nonfinite/unavailable results as failures for the relevant statistic.
  Report failures, including generation errors if any, without silently
  dropping or replacing cohorts. Audit the rank-one stress cell for
  numerical artifacts; a finite return alone does not establish validity.
- For both statistics and every cell report attempted, available, failed,
  and rejected counts. Give rejection rates among available cohorts and
  operational rates (rejections divided by all attempted cohorts); an
  unavailable result is not a scientific non-rejection. Report binomial
  Monte Carlo intervals, plus signed max-share as a domination diagnostic,
  not as an effective cohort size. Report elapsed time and hardware.
- For alternatives report power at the frozen reference and, separately,
  diagnostic size-adjusted power. Use the lower .05 tail of available
  nominal p-values in an independent matched-null calibration arm to
  estimate the cutoff for each statistic. Report the achieved rejection
  rate on a separate matched-null audit arm and power on independent
  alternative cohorts; report conditional and operational denominators.
  Flag uncertainty from the estimated cutoff and report when the diagnostic
  is unavailable. This diagnostic neither changes the public reference nor
  rescues a failed size gate.

## 5. Acceptance criteria (lead-approved 2026-11-23)

Approved by the lead on 2026-11-23; freeze the gate logic before formal output.
The primary gates concern the signed screen. Secondary results are descriptive
unless separately prespecified and approved.

| Gate | Prespecification |
|---|---|
| Size, core null cells | Core cells are homogeneous, heterogeneous loadings, and mixed signs. At \(J\in\{25,50,100\}\), the conditional rejection rate must lie in **\([.03,.07]\)**. Report the two-sided 95% Clopper–Pearson interval; the gate uses the point estimate. At \(J=10\), core cells are gated on validity only (conditional rate \(\le.07\)) and reported, because the finite-sample \(F\) approximation is known to be conservative there. Also report operational size. Gate cellwise; no averaging over \(J\) or scenarios. |
| Size, stress null cells | Heterogeneous scales, near-boundary \(\psi_{j1}\in\{.01,.05\}\), and exact-boundary positive-definite cells are gated on validity only: conditional rate \(\le.07\) at every \(J\). Conservatism below .03 is reported and restricts the claim; it is not a validity failure. The exact-boundary singular cell is a diagnostic with no .05 target. |
| Operational power | Coherent, all-affected, common-scale cells: O30 at \(J=25\) **\(\ge.65\)**; O20 at \(J=50\) **\(\ge.70\)**; D20 at \(J=100\) **\(\ge.60\)**; F50 at \(J=100\) **\(\ge.40\)**; O30 at \(J=50\) **\(\ge.90\)**. Pass if the operational point estimate reaches the threshold; report the two-sided 95% Wilson interval. W is reported, not gated: the frozen \(+.12\) alternative is tetrad-weak and needs about \(J=500\) for .42. |
| Availability | **\(\ge.995\)** available for every non-singular primary and alternative cell, separately for the signed and product statistics. The exact-boundary singular cell is reported with no minimum. Report attempted, available, and failed counts for every cell. |
| Failure rate | **\(\le.005\)** failed for every non-singular primary and alternative cell. Adjudicate generation errors separately from test failures; never count them as non-rejections. Report the singular stress cell and exclude it from the failure gate. |
| Runtime | Benchmark on a 10% cell subset on the approved host (4 threads) and extrapolate. Budget the full grid at **\(\le2\) CPU-hours and \(\le60\) min wall-clock**, including generation, matched-oracle projections, and reporting. The drafting host measured 0.081 s per 1,900-cohort cell at \(J=10\) and 0.248 s at \(J=100\). No per-cohort model fits or resampling. |

H and other zero-tetrad violations are scope limitations, not power failures.
Exact cancellation of nonzero tetrads is a signed-screen limitation; the
product need not have useful power there. Neither cancellation nor the
single-affected endpoint is evidence for cluster-level detection.

## 6. Seeds, execution, and integration

**Seed manifest (lead-approved 2026-11-23).** Master seed `20261124L`,
deliberately different from the exploratory `20261123L`. In the frozen cell
order, draw one seed per cell once with
`set.seed(20261124L); sample.int(.Machine$integer.max, n_cells)` and record the
resulting vector verbatim in the run manifest. The null, matched calibration,
matched audit, and alternative arms are distinct cells in that fixed order, so their
seeds are nonoverlapping. Use independent Gaussian draws for all clusters and
cohorts. Matched means matched design, not reused observations. Record exact
replicate counts, the full prototype hash
`957459fde598c988c48e23b37a4ecb762a8ba4f9`, and the formal driver and
design manifest commit/hash. The formal driver must use the frozen statistic
and keep formal output separate from the Phase 3 output. No changes to the
frozen code, driver, or design after freeze without a documented amendment
and re-freeze; do not reuse inspected outputs as independent validation.

Promote the signed screen only if the approved size and power gates and
operational criteria pass. If size passes in core cells at \(J\ge25\) but is
conservative in stress cells, promote the screen with an explicit restriction to the
tested cohort compositions (bounded scale heterogeneity, \(J\ge25\) for a calibration
claim) and report the conservatism. If only the tetrad test passes, name and document
it as a tetrad screen, not a pure-configural omnibus. If no candidate passes,
land the archival and methodological findings without a public test.
Re-check current `master` before integration and land only claims and code
supported by the frozen validation. Make no public validation claim before
the formal run.

## 7. Freeze checklist and sign-off

- [x] Statistic, weights, references, alpha, and separate secondary reporting.
- [x] Cohort grid, exact counts, nulls, alternatives, and matched-oracle design.
- [x] Failure rules, reporting denominators, and acceptance criteria.
- [x] Cell seed manifest, software environment, and statistic/driver commits.
- [ ] Methodologist design approval: **[PENDING — protocol review required before the formal run]**.
- [ ] Tester run and audit approval: **[PENDING — post-run audit]**.
- [x] Lead approval: **Mark Lai / 2026-11-23**; protocol commit: **recorded at execution from the commit that first contains this approved protocol**.
- [x] Before execution, attest: “This approved protocol was committed before
      any formal validation output was generated or seen.”

The protocol is lead-approved and committed, but it is **not frozen for execution**
until the methodologist design approval and the tester run/audit approval are
recorded. Those sign-offs are attestations by the named reviewers, not edits to the
approved design; if either review requires a design change, amend and re-freeze before
running.
