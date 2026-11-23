# Phase 4: formal validation of the signed cohort tetrad screen

**Status:** lead-approved design, amendment required before execution. The
methodologist reviewed this protocol and returned **PASS WITH CHANGES** on
2026-11-23. Lead decisions recorded below retain the point-estimate gates,
keep matched-audit results diagnostic, and treat the rank-one cell as
structurally unavailable. The cell manifest, driver, and matched references
are prepared for tester preflight and final methodologist sign-off.
No formal validation has been run. Phase 3 was
exploratory; its results motivate this design but do not count toward any
Phase 4 gate. Do not tune the test on either grid.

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
  (`/usr/lib/x86_64-linux-gnu/blas/libblas.so.3.10.0`) and reference LAPACK
  3.10.0 (`/usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.10.0`), as
  recorded by `sessionInfo()`. RNG kinds are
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
| Exact boundary, singular | Set all entries of \(\psi_j\) to zero with the \(S_0\) loadings; generate directly from a single Gaussian factor without adding jitter | Diagnostic — structurally unavailable; excluded from gates |
| Matched true-null oracle | For every alternative cell, replace each affected covariance by a prespecified admissible one-factor KL projection; keep unaffected covariances, scales, means, and sizes matched | Diagnostic — calibration and size-adjusted power |

Check covariance admissibility and positive definiteness before the run,
except for the intentionally rank-one null. Freeze the deterministic
projection starts, optimizer settings, selected parameters, and admissibility
checks. Accept each projection only as a **verified admissible approximate
KL reference**, not a certified minimizer or least-favorable null. Project
the unscaled covariance, then apply the same \(s_j^2\) to both arms.
The matched reference uses the known simulation design, not a null fitted
to the observed cohort.

`phase4-null-references.txt` stores the matrices and witnesses as exact
hexadecimal doubles. For each distinct unscaled target, use the prototype's
12 starts and box bounds (`loading` in \([-2,2]\), `psi` in \([10^{-6},5]\))
with base R's default L-BFGS-B settings. Select the lowest finite KL value
among converged nonsentinel fits; break ties by the first start. Abort
preparation if no such fit exists or if the stored witness, KL, or positive
definiteness check fails. Both matched arms use the same stored references.

The crossing defines 440 cells: 28 primary null cells, 4 singular-null
diagnostics, 136 alternative cells, and 272 matched-null cells (one
calibration and one independent audit cell per alternative). Use exactly
1,900 attempted cohorts per cell (836,000 total). The presampling
`phase4-design-manifest.R` generates `phase4-cell-manifest.csv`: nulls in
listed scenario order then ascending \(J\), singular diagnostics in ascending
\(J\), alternatives in scenario/\(J\)/affected-count/scale order, then each
alternative's calibration and audit arms. It records scenario, arm, \(J\),
affected count, scale schedule and placement, matched covariance ID, attempt
count, and per-cell seed. This manifest is authoritative if prose ordering is
ambiguous. The separate formal driver and manifest generator must be committed
and pass tester preflight before execution. Direct Gaussian contrast generation
validates the specified contrast design, not raw-data preprocessing or use of
the extra observations at \(n_j>5\).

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
Because affected clusters are first, the heterogeneous-scale schedule places
departures in the smallest-scale clusters; this grid does not isolate affected
fraction from placement.
Cross H (all affected) and balanced cancellation with all \(J\) and both
scale schedules. For cancellation, assign positive signs to odd cluster
indices and negative signs to even indices. Start at magnitudes .12; compare
the sign groups' sums of \(s_j^4\), and reduce the magnitude in the group
with the larger sum by the ratio of the smaller to the larger sum. This keeps
the cohort mean tetrad exactly zero also at odd \(J\) and under unequal scales.
Before sampling, verify nonzero cluster tetrads and a scale-relative zero
cohort sum. Positive definiteness follows from \(\lambda_{\min}(S_0)\ge .36\)
and perturbation operator norm at most .12, before scaling; verify numerically
for every frozen cell as well.

## 4. Reporting and failure rules

- \(J<3\) is an input error; \(n_j<5\) is also outside the design. Audit
  these preconditions separately, not as cohort rejection outcomes.
- Define \(N\) as attempted cohorts, \(A\) as cohorts with an available
  decision, and \(R\) as rejections, separately for each statistic. Report
  \(R/A\) conditional rates and \(R/N\) operational rates for every cell.
  If \(A=0\), the conditional rate and interval are unavailable, never
  zero. The structural cell's \(R/N=0\) describes no available rejections,
  not size or evidence of calibration.
- A singular or ill-conditioned signed covariance that the frozen `solve()`
  cannot invert gives `NA` and counts as `failed_signed`. Do not regularize,
  retry with fewer clusters, or introduce an unapproved conditioning cutoff.
- Zero product variance gives `NA` and counts as `failed_product`. Treat
  nonfinite/unavailable results as failures for the relevant statistic.
  Report failures without silently dropping or replacing cohorts. A DGP or
  driver defect invalidates the affected run; it is not absorbed into the
  allowed test-failure fraction.
- In the singular rank-one diagnostic, draw four independent standard-normal
  latent contrasts per cluster and set each contrast row to \(z_r\lambda^\top\),
  without jitter. Both statistics are structurally unavailable because their
  tetrad contributions and studentizing variances are zero in real arithmetic.
  Report any finite return from the unmodified routines separately as a
  roundoff artifact, never as an available decision or rejection. Exclude
  this diagnostic from availability and failure gates.
- For null rates report two-sided 95% Clopper–Pearson intervals for both
  denominators; for alternative rates report two-sided 95% Wilson intervals
  for both denominators. Gates use unrounded point estimates, not interval
  limits. Report signed max-share as a domination diagnostic, not as an
  effective cohort size. Report elapsed time and hardware.
- For alternatives report power at the frozen reference and, separately,
  diagnostic size-adjusted power. Use the lower .05 tail of available
  nominal p-values in an independent matched-null calibration arm to
  estimate the cutoff for each statistic. For \(M\) available calibration
  p-values, use \(c=p_{(\lfloor .05(M+1)\rfloor)}\), reject at \(p<c\),
  and do not randomize ties. Require \(M\ge1{,}800\); otherwise the
diagnostic is unavailable. On the independent audit arm report rejection at
both .05 and \(c\); on independent alternatives report power at both. For
rates at \(c\), intervals are conditional on the realized cutoff. Also
propagate a two-sided 95% null order-statistic interval for the .05 quantile
into a power sensitivity range: with \(M\) calibration values, use
\([p_{(\max(1,\mathrm{qbinom}(.025,M,.05)))}},
p_{(\min(M,\mathrm{qbinom}(.975,M,.05)+1))}]\), with endpoint indices
clipped to \([1,M]\). Report ties and do not randomize them. Do not retune
from the audit. Matched-audit results remain diagnostic: flag nominal
conditional rejection above .07, report it as a limitation, and do not
use it to block promotion independently or override a primary size gate.

## 5. Acceptance criteria (lead-approved 2026-11-23)

Approved by the lead on 2026-11-23; freeze the gate logic before formal output.
The primary gates concern the signed screen. Secondary results are descriptive
unless separately prespecified and approved.

| Gate | Prespecification |
|---|---|
| Size, core null cells | Core cells are homogeneous, heterogeneous loadings, and mixed signs. At \(J\in\{25,50,100\}\), the conditional rejection rate must lie in **\([.03,.07]\)**. Report the two-sided 95% Clopper–Pearson interval; the gate uses the point estimate. At \(J=10\), core cells are gated on validity only (conditional rate \(\le.07\)) and reported, because the finite-sample \(F\) approximation is known to be conservative there. Also report operational size. Gate cellwise; no averaging over \(J\) or scenarios. |
| Size, stress null cells | Heterogeneous scales, near-boundary \(\psi_{j1}\in\{.01,.05\}\), and exact-boundary positive-definite cells are gated on validity only: conditional rate \(\le.07\) at every \(J\). Conservatism below .03 is reported and restricts the claim; it is not a validity failure. The exact-boundary singular cell is a diagnostic with no .05 target. |
| Operational power | Coherent, all-affected, common-scale cells: O30 at \(J=25\) **\(\ge.65\)**; O20 at \(J=50\) **\(\ge.70\)**; D20 at \(J=100\) **\(\ge.60\)**; F50 at \(J=100\) **\(\ge.40\)**; O30 at \(J=50\) **\(\ge.90\)**. Pass if the operational point estimate reaches the threshold; report the two-sided 95% Wilson interval. W is reported, not gated: the frozen \(+.12\) alternative is tetrad-weak and needs about \(J=500\) for .42. |
| Availability | **\(\ge.995\)** available for every non-singular primary and alternative cell, separately for signed and product statistics; equivalently, total unavailability \( (N-A)/N\le.005\). Product availability is a promotion gate even though product rejection performance is descriptive. The rank-one singular cell is structurally unavailable and excluded. |
| Failure rate | **\(\le.005\)** test failures among attempted cohorts in every non-singular primary and alternative cell. DGP/driver defects invalidate the affected run. Report the singular diagnostic separately. |
| Runtime | Benchmark on a separately seeded 10% cell subset, spanning \(J\) and driver paths, not on an inspected formal-run subset. Budget the full grid at **\(\le2\) summed CPU-hours and \(\le60\) min wall-clock**, including projections, generation, statistics, and reporting. Record actual elapsed time and extrapolation. No per-cohort model fits or resampling. |

H and other zero-tetrad violations are scope limitations, not power failures.
Exact cancellation of nonzero tetrads is a signed-screen limitation; the
product need not have useful power there. Neither cancellation nor the
single-affected endpoint is evidence for cluster-level detection.

## 6. Seeds, execution, and integration

**Seed plan (lead-approved 2026-11-23; vector in committed manifest).**
Master seed `20261124L`, deliberately different from the exploratory
`20261123L`. Set `RNGkind("Mersenne-Twister", "Inversion", "Rejection")`
before drawing seeds. In the committed cell order, draw one seed per cell
once with `set.seed(20261124L); sample.int(.Machine$integer.max, n_cells)`;
the resulting vector is recorded in `phase4-cell-manifest.csv`. Reset to the
assigned seed for each cell. Freeze within-cell draw order and batching.
Distinct scalar seeds provide reproducibility but are not claimed to be
mathematically nonoverlapping streams. Use independent Gaussian draws for all
clusters and cohorts. Matched means matched design, not reused observations.
Record exact replicate counts, the full prototype hash
`957459fde598c988c48e23b37a4ecb762a8ba4f9`, and the formal driver and
design manifest commit/hash. The formal driver must use the frozen statistic
and keep formal output separate from the Phase 3 output. No changes to the
frozen code, driver, or design after freeze without a documented amendment
and re-freeze; do not reuse inspected outputs as independent validation.

Run from the study repository root. `Rscript --vanilla
data-raw/phase4-validation.R verify` checks the frozen inputs and reporting
with deterministic fake p-values. The driver evaluates only selected
definitions from the checksum-pinned prototype; it does not execute the
exploratory runs. Generate each cell in one 1,900-cohort batch, in ascending
cluster order, with the frozen simulator's draw order. Execute sequentially.
`benchmark` selects 44 cells in advance and uses benchmark-only seeds from
`20261125L`; it uses the formal output writer in a temporary directory
that is removed afterward. On the Intel Xeon w7-2595X, projection
preparation took 1.60 s, the 44-cell workload took 6.31 s elapsed,
and the complete benchmark took 8.35 s. Adding nine times the 44-cell
workload to the complete benchmark projects 65.12 s elapsed and 64.39
summed CPU seconds, below both budgets. Formal timing includes input
verification and metadata writes, excluding only the timing footer.

Only after tester preflight and final methodologist sign-off, run
`Rscript --vanilla data-raw/phase4-validation.R formal --reviewed-freeze`.
The driver refuses an existing formal output directory and aborts on DGP
or driver errors. It writes cell rates, gate decisions, cohort p-values,
input snapshots, and run metadata separately from the exploratory outputs.
Metadata includes the CPU model, frozen prototype commit, and hashes of
the driver, protocol, manifest, manifest generator, and reference inputs.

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
- [x] Row-per-cell manifest, exact seed vector, driver, and matched references prepared.
- [ ] Tester preflight passed before execution.
  Initial verdict: **PASS WITH CHANGES** at `eedb229`; corrected the four
  heterogeneous-scale labels without changing seeds or order, and updated
  timing and provenance. Targeted recheck pending.
- [x] Methodologist protocol review: **PASS WITH CHANGES / 2026-11-23**;
      required amendments listed in this protocol.
- [ ] Final methodologist sign-off on the amended protocol and frozen inputs.
- [ ] Tester post-run audit: **PENDING — required after execution and before promotion**.
- [x] Lead approval: **Mark Lai / 2026-11-23**; approved decisions and amendments are recorded in the research-branch commits.
- [ ] Before execution, attest: “This approved protocol was committed before
      any formal validation output was generated or seen.”

The lead retained the point-estimate gates, diagnostic-only matched audit, and
structural-unavailability convention for rank-one. The methodologist's review
requires the manifest, driver, and tester preflight before execution; this review
is not final sign-off. Post-run tester audit is required before promotion, not
before running. Any design change requires an amended, re-frozen protocol before
formal output is generated.
