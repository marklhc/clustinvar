# Retrospective: regularized (direct EB) cluster fit for small-cluster configural inference

**Status:** closed 2026-11-23. Frozen formal validation completed
2026-11-22T02:33:12Z after 71 h 04 m on 52 threads; zero errors.

**Verdict.** Can a small cluster's one-factor (configural) covariance
structure be tested by borrowing a covariance target from well-observed donor
clusters — as a direct empirical-Bayes transformed ML discrepancy
(`direct_eb_ml`) or as the original residual quadratic form calibrated under a
borrowed fit (`original_Q_fit`) — with a conditional bootstrap as the
reference? The frozen formal validation (B = 399; 2,000 eligible donor targets
per regime; 10,000 focal outcomes per main cell; nominal alpha = .05;
prespecified cellwise size band [.03, .07]) rejects both arms: all eight null
cells reject at 19.65%–27.01% (`direct_eb_ml`) and 17.45%–25.84%
(`original_Q_fit`) against nominal 5%, and the prespecified
residual-covariance alternative rejects at .2291/.2332 and .2170/.2031 —
statistically indistinguishable from the null cells. The bootstrap machinery
was mechanically flawless (100% availability, zero bootstrap failures, zero
unresolved outcomes), so the failure is inherent to the estimand, the
statistic, and the small-n reference, not an execution artifact. The study is
closed as failed; the successor project tests pure configural fit by
aggregating evidence across clusters, with no donor borrowing.

## What was asked

The estimand is the focal one-factor CFA null for a cluster of n_f = 5
observations (nu = 4), four indicators, complete normal data — does the focal
population covariance lie in the one-factor family Sigma = lambda lambda' +
diag(psi)? With 4 degrees of freedom for 10 unique covariance elements, the
focal cluster alone cannot estimate or test this structure.

Donor borrowing was attractive because 24 donor clusters (each n_d = 40)
supply a stable leave-one-out target T and a data-driven shrinkage
rho = m/(nu + m) from a donor-only MML-EB precision estimate — donors inform
the reference without entering the focal likelihood — and because
transforming the focal covariance toward the target, H = (1 − rho) S + rho T,
was expected to regularize the fit (keeping it off the residual-variance
boundary) where the raw quadratic is degenerate. The frozen design compares
H(theta) = (1 − rho) Sigma(theta) + rho T against H, reports Q = nu · F_a, and
calibrates with a conditional bootstrap that reapplies the transformation and
refits under the fitted null; `original_Q_fit` bootstraps the original
residual quadratic under its own borrowed fit.

## What was tried

Six arms in chronological order; every arm remained anti-conservative or
powerless at small n.

1. **Analytic prototype statistics (asymptotic chi-square(2) reference)** —
   pooled-weight plug-in, donor-Gamma studentization, unweighted least
   squares, oracle-weighted quadratics. Initial null-size pilot (24 cells ×
   100 paired replications): pooled-weight eligible rejection 40–56% at
   n = 5. *Could fix:* nothing — the reference was already wrong.
2. **Small-n distortion diagnostics** — three starts, 50 paired replications
   per cell. Multi-start improved pooled-weight n = 5 convergence (78% → 82%,
   heterogeneous donors; 66% → 86%, homogeneous) but eligible rejection stayed
   at 39–63%; the eligible 95th-percentile statistic ranged from about 151,000
   to 1.15 million versus the cutoff 5.99. *Could fix:* convergence, not
   calibration.
3. **Optimizer formulations and boundary behaviour** — BFGS, broad-box
   L-BFGS-B, and an imposed residual floor (0.001 × max diagonal variance).
   L-BFGS-B reported 100% convergence but most solutions were boundary and
   ineligible; the floor was active in 67–83% of n = 5 fits. Structurally,
   with two zero residual variances the natural Jacobian can retain full rank
   eight while the projected residual covariance has rank one. *Could fix:*
   nothing at n = 5.
4. **Truth-space decomposition** — 1,000 oracle draws plus the full
   basis × Gamma × residual-centering grid. The oracle statistic (true basis,
   true Gamma) is near nominal (7.5% at n = 5; 95th percentile 7.64 vs 5.99),
   while the fully fitted plug-in statistic had 95th percentiles of
   32,600–152,900 and 47–48% rejection: plug-in studentization of a covariance
   estimated from n = 5 produces a heavy tail that no basis choice removes.
5. **Mixed-size borrowing and studentizers** — 12 donor populations of 90
   clusters each (n = 80) supplying the target for five small focal clusters.
   Donor-Gamma studentization was a strong counterexample: under valid
   one-factor ×2 scaling it rejected at 55%/52% at n = 20/100 (projected
   Gamma scales as c², so donor studentization has no chi-square limit under
   scaling); under ×0.5 it rejected at 0%. *Ruled out:* donor-Gamma with an
   ordinary chi-square reference; oracle-Gamma and objective statistics
   suppressed the tail but had no sensitivity at n = 5.
6. **Objective-only multi-anchor fit, ablations, correction screens, MML-EB,
   and direct EB covariance ML** — the objective pilot added a multi-anchor
   covariance-closure search for sign-equivalent branches. Ablations (32 outer
   cases; 10 targets × 5 focal profiles) showed that residual-parameter
   estimation, not loading error, drives the plug-in reference's narrowing
   (magnitude-only hybrid mean Q 0.24–0.31 versus oracle 0.73–0.89). A
   held-out calibration screen (288 cases, B = 99) with fixed 2.2× residual
   inflation cut rejection from 43.1% (raw) to 16.3% (inflated) — still badly
   anti-conservative — and support-aware (5% fraction cutoff) and donor-prior
   (0.20-ratio) rules failed to improve oracle proximity. The MML-EB screen
   (B = 199, 20 targets per design) showed EB projection moved the bootstrap Q
   95th percentile closer to the oracle in most scenarios but inflated the
   true-zero item's residual squared error to about 0.13 in the boundary
   profile (versus 0.003–0.011 for raw). *Could fix:* mechanism, not size or
   power. The direct EB-covariance ML fitter and `original_Q_fit` then went to
   formal validation, preceded by the B = 199 screen: boundary solutions in
   60–85% of draws even under interior truth, `m = infinity` on 7 of 20
   homogeneous targets (direct test structurally unavailable), and the `Q_R`
   comparator mostly unavailable.

Also considered and rejected: Gemini's donor-projection F and sphericity
tests — they test conformity to the donor population, not configural fit, and
aggregating donor conformity would not convert it into a configural-fit test.

## Formal validation result

Frozen design: homogeneous donors (lambda_a = (.80, .70, .60, .50)),
heterogeneous donors (12 × lambda_a + 12 × lambda_b = (.64, .82, .51, .75)),
psi = .36; five focal profiles — interior null, heterogeneous-loadings null,
boundary null (psi_1 = 0), scale-shift null (×1.8), residual-covariance
alternative (Sigma[1,2] += .12; tetrad departure .036). B = 399, plus-one
p-values (minimum p = 1/400). Run 2026-11-19 to 2026-11-22: bank 12.5 min
(5,025 attempts → 4,000 eligible), main panel 36 h 22 m, fixed panel 34 h 25
m, combiner 4.4 min; total 71 h 04 m; about 3.23×10⁸ optimizer fits — 1,600
per (target, profile, replicate) pair; the protocol's planning formula
(2 + 2B) undercounted by 2× (measured traffic 4 + 4B).

| donor design | focal profile | direct_eb_ml | original_Q_fit |
|---|---|---|---|
| heterogeneous | boundary_null | .2627 | .2551 |
| homogeneous | boundary_null | .2701 | .2584 |
| heterogeneous | heterogeneous_focal_null | .2077 | .1956 |
| homogeneous | heterogeneous_focal_null | .1965 | .1745 |
| heterogeneous | interior_null | .2194 | .2033 |
| homogeneous | interior_null | .2102 | .1850 |
| heterogeneous | scale_shift_null | .2224 | .1978 |
| homogeneous | scale_shift_null | .2220 | .1808 |
| heterogeneous | residual_covariance_alternative | .2291 | .2170 |
| homogeneous | residual_covariance_alternative | .2332 | .2031 |

All ten cells lie far outside the [.03, .07] band. The eight null cells reject
at 19.65%–27.01% (`direct_eb_ml`) and 17.45%–25.84% (`original_Q_fit`) —
roughly 3.5–5.4× nominal — with `boundary_null` worst in both designs.
`direct_eb_ml` is more liberal in all ten cells, by +0.76 to +4.12 pp (every
paired 95% CI strictly positive).

**Power.** The prespecified alternative rejects at .2291/.2332
(`direct_eb_ml`) and .2170/.2031 (`original_Q_fit`) — statistically
indistinguishable from the null cells. The fixed panel (12 rho-tercile-stratified
targets; 2,000 null / 500 alternative replicates) gives the same-target
contrast (alternative minus the same target's mean across the four null
profiles): **+0.0068** (range [−0.0298, +0.0351], SD 0.021 across the 24
target-design contrasts) and **+0.0029** (range [−0.0265, +0.0227], SD 0.018).
A matched interior-null reference (pooled 5th-percentile cutoff) gives
true-null rejection of 4.53% / 4.90% and per-target AUC of .4770 / .4786 —
near-5% calibration by construction, but AUC below .5 means no discrimination.
(The planning conversation recorded 4.50% / 4.73% and AUC .477 / .479; the
small differences are a quantile/tie convention.)

**Diagnostics.** Boundary solutions in 74.1–77.7% of main outcomes, including
under interior truth; bootstrap retries concentrated in the scale-shift cells;
tied-accepted rate ≤ 1.1%; mean bootstrap failure rate 0. Availability was
**100% in every cell** (10,000/10,000 main; 2,000/2,000 and 500/500 fixed):
zero unresolved outcomes, zero bootstrap failures, zero errors — the
distortion is not a bootstrap-budget or refit-failure artifact.

## Why it failed

**(a) The conditional bootstrap does not fix the null distribution when the
focal fit is boundary-heavy and the covariance is estimated from n ≈ 5.** The
bootstrap resamples under the fitted null; its reference is the distribution of
Q *at the fitted covariance*, not at the population covariance. With nu = 4
estimating 10 parameters, the fitted null is a boundary estimate (74–78% of
fits) of a nearly degenerate 10-dimensional covariance. A conditional plug-in
bootstrap recovers the null distribution only when the plug-in null is a
consistent, interior estimate; here it is neither.

**(b) Borrowing a donor target changes the estimand and the null
distribution.** The test compares H = (1 − rho) S + rho T against
H(theta) = (1 − rho) Sigma(theta) + rho T: the null is that the *shrunken*
covariance lies in the *shrunken* model — a different hypothesis from
"Sigma is one-factor" — and its null distribution depends on T, on m (hence
rho), and on the focal population's scale. The scale-shift null (a valid ×1.8
one-factor covariance) and the donor-Gamma scaling counterexample (×2 scaling
breaks donor studentization; ×0.5 suppresses it to 0%) show the null is not
invariant under the heterogeneity the donor panel was supposed to absorb.

**(c) The discrepancy statistic has a nonstandard null distribution that is
not recoverable by rescaling a bootstrap.** The ablations show the plug-in
reference is systematically narrower than the true reference (magnitude-only
mean Q 0.24 versus oracle 0.73), and the tail is not a location/scale image of
the true null: the best development-fixed scalar correction (2.2× inflation)
reduced rejection from 43.1% to 16.3% on an independent screen. Rescaling a
bootstrap rescales the wrong object.

**(d) Power is bounded above by the Neyman–Pearson ceiling, which is far below
useful.** For the frozen alternative, the KL projection onto the one-factor
family gives 2KL = 0.013271 (df = 2); the asymptotic noncentral chi-square
ceilings are:

| | n = 5 | n = 10 | n = 15 | n = 20 |
|---|---|---|---|---|
| Individual cluster | 5.50% | 6.01% | 6.53% | 7.05% |
| Cohort J = 10, all J affected | 6.35% | 7.88% | 9.59% | 11.47% |
| Cohort J = 25, all J affected | 7.13% | 9.76% | 12.87% | 16.47% |
| Cohort J = 50, all J affected | 8.10% | 12.23% | 17.42% | 23.56% |
| Cohort J = 100, all J affected | 9.62% | 16.44% | 25.37% | 35.93% |

If only one cluster in a cohort of J is affected, the ceiling is about 5% at
every n and J (the archived table gives 5.50–7.05% across n). The planning
conversation recorded approximate individual-cluster ceilings of about 8%
(n = 5) and 13% (n = 20); the archived recomputation (5.50% and 7.05%) is the
tighter bound. Both refute the frozen +.12 alternative as detectable at
individual-cluster scale; exact finite-sample ceilings were not archived. The measured alternative rejection rate (about .23) is a product of the
17–27% null inflation: the same-target contrast shows the increment over
the null is about zero, exactly as a near-zero ceiling increment
(5.5–7.05% against a 5% null) predicts.

## What this means for the pure configural problem

- **Aggregation is the right move.** Pooling evidence across clusters is the
  only lever that changes the information budget: the cohort ceiling rises
  with J (up to 35.93% at J = 100, n = 20, all J affected), while no
  calibration can rescue a single n = 5 cluster.
- **Donor borrowing is out.** It changes the estimand (a null about a shrunken
  covariance, not about Sigma) and the null distribution (depends on T, m, and
  scale), and the 100%-availability / zero-failure / 17–27%-size combination
  proves the defect is structural, not mechanical.
- **The next gate is the NP ceiling for cohort-level alternatives.** Before
  building the aggregation test, compute the NP ceiling for the intended
  cohort alternative and cohort size; if it is below useful, redesign the
  alternative or the cohort first.
- **Tetrad-only aggregation tests configural implications, not comprehensive
  fit.** One-factor tetrad zeroes are necessary but not sufficient for the
  one-factor covariance family; a test built on tetrads certifies only those
  implications.
- **The zero-tetrad / inadmissible-uniqueness blind spot must be handled
  separately.** Clusters whose observed covariance already satisfies the
  tetrads exactly, or with near-zero (inadmissible) uniquenesses, carry no —
  or distorted — tetrad information and need explicit, separate accounting.
- **A loading rotation within the one-factor family is a null case and must
  not be counted as a violation.** A rotation that keeps the covariance inside
  the one-factor family is still a configural fit; the aggregated test must be
  invariant to within-family rotations.

## What would have changed the conclusion

Nothing short of a different estimand and statistic would have:

- **The donor-projection F or sphericity reference** — tests conformity to the
  donor population, not configural fit; aggregation would not convert donor
  conformity into configural fit.
- **Swain or other finite-sample chi-square corrections** — correct a
  reference that is qualitatively wrong here; the 3.5–5.4× nominal distortion
  and the nonstandard null cannot be fixed by rescaling a chi-square.
- **More bootstrap draws (B = 399 → 999)** — B controls bootstrap tail MCSE
  (~.011 at 399), not the null distribution; with 100% availability and zero
  failures already, it would change nothing.
- **Larger B or more targets/replications** — precision does not fix bias;
  every null cell missed the prespecified band by 12–22 pp, and the contrast
  mean was +0.007 against an MCSE of about 0.025.
- **A better optimizer or more starts** — the formal run had 100%
  availability; the boundary behaviour is a property of the estimate (74–78%
  boundary even under interior truth), not a numerical artifact.

## Reproduction

`reproduction/reproduce-archive-tables.R` regenerates the headline tables from
the archived summary CSVs:

```
Rscript reproduce-archive-tables.R [path-to-archived-data-raw]
```

(defaults to the current directory; writes `reproduction-output/` next to the
data directory; no optimizer fits, no RNG; about 4 seconds). It checks:

1. **Main-panel size table** — recomputes each cell's rate as
   `definite_reject / attempted` and asserts agreement with the archived
   target-block means (< 1e-12) and with the ten `direct_eb_ml` rates to four
   decimals.
2. **Fixed-panel contrast** — per target (alternative minus the same target's
   four-null mean); asserts the means equal +0.0068 / +0.0029 within 1e-4 and
   writes the per-target range and SD.
3. **Matched interior-null ROC** — 5th-percentile pooled interior-null cutoff
   (design-level empirical 5%, strict inequality), true-null rates (4.53% /
   4.90%), and per-target AUC (.4770 / .4786).
4. **Neyman–Pearson ceiling** — deterministic 9-start L-BFGS-B KL projection
   of the frozen alternative onto the one-factor family (2KL = 0.013271,
   df = 2), then asymptotic noncentral chi-square power (df = 2J,
   ncp = J·n·2KL) across n ∈ {5, 10, 15, 20}, J ∈ {1, 10, 25, 50, 100},
   including the one-affected-in-cohort column.

Caveats: the formal run itself is not reproducible from the archive
(~3.23×10⁸ fits, 71 h on 52 threads; only the reported summaries are
archived). The matched-null true-null rates in `reproduction-output/` (4.53% /
4.90%) differ from the planning conversation's 4.50% / 4.73% by a quantile/tie
convention, not a different result. The NP ceilings are asymptotic; exact
finite-sample ceilings were not archived.

## Addendum (2026-11-23): correction to the power-ceiling table

The table under "(d) Power is bounded above by the Neyman–Pearson ceiling"
reports the **composite likelihood-ratio approximation** with df = 2, not the
Neyman–Pearson ceiling. A later audit showed that df = 2 is the asymptotic
reference for the interior composite LR test (10 covariance elements minus 8 free
one-factor parameters), and that it is neither exact fixed-alternative power nor an
upper bound.

The exact finite-sample Neyman–Pearson ceiling for the simple pair, using the least
favorable admissible one-factor null found by KL projection
(`2KL = 0.013271`) and the exact weighted-chi-square law, is:

| | n = 5 | n = 10 | n = 15 | n = 20 |
|---|---|---|---|---|
| Individual cluster, full data (m = n) | 8.5% | 10.3% | 11.8% | 13.1% |
| Individual cluster, centered contrasts (m = n − 1) | 8.2% | 9.9% | 11.5% | 12.8% |

These are 3.0–6.0 percentage points **higher** than the df = 2 values above,
so the archived recomputation was **not** the tighter bound it was described as.
The correction does not change any conclusion: the frozen +.12 alternative remains
far below useful power at individual-cluster scale, aggregation remains the only
lever, and the archived df = 2 cohort numbers should be read as a local-alternative
approximation, not as bounds. The successor project's
`data-raw/pure-configural-power-bounds.md` gives the full prespecified grid.

**Decisive cross-check.** The formal EB validation rejected the same +.12
alternative at 22.91% (`direct_eb_ml`) and 23.32% (`original_Q_fit`) with
`n_f = 5` at nominal 5%. Any valid level-.05 test can reject that alternative at
most 8.5% of the time. The EB rejection rate is therefore 2.7 times the maximum
attainable power, which by itself proves the EB statistic was not a level-.05 test
and that its reported alternative rate was not power. This follows from the
alternative cells alone and is independent of the archived null-cell result.
