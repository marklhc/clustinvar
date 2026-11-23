# Independent audit of the Phase 2 power ceilings

**Date:** 2026-11-23. **Scope:** an independent check of
`data-raw/pure-configural-power-bounds.md` and
`data-raw/power-bounds-pure-configural.R`, run before any candidate test was
written. The auditor wrote no files in this checkout (it was read-only), so this
record was transcribed from its report; every number below was independently
reproduced by the Phase 2 script.

## Verdicts

- **Ceiling logic (A): valid, but the KL minimizer is not a proven least
  favorable null.** Any admissible one-factor \(Q\) gives a valid upper bound,
  because a test that controls size over the composite null also controls size at
  \(Q\). But minimizing \(KL(A\|Q)\) need not minimize level-.05 NP power. At
  \(n=5\), \(1.01Q\) is admissible, raises \(2KL\) from .01327080 to .01346817,
  and **lowers** the ceiling from 8.552% to 8.403%. The infimum over point-null
  bounds is still only an upper bound, and a mixture of null laws can also supply
  one. The report therefore calls \(Q\) an admissible candidate, not a proven least
  favorable null.
- **df = 2 (B): reproduced, but misinterpreted.** The constrained optimization
  gives \(2KL=.01327080188\), and the archived
  5.50/6.01/6.53/7.05% reproduces exactly. The 2 df apply to the regular
  interior **composite** LR test (10 covariance elements minus 8 free one-factor
  parameters), and the noncentral chi-square calculation is a local-alternative
  approximation, not exact fixed-alternative power and not an NP bound.
- **Weighted chi-square representation (C): numerically correct, with two
  clarifications.** The sum is missing the common additive term
  \(m\log(|Q|/|A|)\), which cancels for thresholding. For \(J\) identical
  affected clusters, add independent statistics, equivalently replace \(m\) by
  \(Jm\); multiplying one random draw by \(J\) is wrong.
- **Simple-pair reference:** for fixed distinct \(Q,A\), the centered standardized
  statistic tends to \(N(0,1)\) under \(Q\); there is **no chi-square df**. The
  finite-\(m\) normal approximation gives 8.61/10.39/11.92/13.33% at
  \(n=5/10/15/20\).

## Direct Wishart check

One million draws per hypothesis per \(m\); exact-law 95th percentiles by numerical
characteristic-function inversion, applied to direct Wishart draws. Errors are one
Monte Carlo SE in percentage points. The fitted composite LR was calibrated at \(Q\)
only (not uniformly over the null), 1,600 draws per law.

| \(n\) | NP cutoff | Wishart NP power | Exact-law NP power | Centered NP power | Fitted composite LR |
|---:|---:|---:|---:|---:|
| 5 | .767609 | 8.547 ± .028% | 8.552% | 8.153% | 5.50 ± .97% |
| 10 | 1.050129 | 10.318 ± .030% | 10.274% | 9.954% | 6.81 ± .90% |
| 15 | 1.251932 | 11.748 ± .032% | 11.769% | 11.481% | 7.56 ± 1.13% |
| 20 | 1.411873 | 13.174 ± .034% | 13.153% | 12.883% | 5.69 ± .80% |

C matches the **simple-pair NP** statistic, not the composite LR. The archived
df = 2 table is anti-conservative as an asserted upper bound but pessimistic for
planning: it can produce false no-go decisions.

## What the audit changes

1. Replace the df = 2 "NP ceiling" with the finite-sample point-pair NP bound.
2. Call \(Q\) an admissible candidate, not a proven least favorable null.
3. At an 80% target, all single-cluster and one-known-affected cells remain
   ruled out. For all-affected cohorts, the frozen-\(Q\) bound clears 80% at
   \((J,n)=(25,20),(50,10/15/20),(100,5/10/15/20)\), unlike the df = 2
   numbers. Those cells move from claimed "no-go" to **not ruled out by this
   bound**, not to demonstrated 80% power.

## H and the tetrad blind spot

\(H=hh^\top+\operatorname{diag}(-.50,.75,.75,.75)\), \(h=(\sqrt{1.5},.5,.5,.5)\):
eigenvalues \(2.3397247,.75,.75,.1602753\) (positive definite); all
pairwise tetrads vanish; and the nonzero off-diagonals force
\(\lambda_1^2=H_{12}H_{13}/H_{23}=1.5>H_{11}=1\), so no admissible one-factor
representation exists. A tetrad-only aggregate has zero population mean shift at H,
though its sampling distribution need not match a null distribution.

## Most important correction

The df = 2 numbers are a composite-LR approximation, not the Neyman–Pearson
ceiling. The exact finite-sample simple-pair ceilings are 8.5/10.3/11.8/13.1%
(full data) and 8.2/9.9/11.5/12.8% (centered) at \(n=5/10/15/20\). The
go/no-go conclusions are unchanged: individual testing and a single known affected
cluster remain NO-GO; many-affected-cluster aggregation remains GO for a prototype.
