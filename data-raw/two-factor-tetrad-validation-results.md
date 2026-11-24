# Two-factor cohort screen: validation result

**No-go for public release under the frozen protocol.** The signed 3+1
screen passed all 18 common-scale size gates and all 180 availability gates,
but only six of nine power gates. All failures were for the prespecified
+.20 cross-loading. Keep the existing public screen unchanged.

The run evaluated 180 cells of 1,900 fresh cohorts (342,000 evaluation
cohorts), plus 27 independent reference cells of 5,000 null cohorts (135,000
reference cohorts). Both constraint sets were evaluated on the same contrasts
within every cohort. Cell seeds were distinct from the earlier two-factor
pilots and the Phase 4 and conservative one-factor formal manifests. The
input hashes matched after execution. Size decisions were also recomputed
from the reported counts with one-sided exact binomial intervals.

Observed common-scale 3+1 null rejection ranged from 2.47% to 5.37%. The
largest one-sided exact upper bound was 6.30% at J=100, rho=.4, ordinary
geometry. Both methods returned a decision in every evaluation cohort.

## Primary power gates

Ordinary common-scale geometry, J=100. Entries are percentages; the
matched result uses the diagnostic simulation-oracle cutoff.

| Departure | Factor correlation | Nominal | Matched | Minimum | Gate |
|---|---:|---:|---:|---:|---|
| Residual +.30 | 0 | 99.84 | 99.95 | 85 | Pass |
| Residual +.30 | .1 | 99.79 | 99.84 | 85 | Pass |
| Residual +.30 | .4 | 99.84 | 99.84 | 85 | Pass |
| Residual +.15 | 0 | 59.00 | 63.68 | 50 | Pass |
| Residual +.15 | .1 | 59.53 | 64.21 | 50 | Pass |
| Residual +.15 | .4 | 57.26 | 59.79 | 50 | Pass |
| Cross-loading +.20 | 0 | 22.63 | 26.26 | 50 | Fail |
| Cross-loading +.20 | .1 | 22.37 | 26.26 | 50 | Fail |
| Cross-loading +.20 | .4 | 15.63 | 17.00 | 50 | Fail |

The cross-block comparator reached 3.74%–43.32% for the strong residual
departure and 3.32%–5.26% for the cross-loading in these same cells at the
nominal cutoff. The cross-loading adds a multiple of the second factor's
within-block loading vector to one cross-block row, leaving the cross block
rank at most one. Size matching did not rescue 3+1 cross-loading power.
For 3+1, a strong residual departure affecting half the clusters yielded
47.21%–51.11% rejection at J=100 in the ordinary geometry. Sparse and
exactly cancelling departures remained close to the null. Scale stress was
diagnostic; 3+1 null rejection there was 0.16%–1.95%, and strong residual
power never exceeded 69.06% at the nominal cutoff.

These results support sensitivity to the studied coherent residual departures,
not a general two-factor misfit screen. A new candidate would need to show
why it increases cross-loading signal (for example, by using all prespecified
rows when more than five are available or using other model implications)
and pass a separately frozen validation. Do not change these gates or
reinterpret this run as a release pass.

See `two-factor-tetrad-validation-protocol.md` and
`two-factor-tetrad-validation-output/` for the frozen design, rates, gates,
and hashes.
