# Local pilot: Yuan 2017 e20 with SB-FIML

Run `Rscript data-raw/sim_fiml_sb_yuan2017.R` from the package root. This
is a small pilot, not the production simulation grid. It writes only to
gitignored `data-local/`.

Each cell uses 100 independent replications at N = 120 under a correctly
specified one-factor, six-indicator model (df = 9). Factors and residuals are
either Gaussian or skewed, heavy-tailed (centered and standardized chi-square
draws with 3 df). MCAR
removes each observation with probability .12; MAR removes values in
indicators 2–6 with probabilities depending on always-observed indicator 1.

## Nominal 5% rejection

All arms returned finite p-values in all 100 replications in each cell (100%
availability). Entries are rejection percent with Monte Carlo standard error
in percentage points, conditional on availability.

| Distribution | Missingness | SB-FIML | SB-FIML + Swain | e20 |
|---|---|---:|---:|---:|
| Gaussian | Complete | 10 (3.00) | 9 (2.86) | 9 (2.86) |
| Skewed chi-square | Complete | 6 (2.37) | 6 (2.37) | 6 (2.37) |
| Gaussian | MCAR | 11 (3.13) | 10 (3.00) | 10 (3.00), candidate |
| Skewed chi-square | MCAR | 4 (1.96) | 4 (1.96) | 4 (1.96), candidate |
| Gaussian | MAR | 12 (3.25) | 11 (3.13) | 11 (3.13), candidate |
| Skewed chi-square | MAR | 11 (3.13) | 9 (2.86) | 9 (2.86), candidate |

Across 100 paired complete-data fits per distribution, the largest absolute
e20 chi-square differences versus same-case Wishart MLM were 1.043e-5
(Gaussian) and 9.822e-6 (skewed chi-square). The corresponding maximum scaled
differences (divide by the larger of 1 and the Wishart statistic) were
1.039e-6 and 7.362e-7.

The package only supports e20 for complete retained SB-FIML cases. The
incomplete-data **candidate** plugs complete-case Mardia moments into the
retained-N regression and uses the FIML sandwich spectrum with the
complete-data calibration convention. It is an unvalidated heuristic:
complete cases can give biased moments under MAR, and the expected-information
SB-FIML reference is itself unsupported as a calibrated MAR test. Neither
availability nor similar rejection counts in this small pilot validate an
incomplete-data extension.
