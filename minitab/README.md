# Minitab cross-validation

Minitab (14-day trial) was used to cross-validate the R and Python analyses. Opening `klebsiella_growth.mpx` requires Minitab; the key results are also in `minitab_parameters.csv` and `screenshots/`.

| Analysis | Procedure | Data | Evidence |
|---|---|---|---|
| Exploration | Scatterplots of OD and ln(OD) vs. time, by condition | 48 rows | `screenshots/01_*`, `02_*` |
| ANCOVA, full range | General Linear Model, ln(OD) ~ time x temperature x pH | 48 rows | `screenshots/03_*`: significant lack of fit (p = 0.001), so a linear model does not hold over the full curve |
| ANCOVA, growth window | Same model | 24 rows (30, 60, 90 min) | `screenshots/04_*`: no lack of fit (p = 0.609); slope depends on temperature, not on pH |
| Growth rate per flask | Linear regression of ln(OD) vs. time | 3 points per flask (1 df) | `minitab_parameters.csv` (`window_*` columns) |
| Gompertz fit | Nonlinear regression, modified Gompertz on ln(OD/OD0) | 6 points per flask (3 df), all 8 fits converged | `minitab_parameters.csv` (`gomp_*` columns), `screenshots/05_*`, `06_*` |

Model: `ln(OD/OD0) = A * exp(-exp(Mu * e / A * (Lam - t) + 1))`. A: asymptote; Mu: maximum specific growth rate (1/min); Lam: lag (min). Starting values were derived graphically from each curve (maximum interval slope for Mu, tangent intercept at y = 0 for Lam, last observed value or higher for A). Algorithm: Gauss-Newton, 200 iterations, tolerance 1e-5.

`gomp_mu_per_h` is the maximum instantaneous rate; `window_mu_per_h` averages the 30-90 min window. They estimate different quantities and are not directly comparable.

Caveats: only 8 flasks, observations within a flask are repeated measures (p-values are descriptive), only 37 C is replicated, and A is an extrapolation for the room-temperature flasks (no plateau reached).
