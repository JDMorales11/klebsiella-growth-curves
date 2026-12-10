# Growth kinetics of *Klebsiella* sp. under temperature and pH conditions

Reanalysis of a university lab-course dataset (OD600 turbidimetry) with explicit growth models, uncertainty estimates and cross-validation across **R, Python and Minitab**.

**Status:** in progress (see [Project status](#10-project-status))
**Author:** Jose Daniel Morales-Cortés · [@JDMorales11](https://github.com/JDMorales11)
**Data collected with:** Ana Laura Chinchilla-Siles · Universidad Nacional de Costa Rica (UNA)

---

## 1. Background and question

Bacterial growth in a closed system follows four phases: lag, exponential, stationary and death. Turbidimetry (OD600) is a fast, non-destructive, indirect way to follow it. *Klebsiella* sp. is a facultative anaerobic Gram-negative bacterium with reported optimal growth at 35-37 °C and pH around 7.0-7.2.

**Question:** how do temperature (room temperature, 37 °C, 47 °C) and pH (6.0, 7.0) affect the lag time, maximum specific growth rate (µmax) and final OD of *Klebsiella* sp.?

The original lab report (Spanish, in [`report/`](report/)) described the curves qualitatively. This project **quantifies** each curve with model parameters and confidence intervals, and states clearly what the design can and cannot support.

## 2. Experimental design (from the original report)

- Pre-culture of *Klebsiella* sp.; 10 mL inoculated into 90 mL nutritive broth (100 mL final) in Erlenmeyer flasks, sterile tips changed between transfers.
- Incubation: two orbital incubators (37 °C and 47 °C); room-temperature flasks left at laboratory temperature (22 °C).
- Sampling: 1 mL aliquots at 0, 30, 60, 90, 120 and 150 min; OD600 read against nutritive broth as blank (values are blank-subtracted); T0 read shortly after inoculation (at most 10 min).
- Original processing: RStudio.

| Group | Temperature | pH | Note |
|---|---|---|---|
| 1 | Room temp. (22 °C) | 7.0 | |
| 2 | 37 °C | 7.0 | |
| 3 | 47 °C | 7.0 | |
| 4 | Room temp. (22 °C) | 6.0 | |
| 5 | 37 °C | 6.0 | |
| 6 | 47 °C | 6.0 | |
| 7 | 37 °C | 7.0 | replicate of group 2 |
| 8 | 37 °C | 6.0 | replicate of group 5 |

Raw data: [`data/raw/`](data/raw/). Tidy format and data dictionary: [`data/`](data/).

## 3. Main observations in the original report

- Highest final OD at 37 °C, pH 7.0 (groups 2 and 7: 0.440 and 0.460 at 150 min).
- Room-temperature cultures (groups 1 and 4) described as entering the exponential phase later.
- 47 °C curves resembled 37 °C curves but with lower final OD (group 3: 0.356).
- Group 6 (47 °C, pH 6.0) declined between 120 and 150 min (0.285 to 0.269), interpreted as a possible onset of death phase.
- Unexpected result: at room temperature, pH 6.0 (0.209) ended higher than pH 7.0 (0.124).

## 4. Limitations of the dataset

These shape every analysis in this repository and are stated up front on purpose.

1. **Replication only at 37 °C.** Room temperature and 47 °C have n = 1 per condition, so a full 3 x 2 factorial ANOVA is not estimable and temperature effects outside 37 °C cannot be separated from flask-to-flask variation.
2. **Non-independent observations.** The six readings of a flask are repeated measures. A standard ANOVA on all OD values would be pseudoreplication, so each curve is summarised by growth parameters and those are compared. Model p-values are descriptive.
3. **Few points per curve.** Six time points restrict models to three parameters (3 residual df); the 30-90 min window has only 3 points (1 df), so slope confidence intervals are very wide.
4. **Short observation window.** At 150 min most curves had not reached stationary phase (OD around 0.4), so the plateau (A) is an extrapolation for the room-temperature flasks.
5. **Temperature control and agitation.** Room temperature was 22 °C (a single stated value, not continuously logged), and agitation differed (orbital incubators at 37 and 47 °C vs. manual mixing at room temperature), so temperature is partly confounded with agitation.
6. **Variable and delayed T0.** OD values are blank-subtracted. Initial ODs range from 0.026 to 0.049, probably reflecting inoculum density differences, and T0 was read up to about 10 min after inoculation. This adds uncertainty to the time origin and to the lag estimate; group 3 starts highest (0.049).
7. **The death-phase claim is weakly supported.** The group 6 drop (0.016) is comparable to the difference between 37 °C replicates (0.020 for pH 7.0, 0.007 for pH 6.0) and rests on a single final point.
8. **Instrument range.** Readings approach 0.4-0.5, where OD600 can leave the linear range depending on the spectrophotometer; no dilution series was used to check this.

## 5. Analysis plan

| Step | Method | Tool |
|---|---|---|
| Data QC and EDA | OD vs. time; ln(OD) vs. time (semilog); replicate agreement at 37 °C; T0 inspection | R |
| Specific growth rate | Linear regression of ln(OD) over the 30-90 min window, 95 % CI, doubling time = ln 2 / µ | R, Minitab |
| Growth model | Modified Gompertz (Zwietering) via nonlinear least squares: A, µmax, λ (lag) with standard errors | R (`nls`, `growthrates`), Minitab, Python |
| Exploratory comparison | ANCOVA on ln(OD) with time x temperature x pH (full range and growth window) | Minitab |
| Replicate variability | Between-replicate differences at 37 °C used as an empirical reference for a "real" effect | R |
| Uncertainty | Residual bootstrap for parameter CIs (interpreted cautiously with 6 points) | R |
| Group 6 sensitivity | Fit with and without the 150 min point; compare the drop to replicate-level noise | R |
| Cross-validation | Same parameters computed independently in each tool and compared | R, Minitab, Python |

**Interpretation rule:** with n = 1, confidence intervals reflect curve-fit uncertainty, not biological variability. Differences are reported as effect sizes with that caveat, not as significance tests, except where replicates exist.

## 6. Results so far (Minitab; R and Python pending)

Full outputs: [`minitab/`](minitab/). All numbers below come from `minitab/minitab_parameters.csv`.

**Modified Gompertz fits** (6 points per flask, 3 df; all 8 fits converged). A is the asymptote of ln(OD/OD0); µmax is the maximum specific growth rate; lag is λ.

| Group | Condition | µmax (1/h) | Lag (min) | A | µ, 30-90 min window (1/h) |
|---|---|---|---|---|---|
| 1 | Room temp., pH 7.0 | 0.79 | 29.7 | 1.61* | 0.72 |
| 2 | 37 °C, pH 7.0 | 2.39 | 19.3 | 2.91 | 1.97 |
| 3 | 47 °C, pH 7.0 | 1.60 | 18.3 | 2.05 | 1.30 |
| 4 | Room temp., pH 6.0 | 0.94 | 16.3 | 2.72* | 0.81 |
| 5 | 37 °C, pH 6.0 | 1.95 | 11.9 | 2.77 | 1.56 |
| 6 | 47 °C, pH 6.0 | 2.02 | 11.9 | 2.37 | 1.39 |
| 7 | 37 °C, pH 7.0 (rep) | 1.78 | 14.5 | 2.66 | 1.50 |
| 8 | 37 °C, pH 6.0 (rep) | 1.84 | 14.5 | 2.64 | 1.54 |

\*A is an extrapolation (no plateau reached). Standard errors are in the CSV; they come from a linear approximation with 3 df and are optimistic. The two µ columns estimate different quantities (maximum instantaneous rate vs. average over a window) and are not directly comparable.

**ANCOVA on ln(OD)** (General Linear Model; descriptive, see limitation 2):

- Over the full 150 min range the linear model shows significant lack of fit (p = 0.001): the curves are not linear.
- Within the 30-90 min window (24 observations from 8 flasks) there is no lack of fit (p = 0.609). The slope depends on temperature (time x temperature, F(2,12) = 20.5, p < 0.001) but not on pH (time x pH, p = 0.99).

### Reassessment of the original report's claims

Preliminary, pending confirmation in R and Python.

| Claim in the report | What the reanalysis shows |
|---|---|
| 37 °C and pH 7.0 is best | Final OD is highest there, but at 37 °C replicates differ more in µmax (2.39 vs. 1.78 /h at pH 7.0) than pH 6.0 and 7.0 differ on average; no pH effect can be resolved |
| Room temperature delays the exponential phase | Only weakly: lag is 30 min (group 1) and 16 min (group 4), similar to other flasks. µmax is roughly half that at 37 °C |
| 47 °C gives lower growth | The plateau (A) is lower than in all four 37 °C flasks; µmax does not clearly differ |
| Death phase in group 6 | Not supported: the Gompertz model (monotonic) fits the flask with residuals of at most 0.09 in ln(OD), and the drop is comparable to replicate noise |
| Room temperature: pH 6.0 above pH 7.0 | µmax 0.94 vs. 0.79 /h with n = 1 per condition; not distinguishable from noise |

Figures from the exploratory analysis are in [`figures/`](figures/).

## 7. Repository structure

```
klebsiella-growth-curves/
├── README.md
├── data/
│   ├── README.md       # data dictionary
│   ├── raw/            # original table, transcribed from the report
│   └── processed/      # tidy long format
├── R/                  # 01_tidy.R, 02_eda.R (03_models.R next)
├── python/             # replication notebook (pending)
├── minitab/            # project file, parameter table, key screenshots
├── figures/            # exploratory figures
├── report/             # original lab report (PDF, Spanish)
├── renv/, renv.lock    # R environment
├── requirements.txt    # Python environment
└── .gitignore
```

## 8. Reproducing the analysis

```r
# R
install.packages("renv")
renv::restore()
source("R/01_tidy.R"); source("R/02_eda.R")
```

```bash
# Python
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Minitab steps are documented in [`minitab/README.md`](minitab/README.md). The `.mpx` file requires Minitab; results are also in the CSV and screenshots.

## 9. What I would do differently

- At least three independent biological replicates per condition, with flasks randomised across incubator positions.
- Controlled and logged room temperature, or a defined temperature instead (e.g. 25 °C).
- Orbital agitation in every condition, so temperature is not confounded with mixing.
- Readings every 15-20 min and continued until stationary phase.
- Blank and T0 checks, plus a dilution series to confirm the OD600 linear range.
- Optional: CFU counts at selected times to calibrate OD against viable cells.

## 10. Project status

- [x] Repository set up, data in tidy format
- [x] EDA and QC figures
- [x] Minitab: ANCOVA, window regressions and Gompertz fits
- [ ] µ and Gompertz fits in R
- [ ] Sensitivity analyses (bootstrap, group 6)
- [ ] Python replication
- [ ] Cross-tool comparison table and final figures
- [ ] Release `v1.0`

## 11. References

- Knapp, B. D. et al. (2025). Metabolic rearrangement enables adaptation of microbial growth rate to temperature shifts. *Nature Microbiology, 10*(1), 185-201. https://doi.org/10.1038/s41564-024-01841-4
- Koskinen, K. et al. (2021). Systematic comparison of epidemic and non-epidemic carbapenem resistant *Klebsiella pneumoniae* strains. *Frontiers in Cellular and Infection Microbiology, 11*, 599924. https://doi.org/10.3389/fcimb.2021.599924
- Maia, M. R. G. et al. (2016). Simple and versatile turbidimetric monitoring of bacterial growth in liquid cultures. *Frontiers in Microbiology, 7*, 1381. https://doi.org/10.3389/fmicb.2016.01381
- Mellefont, L. A., & Ross, T. (2003). The effect of abrupt shifts in temperature on the lag phase duration of *Escherichia coli* and *Klebsiella oxytoca*. *International Journal of Food Microbiology, 83*(3), 295-305. https://doi.org/10.1016/s0168-1605(02)00378-1
- Pariseau, D. A. et al. (2024). Cultivation and genomic DNA extraction of *Klebsiella pneumoniae*. *Current Protocols, 4*(1), e932. https://doi.org/10.1002/cpz1.932
- Schmidt-Durán, A., & Chacón-Cerdas, R. (2021). Optimización de las condiciones de crecimiento de la bacteria endófita *Klebsiella oxytoca* en matraz y en biorreactor. *Tecnología en Marcha, 34*(4), 92-104. https://doi.org/10.18845/tm.v34i4.5385
- Shi, Y. et al. (2020). *Klebsiella*. In *Beneficial Microbes in Agro-Ecology* (pp. 233-257). Elsevier. https://doi.org/10.1016/B978-0-12-823414-3.00013-7
- Xie, M. et al. (2024). Synergistic effects of oxidative and acid stress on bacterial membranes of *Escherichia coli* and *Staphylococcus simulans*. *Communications Biology, 7*, 1161. https://doi.org/10.1038/s42003-024-06862-7
- Zwietering, M. H. et al. (1990). Modeling of the bacterial growth curve. *Applied and Environmental Microbiology, 56*(6), 1875-1881.

## 12. License

Code: MIT. Data and report: shared for educational and portfolio purposes; please cite this repository.
