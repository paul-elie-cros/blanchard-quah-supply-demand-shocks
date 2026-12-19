# blanchard-quah-supply-demand-shocks

Are US business cycles driven by demand or by supply? A replication and update of Blanchard and Quah (1989) with quarterly data from 1948 to 2025: a bivariate structural VAR in real per capita GDP growth and the unemployment rate, identified with a long-run restriction. Written in base R.

This is our applied project for the Macroeconomics course of the M2 Economics of Global Risks at Toulouse School of Economics (2026-2027), by Paul Cros, Maximilian Rosig, Antonio Soria and Santiago Torres. The full write-up is [`report/blanchard_quah_report.pdf`](report/blanchard_quah_report.pdf) (22 pages); all estimates, figures and tables come from one script, `blanchard_quah.R`.

![Impulse responses, baseline VAR(5)](results/irf_baseline.png)

*Baseline impulse responses of the log level of output (%) and the unemployment rate (pp) to one-standard-deviation supply and demand shocks, 1949Q3-2025Q4, with 68% and 90% bootstrap bands.*

## Method

- **VAR.** `X_t = (Δy_t, u_t)`, where `y_t` is log real GDP per capita and `u_t` the unemployment rate, estimated by OLS with 5 lags (chosen by AIC; BIC and HQ pick 2).
- **Identification.** Demand shocks have no long-run effect on the level of output: the long-run multiplier matrix `Θ(1) = chol(C(1) Σ C(1)')` is lower triangular and the impact matrix is `B0 = A(1) Θ(1)`. The supply shock raises output in the long run; the demand shock lowers unemployment on impact.
- **Outputs.** Impulse responses of the output level (cumulated growth responses), forecast error variance decomposition, historical decomposition and peak-to-trough contributions in every NBER recession.
- **Inference.** Recursive-design residual bootstrap (1,000 replications, 68% and 90% percentile bands), checked against the residual-based moving block bootstrap of Brüggemann, Jentsch and Trenkler (2016), since residual volatility halves after 1984.
- **Diagnostics.** Heteroskedasticity-robust LM test of Wooldridge (1991) equation by equation, multivariate portmanteau test, ADF test on unemployment, stability of the companion matrix.

## Data

All series come from FRED and are included in `data/`, with their download dates in `data/vintage.csv` (15 December 2026), so that the results can be reproduced exactly:

| series | description | use |
|---|---|---|
| `GDPC1` | real GDP, chained 2017 dollars, quarterly | output |
| `CNP16OV` | civilian non-institutional population 16+, monthly | per capita output |
| `UNRATE` | civilian unemployment rate, monthly | unemployment |
| `B230RC0Q173SBEA` | BEA total population, quarterly | robustness check |

Two treatments matter:

- **Population controls.** The BLS introduces new population controls every January without revising past data, which creates level jumps in `CNP16OV` (1.13% in 2000, 1.05% in 2025). Left untreated, they look like negative supply shocks. We replace each January change with the median monthly change of the surrounding year: per capita growth in 2000Q1 goes from -1.03% to +0.10%.
- **Covid.** One impulse dummy per quarter from 2020Q1 to 2021Q1 in each equation. This is equivalent to dropping these quarters for parameter estimation (Lenza and Primiceri, 2022), so the Covid recession itself is not decomposed.

## Results

Share of demand shocks in the forecast error variance (%):

| sample | output, 1 quarter | output, 1 year | output, 10 years | unemployment, 1 quarter | unemployment, 1 year | unemployment, 10 years |
|---|---|---|---|---|---|---|
| **Baseline, 1949-2025** | 11.0 | 14.8 | 2.1 | 90.2 | 67.6 | 55.4 |
| BQ replication, 1950-1987 | 96.0 | 93.2 | 52.0 | 25.7 | 55.7 | 70.8 |
| 1948-1983 | 23.6 | 20.5 | 2.5 | 96.3 | 66.2 | 31.5 |
| 1984-2019 | 2.5 | 4.6 | 2.2 | 90.2 | 62.7 | 53.8 |
| 1984-2025 | 1.6 | 2.6 | 1.1 | 89.3 | 57.7 | 44.1 |
| 2000-2025 | 0.5 | 0.4 | 0.9 | 67.3 | 26.2 | 20.9 |

What we found:

- **Supply drives output, demand drives unemployment.** Over 1949-2025, demand shocks explain less than 20% of output variance at every horizon but 90% of unemployment variance on impact and about 55% in the long run. A supply shock raises output by 0.77% on impact and 1.07% in the long run; a demand shock has a hump-shaped effect on output that is gone after about two years, and a persistent one on unemployment.
- **The original BQ result is reproduced on their sample.** With their sample, 8 lags, a break in mean output growth in 1974 and a linear trend in unemployment, demand explains 96% of output variance at one quarter (99% in BQ), and a favourable supply shock first raises unemployment, as in the original paper.
- **The difference comes from trends and the sample.** Applying BQ's detrending to the full sample raises the share of demand in output variance at one year from 15% to 39%. As in Fernald (2007), when trend breaks such as the early-1970s slowdown stay in the data, the long-run restriction attributes them to supply.
- **Demand matters less for output since 1984.** Its share of output variance at one year falls from about 20% before 1984 to 5% or less afterwards, consistent with the Great Moderation. On 2000-2025 it is below 10% at all horizons, but this sample has 99 observations and the estimates are imprecise.
- **Episodes.** The 1973-75 and 1990-91 recessions are mainly supply-driven; demand accounts for 2.35 of the 3.27 pp rise in unemployment in 1981-82 (Volcker disinflation) and 3.4 of 4.5 pp in 2007-09. After 2008 the model attributes the slowdown in output to a sequence of negative supply shocks. In 2022Q3, demand shocks contribute +2.5% to output and -3.2 pp to unemployment, the largest negative demand contribution to unemployment in the sample.

Results are robust to the lag length (4 or 8), the population measure (uncorrected `CNP16OV` or BEA population) and ending the sample in 2019Q4.

## Repository

```
├── blanchard_quah.R                 the full analysis (base R, no package needed)
├── data/                            FRED series and their download dates (vintage.csv)
├── results/                         every figure and table produced by the script
└── report/
    ├── blanchard_quah_report.tex    LaTeX source of the report
    └── blanchard_quah_report.pdf    compiled report
```

## Running it

The script only uses base R. From the repository folder:

```bash
Rscript blanchard_quah.R
```

It reads the series from `data/` (and downloads any missing one from FRED, recording the download date in `data/vintage.csv`) and writes all figures and tables to `results/`. The full run, including the bootstrap (1,000 replications for the baseline, 500 for each sub-sample), takes about 20 seconds with R 4.6.2 (the latest release) and reproduces every table in `results/` exactly. To compile the report, run `pdflatex` twice in `report/`; the figures are read from `results/`.

## Limits

- Only two shocks: if there are several demand or supply shocks with different dynamics, the identified shocks are mixtures (Faust and Leeper, 1997).
- Demand shocks with permanent effects (hysteresis, scarring) are classified as supply shocks by construction, which matters for the post-2008 period.
- Results are sensitive to how low-frequency movements are treated, and recent sub-samples are short and imprecise.
- The bootstrap does not correct the small-sample bias of the VAR coefficients, and neither scheme is designed for the break in volatility in 1984.
- The Covid recession is absorbed by the dummies and is not decomposed.

## Reference

Blanchard, O. J. and Quah, D. (1989). The dynamic effects of aggregate demand and supply disturbances. *American Economic Review*, 79(4), 655-673.

## Authors

Paul Cros, Maximilian Rosig, Antonio Soria, Santiago Torres. Toulouse School of Economics.

MIT licence.
