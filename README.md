
# Monetary Policy Shocks and the U.S. Economy: A Bayesian SVAR Approach

**Author:** Elena Li  
**Course:** Computational Methods for Economists  
**Institution:** University of Pennsylvania  
**Project:** Blog 11 — Bayesian SVAR with MCMC

## 1. Project Overview

This project investigates how an unexpected increase in the federal funds rate affects U.S. output growth, inflation, and unemployment over time.

A Bayesian Structural Vector Autoregression (SVAR) is estimated using quarterly U.S. macroeconomic data from 1990 to 2025. The model combines recursive structural identification with Markov Chain Monte Carlo (MCMC) estimation to quantify uncertainty surrounding monetary policy transmission.

The analysis focuses on a monetary policy shock normalized to a 25-basis-point increase in the federal funds rate and examines macroeconomic responses over a five-year horizon.

## 2. Research Question

How does an unexpected increase in the federal funds rate affect U.S. output growth, inflation, and unemployment over time?

Conventional monetary theory predicts that contractionary monetary policy reduces economic activity and inflation while increasing unemployment. This project evaluates whether the estimated posterior impulse responses support these predictions.

## 3. Data Sources

All macroeconomic series are obtained from the Federal Reserve Economic Data (FRED) database.

| Variable | FRED Series | Original Frequency | Transformation |
|---|---|---|---|
| Real GDP | GDPC1 | Quarterly | Quarterly log growth |
| Consumer Price Index | CPIAUCSL | Monthly | Quarterly average and log growth |
| Unemployment Rate | UNRATE | Monthly | Quarterly average |
| Federal Funds Rate | FEDFUNDS | Monthly | Quarterly average |

Data links:

- Real GDP: https://fred.stlouisfed.org/series/GDPC1
- Consumer Price Index: https://fred.stlouisfed.org/series/CPIAUCSL
- Unemployment Rate: https://fred.stlouisfed.org/series/UNRATE
- Federal Funds Rate: https://fred.stlouisfed.org/series/FEDFUNDS
- NBER Business Cycle Dates: https://www.nber.org/research/data/us-business-cycle-expansions-and-contractions

The raw quarterly dataset covers 1990Q1–2025Q4. After calculating growth rates, the final dataset contains 143 quarterly observations from 1990Q2 to 2025Q4.

Two missing monthly observations in October 2025 are handled using linear interpolation. All imputations are documented in the results directory.

## 4. Methodology

### Exploratory Analysis

- Macroeconomic time-series visualization
- Contemporaneous correlation analysis
- Augmented Dickey-Fuller stationarity tests
- VAR lag-order selection using AIC, BIC, HQIC, and FPE

All four lag-selection criteria recommend two lags.

### Bayesian VAR Estimation

The reduced-form VAR(2) includes four endogenous variables:

1. Real GDP growth
2. Inflation
3. Unemployment rate
4. Federal funds rate

A conjugate matrix-normal inverse-Wishart prior is imposed on the regression coefficients and residual covariance matrix.

Posterior distributions are estimated using Gibbs sampling.

### Structural Identification

Structural shocks are identified using a recursive Cholesky decomposition with the following ordering:

Real GDP Growth → Inflation → Unemployment → Federal Funds Rate

This ordering assumes that the federal funds rate can respond contemporaneously to macroeconomic conditions, while output growth, inflation, and unemployment respond to monetary policy shocks with a lag.

### MCMC Configuration

| Setting | Value |
|---|---:|
| VAR lag order | 2 |
| Estimation observations | 141 |
| Number of chains | 4 |
| Iterations per chain | 6,000 |
| Burn-in per chain | 2,000 |
| Retained draws per chain | 4,000 |
| Total posterior draws | 16,000 |
| Stable posterior draws | 15,905 |
| IRF horizon | 20 quarters |
| Monetary policy shock | 25 basis points |
| Credible intervals | 68% and 95% |

### Convergence Diagnostics

MCMC convergence and sampling efficiency are evaluated using:

- Trace plots
- Posterior density comparisons
- Rank-normalized R-hat statistics
- Bulk and tail effective sample sizes
- Autocorrelation plots

Dynamic stability is assessed using the maximum absolute eigenvalue of the VAR companion matrix.

Impulse responses are calculated conditional on dynamically stable posterior draws.

## 5. Key Findings

- All four lag-selection criteria support a VAR(2) specification.
- MCMC diagnostics indicate good convergence and efficient posterior sampling.
- Approximately 99.41% of posterior draws satisfy the dynamic stability condition.
- A 25-basis-point monetary policy shock produces a persistent increase in the federal funds rate.
- Short-run posterior median responses of GDP growth, inflation, and unemployment differ from conventional monetary transmission predictions.
- The 95% pointwise credible intervals for these three macroeconomic responses include zero at all post-impact horizons.
- The OLS benchmark exhibits similar unconventional short-run response directions.
- The results highlight uncertainty surrounding monetary policy transmission and the importance of structural identification assumptions.

## 6. Repository Structure

```text
.
├── code/
│   ├── 00_setup.R
│   ├── 01_data_collection.R
│   ├── 02_data_cleaning.R
│   ├── 03_exploratory_analysis.R
│   ├── 04_bayesian_var.R
│   ├── 05_mcmc_diagnostics.R
│   ├── 06_structural_irf.R
│   └── 07_visualization.R
│
├── data-raw/
│   ├── real_gdp.csv
│   ├── cpi.csv
│   ├── unemployment.csv
│   ├── interest_rate.csv
│   └── data_sources.csv
│
├── data/
│   ├── quarterly_macro_levels.csv
│   ├── svar_model_data.csv
│   └── variable_dictionary.csv
│
├── results/
│   ├── figures/
│   ├── tables/
│   ├── models/
│   └── session_info.txt
│
└── README.md
```

## 7. Reproducibility

### Software Requirements

The analysis is implemented in R.

Required packages:

- tidyverse
- quantmod
- lubridate
- zoo
- vars
- MCMCpack
- posterior
- bayesplot
- patchwork
- scales
- knitr
- tseries

The setup script installs missing packages and records package versions and session information.

### Running the Analysis

Open the RStudio project and run the following scripts from the project root directory in sequential order:

```r
source("code/00_setup.R")
source("code/01_data_collection.R")
source("code/02_data_cleaning.R")
source("code/03_exploratory_analysis.R")
source("code/04_bayesian_var.R")
source("code/05_mcmc_diagnostics.R")
source("code/06_structural_irf.R")
source("code/07_visualization.R")
```

All generated figures, tables, and posterior model objects are saved in the `results/` directory.

Random seeds are specified to ensure reproducible posterior sampling.

An internet connection is required to download the original FRED data. Since FRED series may be revised over time, exact replication should use the archived raw CSV files rather than downloading a new data vintage.

## 8. Main Results

### Macroeconomic Time Series

![U.S. Macroeconomic Indicators](results/figures/fig1_macro_time_series.png)

### VAR Lag Selection

![VAR Lag Order Selection](results/figures/fig3_var_lag_selection.png)

### MCMC Convergence

![MCMC Trace Plots](results/figures/fig4_mcmc_trace.png)

### Structural Impulse Responses

![Structural Impulse Responses](results/figures/fig9_structural_irf.png)

### Cumulative Output and Price Responses

![Cumulative Impulse Responses](results/figures/fig10_cumulative_irf.png)

### Bayesian and OLS Comparison

![Bayesian and OLS Impulse Responses](results/figures/fig11_bayesian_vs_ols.png)

### Posterior Directional Probabilities

![Posterior Directional Probabilities](results/figures/fig12_directional_probability.png)

## 9. Limitations

The estimated structural responses depend on the recursive Cholesky ordering, prior specification, variable selection, and sample period.

The four-variable model may omit information used by the Federal Reserve when setting monetary policy. Consequently, the identified interest rate innovation may not fully isolate an exogenous monetary policy shock.

The sample also includes major structural changes, such as the global financial crisis, the zero-lower-bound period, and the COVID-19 pandemic.

Stationarity tests do not reject unit roots for unemployment and the federal funds rate. These variables are retained in levels for economic interpretability, and impulse response inference is conditional on stable posterior draws.

Alternative identification schemes, prior sensitivity, and alternative lag specifications are left for future research.

## 10. References

- Federal Reserve Bank of St. Louis. Federal Reserve Economic Data (FRED).
- National Bureau of Economic Research. U.S. Business Cycle Expansions and Contractions.
- Sims, C. A. (1980). Macroeconomics and Reality. Econometrica, 48(1), 1–48.
- Litterman, R. B. (1986). Forecasting with Bayesian Vector Autoregressions: Five Years of Experience. Journal of Business & Economic Statistics, 4(1), 25–38.
- Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., & Bürkner, P. C. (2021). Rank-Normalization, Folding, and Localization: An Improved R-hat for Assessing Convergence of MCMC. Bayesian Analysis, 16(2), 667–718.
