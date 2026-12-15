# Macro-Financial Transmission to European Private Equity Valuations
**A Multivariate VECM Analysis of Eurozone Inflation, 3M Euribor, High-Yield Credit Conditions, and Listed PE Pricing Dynamics (2015–2026)**

---

## Executive Summary & PE Secondaries Context
Private Equity Net Asset Values (NAVs) are appraisal-based and reported with a 1–2 quarter lag. In **Private Equity Secondaries** (LP-led portfolio acquisitions and GP-led continuation vehicles), underwriting teams cannot rely solely on stale quarterly GP marks—they must price forward-looking NAV adjustments and discounts-to-NAV using real-time public proxies and financing conditions.

This project models the dynamic transmission of Eurozone inflation, interbank financing rates (3M Euribor—the benchmark for European leveraged buyout debt), and European High Yield credit markets into **Listed Private Equity (LPE)** valuations using a reproducible Vector Error Correction Model (VECM) in R.

---

## Testable Economic Hypotheses
1. **Financing-Cost & Credit Channel:** Tightening in European High Yield credit conditions and interbank financing rates (3M Euribor) Granger-causes Listed PE valuation dynamics over short horizons, reflecting LBO debt service costs, refinancing risk, and buyout multiple compression.
2. **Long-Run Valuation Anchoring (Cointegration):** Listed PE valuations share at least one stable long-run equilibrium relationship ($r \ge 1$) with Eurozone inflation, 3M Euribor, and High Yield credit markets, requiring a VECM rather than a VAR in first differences.
3. **Variance Dominance (FEVD):** Over a 12-month forecast horizon, financial and credit-market shocks (`IHYG` + `EURIBOR`) explain a larger share of Listed PE forecast error variance than macroeconomic price shocks (`HICP`).

---

## Model Refinement & Visual Verification Discipline
Rather than blindly accepting initial automated outputs, each stage of the pipeline was validated visually and diagnostically—resulting in three deliberate structural refinements:
1. **Eliminating Mixed Integration Orders:** An initial 5-variable specification included Eurozone Industrial Production (`sts_inpr_m`), but joint unit root testing showed it was stationary in levels ($I(0)$) while introducing residual autocorrelation. Dropping it ensured a strictly $I(1)$ 4-variable system required for valid Johansen cointegration testing.
2. **Replacing Step-Function Policy Rates with Market Benchmarks:** Replacing the discrete ECB Deposit Facility Rate with continuous **3-Month Euribor** (`IR3TIB01EZM156N`) eliminated policy-rate step-function autocorrelation and aligned the model directly with how European LBO debt is priced (Euribor + spread).
3. **Visual Audit of Seasonal Adjustment:** Plotting first differences revealed that regressing trending log-levels of HICP directly on monthly dummies left an artificial 12-month sawtooth spike. Switching to seasonal adjustment on **log-differences** (`diff(log(HICP))`) followed by cumulative level reconstruction (`cumsum()`) produced clean, stationary monthly inflation dynamics and resolved residual autocorrelation.

---

## Dataset Specification (Monthly, Jan 2015 – Jan 2026, $N = 122$)
All four series are ingested programmatically via public APIs, aligned into a base R monthly `ts` object, and ordered from most exogenous (slow-moving macro prices) to most endogenous (fast-moving equity valuations) for Cholesky structural identification:

| Order | Variable | Source & Series | Transformation |
| :---: | :--- | :--- | :--- |
| 1 | Eurozone Inflation (HICP) | Eurostat `prc_hicp_minr` (`EA`, `TOTAL`, `I15`) | $\ln(\text{HICP}_t)$, deseasonalized on log-differences and reconstructed via `cumsum()` |
| 2 | Interbank Financing Rate | FRED `IR3TIB01EZM156N` (Euro Area 3-Month Euribor) | Raw % level *(unlogged due to negative rates in 2015–2022)* |
| 3 | European HY Credit Conditions | Yahoo Finance `IHYG.L` (iShares € HY Corp Bond ETF) | $\ln(\text{IHYG}_t)$ *(price decline = credit spread widening)* |
| 4 | Private Equity Valuation Proxy | Yahoo Finance `PSP` (Invesco Global Listed PE ETF) | $\ln(\text{LPE}_t)$ |

*Exogenous Control:* A binary structural shock dummy (`COVID = 1` for March–May 2020) absorbs the pandemic lockdown variance spike visible in the return plots.

---

## Econometric Methodology & Diagnostics
1. **Stationarity & Unit Root Testing:** All four level series are unanimously $I(1)$ across ADF ($p = 0.27$–$0.48$), Phillips-Perron ($p = 0.20$–$0.95$), and KPSS ($p = 0.01$). Visual inspection of first-difference plots confirms mean reversion around zero for financial returns and inflation, with smooth cyclical shifts in 3M Euribor during the 2022–2024 hiking/cutting cycle.
2. **Lag Selection & Johansen Cointegration ($\alpha = 5\%$):** Lag length $K = 2$ selected via `VARselect()` using Schwarz/BIC (`SC(n) = 2`) for parsimony. The **Johansen Max-Eigenvalue Test** (`urca::ca.jo`, constant in cointegration, `COVID` dummy included) cleanly identifies **$r = 1$ cointegrating vector** across the 1%, 5%, and 10% levels, mathematically requiring a **VECM** (`tsDyn::VECM`, `urca::cajorls`, `vars::vec2var`).
3. **Residual Diagnostics (Clean White Noise):**
   * **Equation-by-Equation Breusch-Godfrey (order 12):** No residual autocorrelation in any equation—`l_HICP` ($p = 0.274$), `EURIBOR` ($p = 0.983$), `l_IHYG` ($p = 0.478$), and `l_LPE` ($p = 0.775$).
   * **Joint Portmanteau (`serial.test`, 12 lags):** $\chi^2 = 194.32, \; df = 164, \; p = 0.0529$ (fail to reject no autocorrelation).
   * **Multivariate ARCH-LM (`arch.test`, 12 lags):** $p = 0.9942$ (no remaining volatility clustering).
   * **Normality (Jarque-Bera on `l_LPE`):** Rejected ($p < 0.001$) due to fat-tailed equity returns; inference is protected via **HC1 heteroskedasticity-robust standard errors** (`sandwich::vcovHC`) for Granger causality and **bootstrapped 90% confidence intervals** for IRFs.

---

## Empirical Results

### 1. Johansen Max-Eigenvalue Cointegration Test ($K = 2$, $\alpha = 5\%$)
| Null Hypothesis | Test Statistic | 5% Critical Value | Decision |
| :--- | :---: | :---: | :--- |
| $r = 0$ | 51.46 | 28.14 | **Reject** *(also rejected at 1%: 33.24)* |
| $r \le 1$ | 18.79 | 22.00 | **Fail to reject** *(also fails at 10%: 19.77)* |
| $r \le 2$ | 12.53 | 15.67 | **Fail to reject** |
| $r \le 3$ | 3.70 | 9.24 | **Fail to reject** |

**Result:** Unambiguous **$r = 1$ cointegrating vector** (3 common stochastic trends), confirming **Hypothesis 2**.

### 2. HC1-Robust Granger Causality — Listed PE Equation ($\Delta \ln \text{LPE}_t$)
* **Short-Run Transmission (1-Month Lagged Differences):**
  * **European High Yield Credit (`l_IHYG.dl1`):** $\hat{\beta} = 1.907, \; t = 5.99, \; p = 2.49 \times 10^{-8}$ — **dominant short-run driver** (a 1% decline in European HY bond prices predicts a ~1.91% drop in Listed PE valuations the following month).
  * **Listed PE Own Lag (`l_LPE.dl1`):** $\hat{\beta} = -0.316, \; t = -2.73, \; p = 0.0073$ — short-run mean reversion.
  * **3M Euribor (`EURIBOR.dl1`):** $p = 0.878$ — insignificant directly once HY credit is controlled for.
  * **Eurozone Inflation (`l_HICP.dl1`):** $p = 0.683$ — insignificant.
* **Long-Run Adjustment (`ect1`):** Under the restricted-constant `cajorls` HC1-robust Wald test, `ect1` is statistically insignificant in the Listed PE equation ($\chi^2 = 0.26, \; p = 0.61$), indicating that Listed PE reacts primarily via **immediate short-run credit transmission** while macro/credit variables carry the long-run adjustment (under unrestricted ML `tsDyn::VECM`, the adjustment coefficient is $-0.228, \; p < 0.01$).

### 3. Impulse Response Functions (12-Month Horizon, 90% Bootstrap CI)
* **European HY Credit $\rightarrow$ Listed PE:** Strongly positive and statistically significant across all 12 months. A 1-SD positive credit shock (spread tightening) lifts Listed PE by ~3.3% on impact, peaks near ~5.6% in month 2, and persists near +4.7% with 90% confidence bands strictly above zero. The order-independent **Generalized IRF** (`ortho = FALSE`) confirms this persistent positive response across months 2–12.
* **3M Euribor & HICP $\rightarrow$ Listed PE:** Confidence bands straddle zero across the horizon, confirming that financing conditions transmit to PE valuations predominantly through **credit risk premia (HY spreads)** rather than isolated risk-free rate or inflation surprises.

### 4. 12-Month Forecast Error Variance Decomposition (Listed PE Equation)
| Shock Source | Cholesky FEVD (`fevd`) | Generalized FEVD (`genFEVD`, Order-Independent) |
| :--- | :---: | :---: |
| **European HY Credit (`l_IHYG`)** | **66.60%** | **43.15%** |
| **3M Euribor (`EURIBOR`)** | **1.25%** | **1.40%** |
| *Subtotal: Financial & Credit Conditions* | ***67.85%*** | ***44.55%*** |
| Eurozone Inflation (`l_HICP`) | 2.99% | 1.88% |
| Listed PE Own Shocks (`l_LPE`) | 29.16% | 53.57% |

**Result:** Financial and credit shocks—overwhelmingly driven by European High Yield credit—account for **67.85%** of Listed PE's 12-month forecast error variance under Cholesky FEVD (**44.55%** under order-independent Generalized FEVD), compared to just **2.99%** (**1.88%**) for inflation, strongly confirming **Hypothesis 3**.

---

## Methodological Limitations & Practical Nuances
* **Public-to-Private Proxy Caveat:** Listed Private Equity (`PSP`) is mark-to-market, exhibits higher short-term volatility than appraisal-based private fund NAVs, and blends underlying portfolio company NAVs with listed GP fee-stream valuations. In PE Secondaries underwriting, LPE serves as a *leading market indicator* rather than a 1:1 substitute for quarterly private NAVs.
* **Monthly ETF Alignment:** Programmatic Yahoo Finance monthly pulls can occasionally omit isolated trading months across long windows ($N = 122$ aligned observations across 2015–2026); aggregating from daily series can be used if strict calendar-month continuity is required for visual plotting.

---

## Repository Structure & Execution
```text
├── pe_macro_var_vecm.R   # Complete reproducible R script (data ingestion -> VECM -> IRF/FEVD)
└── README.md             # Project documentation, methodology, and empirical findings
```

To reproduce the analysis in R / RStudio:
```r
source("pe_macro_var_vecm.R")
```
*Required R packages:* `eurostat`, `quantmod`, `psych`, `tseries`, `urca`, `lmtest`, `vars`, `tsDyn`, `aod`, `sandwich`, `frequencyConnectedness`.

---

## Disclaimers & License

* **Educational & Research Purpose Only:** This project is an independent academic and portfolio research exercise created solely for educational and methodological demonstration purposes.
* **Not Investment Advice:** Nothing in this repository constitutes investment, financial, legal, or tax advice, nor a recommendation or solicitation to buy, sell, or hold any security, ETF, private equity fund, or financial instrument. Past empirical relationships and historical market data do not guarantee future results.
* **Data Attribution:** All datasets are sourced from publicly available third-party providers—**Eurostat** (European Commission), **FRED** (Federal Reserve Bank of St. Louis / OECD), and **Yahoo Finance**. All trademarks, tickers, and data rights belong to their respective owners.
* **No Institutional Affiliation:** Any reference to Private Equity Secondaries market practices is for industry context only; this project is not affiliated with, endorsed by, or representative of any asset manager or financial institution.
* **Copyright:** © 2026 Sándor Pini