# ==============================================================================
# MACRO-FINANCIAL TRANSMISSION TO EUROPEAN PRIVATE EQUITY VALUATIONS
# 4-Variable VECM Analysis: HICP, 3M Euribor, EUR HY Credit & Listed PE
# ==============================================================================

# 0) PACKAGES ------------------------------------------------------------------
library(eurostat)
library(quantmod)
library(psych)
library(tseries)
library(urca)
library(lmtest)
library(vars)
library(tsDyn)
library(aod)
library(sandwich)
library(frequencyConnectedness)

start_date <- as.Date("2015-01-01")
end_date   <- as.Date("2026-11-30")

# ==============================================================================
# 1) DATA INGESTION, ALIGNMENT & SEASONAL ADJUSTMENT
# ==============================================================================

# 1a) Eurozone HICP All-Items Index (EA, Not Seasonally Adjusted -> adjusted below)
hicp_raw <- get_eurostat("prc_hicp_minr", time_format = "date")
hicp_sub <- subset(hicp_raw,
                   geo == "EA" &
                     coicop18 == "TOTAL" &
                     unit == "I15" &
                     TIME_PERIOD >= start_date &
                     TIME_PERIOD <= end_date)
hicp_df <- data.frame(Date = hicp_sub$TIME_PERIOD, HICP = as.numeric(hicp_sub$values))

# 1b) Euro Area 3-Month Interbank Rate / Euribor (FRED, Monthly, in %)
euribor_raw <- getSymbols("IR3TIB01EZM156N", src = "FRED", auto.assign = FALSE)
euribor_df  <- na.omit(data.frame(
  Date    = as.Date(format(index(euribor_raw), "%Y-%m-01")),
  EURIBOR = as.numeric(euribor_raw)
))

# 1c) European High Yield Credit Proxy: iShares EUR High Yield Corp Bond ETF
ihyg_raw <- getSymbols("IHYG.L", src = "yahoo", from = start_date, to = end_date,
                       periodicity = "monthly", auto.assign = FALSE)
ihyg_df  <- na.omit(data.frame(
  Date = as.Date(format(index(ihyg_raw), "%Y-%m-01")),
  IHYG = as.numeric(Ad(ihyg_raw))
))
ihyg_df <- aggregate(IHYG ~ Date, data = ihyg_df, FUN = function(x) tail(x, 1))

# 1d) Listed Private Equity Valuation Proxy: Invesco Global Listed PE ETF
lpe_raw <- getSymbols("PSP", src = "yahoo", from = start_date, to = end_date,
                      periodicity = "monthly", auto.assign = FALSE)
lpe_df  <- na.omit(data.frame(
  Date = as.Date(format(index(lpe_raw), "%Y-%m-01")),
  LPE  = as.numeric(Ad(lpe_raw))
))
lpe_df <- aggregate(LPE ~ Date, data = lpe_df, FUN = function(x) tail(x, 1))

# Merge all 4 strictly I(1) series by Date in Cholesky causal order:
# 1. Inflation (HICP) -> 2. Financing Rate (3M Euribor) -> 3. HY Credit -> 4. Listed PE
df <- merge(hicp_df, euribor_df, by = "Date")
df <- merge(df, ihyg_df, by = "Date")
df <- merge(df, lpe_df, by = "Date")
df <- na.omit(df[order(df$Date), ])

# Descriptive Statistics
nrow(df)
range(df$Date)
round(psych::describe(df[, -1])[, c("n", "mean", "sd", "min", "max", "skew", "kurtosis")], 3)

# Seasonal adjustment of HICP on log-differences, then rebuild log-level
ld_hicp    <- diff(log(df$HICP))
month_diff <- factor(format(df$Date[-1], "%m"))
ld_hicp_sa <- resid(lm(ld_hicp ~ month_diff)) + mean(ld_hicp)
l_HICP_sa  <- c(log(df$HICP[1]), log(df$HICP[1]) + cumsum(ld_hicp_sa))

# Build standard multivariate ts object (keep EURIBOR unlogged due to negative rates)
levels_mat <- cbind(
  l_HICP  = l_HICP_sa,
  EURIBOR = df$EURIBOR,
  l_IHYG  = log(df$IHYG),
  l_LPE   = log(df$LPE)
)
start_yr  <- as.numeric(format(df$Date[1], "%Y"))
start_mo  <- as.numeric(format(df$Date[1], "%m"))
levels_ts <- ts(levels_mat, start = c(start_yr, start_mo), frequency = 12)

plot(levels_ts, main = "Eurozone Inflation, 3M Euribor, HY Credit & Listed PE (Levels)")

# Exogenous COVID-19 Structural Shock Dummy (March–May 2020)
covid_dum <- matrix(
  ifelse(df$Date >= as.Date("2020-03-01") & df$Date <= as.Date("2020-05-01"), 1, 0),
  ncol = 1, dimnames = list(NULL, "COVID")
)

# ==============================================================================
# 2) UNIT ROOT & STATIONARITY TESTING (LEVELS VS. FIRST DIFFERENCES)
# ==============================================================================

# Levels (Expect I(1): ADF/PP p > 0.05, KPSS p < 0.05)
lapply(as.data.frame(levels_ts), adf.test)
lapply(as.data.frame(levels_ts), pp.test)
lapply(as.data.frame(levels_ts), kpss.test)

# First Differences (log-returns/growth rates; percentage-point changes for EURIBOR)
diff_ts <- diff(levels_ts)
colnames(diff_ts) <- c("ld_HICP", "d_EURIBOR", "ld_IHYG", "ld_LPE")
plot(diff_ts, main = "Monthly Growth Rates & Rate Changes (First Differences)")

# First Differences (Expect I(0): ADF/PP p < 0.05, KPSS p > 0.05)
lapply(as.data.frame(diff_ts), adf.test)
lapply(as.data.frame(diff_ts), pp.test)
lapply(as.data.frame(diff_ts), kpss.test)

# ==============================================================================
# 3) OPTIMAL LAG SELECTION & JOHANSEN COINTEGRATION TEST (alpha = 5%)
# ==============================================================================

lag_sel <- VARselect(levels_ts, lag.max = 12, type = "const", exogen = covid_dum)
lag_sel$selection

# Use SC(n) for parsimony (ca.jo requires K >= 2)
K_opt <- max(2, as.numeric(lag_sel$selection["SC(n)"]))
K_opt

# Johansen Max-Eigenvalue Test
johansen_test <- ca.jo(levels_ts, type = "eigen", ecdet = "const",
                       spec = "longrun", K = K_opt, dumvar = covid_dum)
summary(johansen_test)

# ==============================================================================
# 4) VECM ESTIMATION, DIAGNOSTICS & STRUCTURAL ANALYSIS
# ==============================================================================

r_opt <- 1

# 4a) Maximum Likelihood VECM (Error Correction Terms & adjustment speeds)
vecm_ml <- tsDyn::VECM(levels_ts, lag = K_opt - 1, r = r_opt,
                       include = "const", estim = "ML", exogen = covid_dum)
summary(vecm_ml)

# 4b) Residual Diagnostics (via levels-VAR representation)
vecm_var <- vec2var(johansen_test, r = r_opt)

lapply(as.data.frame(resid(vecm_var)), function(x) bgtest(x ~ 1, order = 12))
serial.test(vecm_var, lags.pt = 12, type = "PT.asymptotic")
arch.test(vecm_var, lags.multi = 12)
jarque.bera.test(resid(vecm_var)[, "resids of l_LPE"])

# 4c) HC1-Robust Granger Causality on the Listed PE Equation (l_LPE)
vecm_ols <- cajorls(johansen_test, r = r_opt)
vecm_df  <- as.data.frame(vecm_ols$rlm$model[, -1])
eq_lpe   <- lm(vecm_ols$rlm$model[, 1][, "l_LPE.d"] ~ -1 + ., data = vecm_df)
V_hc     <- vcovHC(eq_lpe, type = "HC1")

# Individual HC-robust t-tests for all ECTs and short-run lags
coeftest(eq_lpe, vcov = V_hc)

# Joint Long-Run Granger Causality test (H0: all ECTs = 0)
names(coef(eq_lpe))
wald.test(b = coef(eq_lpe), Sigma = V_hc, Terms = 1:r_opt)

# 4d) Impulse Response Functions (12-month horizon, 90% Bootstrap CI)
plot(irf(vecm_var, impulse = "EURIBOR", response = "l_LPE", n.ahead = 12, boot = TRUE, ci = 0.90, ortho = TRUE),
     main = "VECM IRF: 3M Euribor Shock -> Listed PE")
plot(irf(vecm_var, impulse = "l_IHYG",  response = "l_LPE", n.ahead = 12, boot = TRUE, ci = 0.90, ortho = TRUE),
     main = "VECM IRF: European HY Credit Shock -> Listed PE")
plot(irf(vecm_var, impulse = "l_HICP",  response = "l_LPE", n.ahead = 12, boot = TRUE, ci = 0.90, ortho = TRUE),
     main = "VECM IRF: Inflation (HICP) Shock -> Listed PE")

# Robustness check: Order-independent Generalized IRF
plot(irf(vecm_var, impulse = "l_IHYG", response = "l_LPE", n.ahead = 12, boot = TRUE, ci = 0.90, ortho = FALSE),
     main = "Generalized IRF (Order-Independent): HY Credit -> Listed PE")

# 4e) Forecast Error Variance Decomposition (12-month horizon)
# Row 4 gives the variance decomposition of Listed PE (l_LPE)
fevd_12 <- fevd(vecm_var, n.ahead = 12)
round(fevd_12[4, ], 4)

gfevd <- genFEVD(vecm_var, n.ahead = 12)
colnames(gfevd) <- rownames(gfevd) <- colnames(levels_ts)
round(gfevd[4, ], 4)