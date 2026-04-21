#----------------------------------------------------------------------------------------------
# GARCH-EVT VaR ROLLING FORECAST & BACKTESTING FRAMEWORK
#----------------------------------------------------------------------------------------------
#
# This script implements a comprehensive pipeline for estimating and validating 
# Value-at-Risk (VaR) using a AR(1)-GJR-GARCH(1,1) and Extreme Value Theory (EVT) 
# approach, following the conditional EVT framework of McNeil & Frey (2000).
#
# THE WORKFLOW IS ORGANIZED INTO FOUR MAIN PHASES:
#
# 1. EXPLORATORY ANALYSIS:
#    - Loads Excel data (Equities, Commodities, and Cryptocurrencies).
#    - Computes logarithmic returns and standardizes price series.
#    - Performs statistical testing: Jarque-Bera (Normality) and Ljung-Box 
#      (Autocorrelation in returns and squared returns) to justify GARCH modeling.
#    - Exports descriptive statistics (Skewness, Kurtosis, etc.) to Excel.
#    - Produces TYPE 1 plot: daily log-returns of the assigned asset (Echaust Fig.1).
#
# 2. VOLATILITY MODELING (GARCH STAGE):
#    - Fits an AR(1)-GJR-GARCH(1,1) model to capture asymmetry (leverage effects) 
#      and volatility clustering.
#    - Extracts standardized residuals to isolate the i.i.d. innovation series.
#
# 3. TAIL ESTIMATION (EVT STAGE):
#    - Implements a dynamic Threshold Selection mechanism using several Tail Index 
#      estimators (e.g., dAMSE, eye, Hall, ...) via the 'tea' package.
#    - Fits a Generalized Pareto Distribution (GPD) to the peak-over-threshold exceedances.
#    - Computes the conditional VaR by extrapolating the tail of the innovation distribution.
#
# 4. ROLLING WINDOW FORECAST & BACKTESTING:
#    - Executes a rolling window forecast where the GARCH filter is estimated once per window and EVT is then applied across multiple threshold selection methods.
#    - Produces TYPE 2 plot: realised returns vs. all VaR estimates (Echaust Fig.2).
#    - Validates model accuracy through Kupiec UC and Christoffersen CC likelihood-ratio tests, implemented natively (GAS package not available for R >= 4.5).
#    - Evaluates performance via the Actual/Expected violations ratio (AE).
#
# NOTE ON GARCH SPECIFICATION:
#    Echaust & Just (2020) adopt a standard GARCH(1,1)-t. This implementation uses
#    AR(1)-GJR-GARCH(1,1)-t, which additionally captures the leverage effect (gamma).
#    This extension is appropriate for equity and crypto markets and must be disclosed
#    in the paper's methodology section.
#
# AUTHOR: [Miura Financial Research]
#----------------------------------------------------------------------------------------------


# ── INSTALL MISSING PACKAGES (run once, then comment out) ─────────────────────
# install.packages(c(
#   "tea", "evd", "xts", "zoo", "writexl", "readxl",
#   "Rcpp", "RcppArmadillo", "rugarch",
#   "tseries", "quantmod", "PerformanceAnalytics", "moments"
# ))
# ─────────────────────────────────────────────────────────────────────────────

library(tea)
library(evd)
library(xts)
library(zoo)
library(writexl)
library(readxl)
library(Rcpp)
library(RcppArmadillo)
library(rugarch)
library(tseries)
library(quantmod)
library(PerformanceAnalytics)
library(moments)
library(parallel)


#----------------------------------------------------------------------------------------------
# USER PARAMETERS — EDIT THESE BEFORE RUNNING
#----------------------------------------------------------------------------------------------
WORKING_DIR <- "C:/Users/User/Documents/MIURA_GARCH_EVT_VaR_2/Code"  
ASSET_SHEET <- 5        # Sheet: 1=SPY  2=QQQ  3=IWM  4=GLD  5=USO  6=DBA  7=BTC  8=ETH  9=XRP
ASSET_NAME <- "USO"    # Ticker label — used in all output file names and plot titles
WIN <- 1000     # Rolling window size (number of observations)
ALPHA <- 0.95     # VaR confidence level
N_CORES <- 5        # Parallel cores (or use parallel::detectCores() - 1)
DATA_PATH <- "DATASET_SOTTOSTANTI.xlsx"
#----------------------------------------------------------------------------------------------

if (!dir.exists(WORKING_DIR)) {
  stop(paste("Directory non trovata:", WORKING_DIR))
}
current_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
target_dir <- normalizePath(WORKING_DIR, winslash = "/", mustWork = TRUE)
if (current_dir != target_dir) {
  setwd(target_dir)
}
if (!dir.exists("plots")) dir.create("plots")

#----------------------------------------------------------------------------------------------
# SECTION 1 — EXPLORATORY ANALYSIS
# Descriptive statistics are computed on all 9 assets and saved to a shared Excel file.
# Each collaborator runs this section once; the output is the same for everyone.
#----------------------------------------------------------------------------------------------
ticker_names <- c("SPY", "QQQ", "IWM", "GLD", "USO", "DBA", "BTC", "ETH", "XRP")
data_list <- setNames(lapply(seq_along(ticker_names), function(i) read_excel(DATA_PATH, sheet = i)), ticker_names)

log_returns_list <- lapply(ticker_names, function(nm) {
  df <- data_list[[nm]]
  xts_obj <- xts(as.numeric(df[[2]]), order.by = as.Date(df[[1]]))
  ret <- diff(log(xts_obj))
  colnames(ret) <- nm
  ret
})

# Merge on the common date intersection for joint descriptive statistics
log_returns_xts <- na.omit(do.call(merge, log_returns_list))

results <- sapply(ticker_names, function(tkr) {
  ret <- log_returns_xts[, tkr]
  ret_cent <- ret - mean(ret)
  jb_test <- jarque.bera.test(ret)
  bl_ret <- Box.test(ret_cent, lag = 10, type = "Ljung-Box")
  bl_sq <- Box.test(ret_cent^2, lag = 10, type = "Ljung-Box")
  c(JB_stat = jb_test$statistic,
    JB_pvalue = jb_test$p.value,
    BL_ret_stat = bl_ret$statistic,
    BL_ret_pvalue = bl_ret$p.value,
    BL_sq_stat = bl_sq$statistic,
    BL_sq_pvalue = bl_sq$p.value)
})

stats_df <- data.frame(
  Asset = ticker_names,
  Mean = apply(log_returns_xts, 2, mean) * 100,
  Median = apply(log_returns_xts, 2, median) * 100,
  Std_Dev = apply(log_returns_xts, 2, sd) * 100,
  Skewness = apply(log_returns_xts, 2, skewness),
  Kurtosis = apply(log_returns_xts, 2, kurtosis),
  Excess_Kurtosis = apply(log_returns_xts, 2, function(x) kurtosis(x) - 3),
  row.names = NULL
)

results_df <- as.data.frame(t(results))
results_df$Asset <- rownames(results_df)
full_stats_df <- merge(stats_df, results_df, by = "Asset", sort = FALSE)
full_stats_df[-1] <- lapply(full_stats_df[-1], round, 4)
write_xlsx(full_stats_df, "stats_assets_excel.xlsx")
cat("Completed. Saved file: stats_assets_excel.xlsx\n")


#----------------------------------------------------------------------------------------------
# TYPE 1 PLOT — Daily log-returns of the assigned asset (Echaust Fig.1 style)
# Thin black line, white background, no grid. Uses the asset's full date range.
#----------------------------------------------------------------------------------------------
df_asset <- data_list[[ASSET_NAME]]
xts_asset <- xts(as.numeric(df_asset[[2]]), order.by = as.Date(df_asset[[1]]))
ret_asset <- na.omit(diff(log(xts_asset)))
ret_pct <- as.numeric(coredata(ret_asset)) * 100
dates_ret <- index(ret_asset)

png(file.path("plots", paste0("returns_", ASSET_NAME, ".png")),  width = 1800, height = 600, res = 150, bg = "white")
par(mar = c(3, 4.5, 2.5, 1))
plot(dates_ret, ret_pct,
     type = "l", lwd = 0.6, col = "black",
     xlab = "Date", ylab = "Log-Returns (%)",
     main = paste0(ASSET_NAME, " — Daily Log-Returns"),
     bty = "l", las = 1,
     cex.axis = 0.85, cex.lab = 0.95, cex.main = 1.0)
abline(h = 0, col = "grey60", lwd = 0.5)
dev.off()
cat(sprintf("TYPE 1 plot saved: plots/returns_%s.png\n", ASSET_NAME))


#----------------------------------------------------------------------------------------------
# SECTION 2 + 3 — GARCH-EVT CORE FUNCTION
#----------------------------------------------------------------------------------------------
# GARCH-EVT VALUE-AT-RISK (McNeil & Frey Approach)
#----------------------------------------------------------------------------------------------
# Estimates 1-day conditional VaR by filtering returns with GARCH and modelling the residual tail with a Generalized Pareto Distribution (GPD).
#
# INPUTS:
# - prices : Numeric vector of asset prices (WIN + 1 values).
# - window : Number of return observations used for fitting (min. 256).
# - alpha : VaR confidence level (e.g., 0.95 for 95% VaR).
# - method : Tail selection method from 'tea' package.
#             Valid: "dAMSE", "eye", "PS", "mindist.mad", "mindist.ks", "HW", "DK", "GH", "Himp", "RT", "danielsson", "gomes", "hall"
# - verbose : Logical; if TRUE prints step-by-step diagnostics.
#
# PROCESS (McNeil & Frey 2000, eqs. 2 and 10):
# 1. PRE-PROCESS : x_t = log(P_t / P_{t-1})  (log-returns)
# 2. GARCH FILTER : fit AR(1)-GJR-GARCH(1,1)-t; obtain mu_{t+1}, sigma_{t+1}
# 3. RESIDUALS : z_t = e_t / sigma_t  (approx. i.i.d.); keep left-tail values and transform: X = -z_t[z_t < 0]
# 4. THRESHOLD : apply tea method on X; obtain k (tail obs.) and u (threshold)
# 5. GPD FIT : fit GPD(xi, beta) on { X_i - u | X_i > u }
# 6. QUANTILE : tail_p = (1-alpha)/(k/n);  z_q from McNeil & Frey eq.(10)
# 7. VaR : VaR = mu_{t+1} - sigma_{t+1} * z_q
#
# OUTPUT (list): VaR, var_pct, xi, beta, u, z_q
#----------------------------------------------------------------------------------------------
GARCH_EVT_VaR <- function(prices, window = 500, method, alpha = 0.95, verbose = FALSE) {
  valid_methods <- c("dAMSE", "eye", "PS", "mindist.mad", "mindist.ks", "HW", "DK", "GH", "Himp", "RT", "danielsson", "gomes", "hall")

  if (!(method %in% valid_methods))
    stop(sprintf("Invalid 'method'. Choose one of: %s", paste(valid_methods, collapse = ", ")))
  if (!is.numeric(alpha) || length(alpha) != 1 || alpha < 0.9 || alpha >= 1)
    stop("'alpha' must be a single number in [0.9, 1).")
  if (!is.numeric(window) || length(window) != 1 || window <= 255)
    stop("'window' must be an integer > 255.")

  p <- as.numeric(prices)
  x <- diff(log(p))
  x <- na.omit(x)
  if (length(x) < window)
    stop("Insufficient number of observations: must be >= window.")
  xw <- tail(x, window)

  # AR(1)-GJR-GARCH(1,1) with Student-t innovations
  spec1 <- ugarchspec(
    variance.model = list(model = "gjrGARCH", garchOrder = c(1, 1)),
    mean.model = list(armaOrder = c(1, 0), include.mean = TRUE),
    distribution.model = "std"
  )

  fit <- ugarchfit(spec = spec1, data = xw, solver = "hybrid")
  fcst <- ugarchforecast(fit, n.ahead = 1)
  mu.hatfcst <- as.numeric(rugarch::fitted(fcst))
  sigma.hatfcst <- as.numeric(rugarch::sigma(fcst))

  # Standardised residuals; use left tail and turn it into positive losses
  residualsGARCH <- as.numeric(rugarch::residuals(fit, standardize = TRUE))
  z <- -residualsGARCH[residualsGARCH < 0]

  # Threshold selection via 'tea'
  tea_result <- switch(method,
    "dAMSE" = dAMSE(z),
    "eye" = eye(z),
    "PS" = PS(z),
    "mindist.mad" = mindist(z, method = "mad"),
    "mindist.ks" = mindist(z, method = "ks"),
    "HW" = HW(z),
    "DK" = DK(z),
    "GH" = GH(z),
    "Himp" = Himp(z),
    "RT" = RT(z),
    "danielsson" = danielsson(z),
    "gomes" = gomes(z),
    "hall" = hall(z)
  )
  k <- tea_result$k0
  u <- tea_result$threshold

  if (is.null(k) || !is.finite(k) || k < 5)
    stop(sprintf("Method '%s' returned an invalid k0 (%s). Minimum required: 5.", method, k))

  y <- z[z > u] - u
  k_eff <- sum(z > u)
  n_evt <- length(z)
  
  if (k_eff < 5)
    stop(sprintf("Method '%s' produced too few exceedances above threshold (%d).", method, k_eff))
  tail_prob <- (1 - alpha) / (k_eff / n_evt)
  if (length(y) < 10)
    stop(sprintf("Too few exceedances (%d) for stable GPD fit.", length(y)))

  fit_gpd <- tryCatch(
    fpot(y, threshold = 0, model = "gpd"),
    error = function(e) tryCatch(fpot(y, threshold = 0, model = "gpd", std.err = FALSE),error = function(e2) NULL)
  )
  if (is.null(fit_gpd))
    stop("GPD fit failed: singular information matrix even with std.err = FALSE.")

  xi <- as.numeric(fit_gpd$estimate["shape"])
  beta <- as.numeric(fit_gpd$estimate["scale"])

  # McNeil & Frey eq.(10) — floating-point safe for xi -> 0
  z_q <- if (abs(xi) < 1e-8) {
    u - beta * log(tail_prob)
  } else {
    u + (beta / xi) * (tail_prob^(-xi) - 1)
  }
  VaR <- mu.hatfcst - sigma.hatfcst * z_q
  var_simple <- 100 * (1 - exp(-VaR))

  if (verbose) {
    cat(sprintf("1-day %d%% VaR: %.4f%% | method: %s | k=%d | u=%.4f | xi=%.4f | beta=%.4f | z_q=%.4f\n", as.integer(alpha * 100), var_simple, method, k_eff, u, xi, beta, z_q))
  }

  return(invisible(list(VaR = VaR,var_pct = var_simple,xi = xi,beta = beta,u = u,z_q = z_q)))
}


#----------------------------------------------------------------------------------------------
# SECTION 4 — ROLLING WINDOW FORECAST
# GARCH is run once per window, then EVT is applied across threshold methods
#----------------------------------------------------------------------------------------------
# FUNCTIONS
#----------------------------------------------------------------------------------------------
# GARCH FILTER ONLY — run once per rolling window
#----------------------------------------------------------------------------------------------
GARCH_filter_only <- function(prices, window = 500) {
  p <- as.numeric(prices)
  x <- diff(log(p))
  x <- na.omit(x)
  if (length(x) < window)
    stop("Insufficient number of observations: must be >= window.")
  xw <- tail(x, window)
  spec1 <- ugarchspec(
    variance.model = list(model = "gjrGARCH", garchOrder = c(1, 1)),
    mean.model = list(armaOrder = c(1, 0), include.mean = TRUE),
    distribution.model = "std"
  )

  fit <- ugarchfit(spec = spec1, data = xw, solver = "hybrid")
  fcst <- ugarchforecast(fit, n.ahead = 1)
  mu.hatfcst <- as.numeric(rugarch::fitted(fcst))
  sigma.hatfcst <- as.numeric(rugarch::sigma(fcst))
  residualsGARCH <- as.numeric(rugarch::residuals(fit, standardize = TRUE))
  z <- -residualsGARCH[residualsGARCH < 0]
  list(mu = mu.hatfcst, sigma = sigma.hatfcst, z = z)
}
#----------------------------------------------------------------------------------------------
# EVT ONLY — run once per threshold method, reusing the same GARCH residuals
#----------------------------------------------------------------------------------------------
EVT_from_z <- function(z, mu, sigma, method, alpha = 0.95, verbose = FALSE) {
  valid_methods <- c("dAMSE", "eye", "PS", "mindist.mad", "mindist.ks", "HW", "DK", "GH", "Himp", "RT", "danielsson", "gomes", "hall")
  if (!(method %in% valid_methods))
    stop(sprintf("Invalid 'method'. Choose one of: %s", paste(valid_methods, collapse = ", ")))
  if (length(z) < 20)
    stop("Too few left-tail residuals for EVT.")
  
  tea_result <- switch(method,
                       "dAMSE" = dAMSE(z),
                       "eye" = eye(z),
                       "PS" = PS(z),
                       "mindist.mad" = mindist(z, method = "mad"),
                       "mindist.ks" = mindist(z, method = "ks"),
                       "HW" = HW(z),
                       "DK" = DK(z),
                       "GH" = GH(z),
                       "Himp" = Himp(z),
                       "RT" = RT(z),
                       "danielsson" = danielsson(z),
                       "gomes" = gomes(z),
                       "hall" = hall(z)
  )
  
  k <- tea_result$k0
  u <- tea_result$threshold
  if (is.null(k) || !is.finite(k) || k < 5)
    stop(sprintf("Method '%s' returned an invalid k0 (%s). Minimum required: 5.", method, k))
  
  y <- z[z > u] - u
  k_eff <- sum(z > u)
  n_evt <- length(z)
  if (k_eff < 5)
    stop(sprintf("Method '%s' produced too few exceedances above threshold (%d).", method, k_eff))
  if (length(y) < 10)
    stop(sprintf("Too few exceedances (%d) for stable GPD fit.", length(y)))
  
  tail_prob <- (1 - alpha) / (k_eff / n_evt)
  
  fit_gpd <- tryCatch(
    fpot(y, threshold = 0, model = "gpd"),
    error = function(e) tryCatch(fpot(y, threshold = 0, model = "gpd", std.err = FALSE), error = function(e2) NULL)
  )
  if (is.null(fit_gpd))
    stop("GPD fit failed: singular information matrix even with std.err = FALSE.")
  
  xi <- as.numeric(fit_gpd$estimate["shape"])
  beta <- as.numeric(fit_gpd$estimate["scale"])
  z_q <- if (abs(xi) < 1e-8) {
    u - beta * log(tail_prob)
  } else {
    u + (beta / xi) * (tail_prob^(-xi) - 1)
  }
  VaR <- mu - sigma * z_q
  var_loss <- -VaR
  if (verbose) {
    cat(sprintf("1-day %d%% VaR loss: %.4f | method: %s | k=%d | u=%.4f | xi=%.4f | beta=%.4f | z_q=%.4f\n", as.integer(alpha * 100), var_loss, method, k_eff, u, xi, beta, z_q))
  }
  invisible(list(VaR = VaR, var_loss = var_loss, xi = xi, beta = beta, u = u, z_q = z_q))
}
#----------------------------------------------------------------------------------------------
# SECTION 4 — ROLLING WINDOW FORECAST
#----------------------------------------------------------------------------------------------
thr_methods <- c("dAMSE", "eye", "PS", "mindist.mad", "mindist.ks", "HW", "GH", "Himp", "hall")
prices_df <- data_list[[ASSET_NAME]]
prices_vec <- as.numeric(prices_df[[2]])
dates_vec <- as.Date(prices_df[[1]])

# realized losses as positive values
x_all <- -diff(log(prices_vec))
dates_x <- dates_vec[-1]
T_tot <- length(x_all)
n_out <- T_tot - WIN

cat(sprintf("\nAsset: %s | Total obs: %d | Window: %d | Out-of-sample steps: %d\n", ASSET_NAME, T_tot, WIN, n_out))

log_file <- paste0("parallel_log_", ASSET_NAME, ".txt")
writeLines(paste("Start:", Sys.time(), "| Asset:", ASSET_NAME), log_file)

# preallocate result matrix
VaR_mat <- matrix(NA_real_, nrow = n_out, ncol = length(thr_methods))
colnames(VaR_mat) <- paste0("VaR_", thr_methods)
last_valid <- setNames(as.list(rep(NA_real_, length(thr_methods))), thr_methods)

for (i in seq_len(n_out)) {
  if (i == 1 || i %% 25 == 0 || i == n_out) {
    cat(sprintf("[%s] Window %d / %d completed (%.1f%%)\n", format(Sys.time(), "%H:%M:%S"), i, n_out, 100 * i / n_out))
    flush.console()
  }
  
  prices_window <- prices_vec[i:(i + WIN)]
  
  garch_out <- tryCatch(
    withCallingHandlers(
      GARCH_filter_only(prices = prices_window, window = WIN),
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) {
      cat(sprintf("ERR | GARCH | step %d | %s\n", i, e$message), file = log_file, append = TRUE)
      NULL
    }
  )
  
  if (is.null(garch_out)) {
    for (m in seq_along(thr_methods)) {
      VaR_mat[i, m] <- last_valid[[thr_methods[m]]]
    }
    next
  }
  
  mu_i <- garch_out$mu
  sigma_i <- garch_out$sigma
  z_i <- garch_out$z
  
  # EVT per method on the same GARCH-filtered residuals
  for (m in seq_along(thr_methods)) {
    thr_method <- thr_methods[m]
    
    out <- tryCatch(
      withCallingHandlers(
        EVT_from_z(z = z_i,
                   mu = mu_i,
                   sigma = sigma_i,
                   method = thr_method,
                   alpha = ALPHA,
                   verbose = FALSE),
        warning = function(w) invokeRestart("muffleWarning")
      ),
      error = function(e) {
        cat(sprintf("ERR | %s | step %d | %s\n", thr_method, i, e$message), file = log_file, append = TRUE)
        NULL
      }
    )
    
    if (!is.null(out) && is.finite(out$var_loss))
      last_valid[[thr_method]] <- out$var_loss
    VaR_mat[i, m] <- last_valid[[thr_method]]
  }
}

cat(sprintf("Rolling forecast complete. Asset: %s\n", ASSET_NAME))
VaR_xts <- xts(VaR_mat, order.by = dates_x[(WIN + 1):T_tot])
realized_xts <- xts(x_all[(WIN + 1):T_tot], order.by = dates_x[(WIN + 1):T_tot])
colnames(realized_xts) <- "realized_loss"
out_dates <- index(realized_xts)
realized_vec <- as.numeric(coredata(realized_xts))

cat("\n-- Non-NA counts per method --\n")
print(colSums(!is.na(coredata(VaR_xts))))
write.zoo(VaR_xts, file = paste0("VaR_rolling_forecasts_", ASSET_NAME, ".csv"), sep = ",")
write.zoo(realized_xts, file = paste0("realized_losses_", ASSET_NAME, ".csv"), sep = ",")
write_xlsx(list(VaR_forecasts = data.frame(Date = out_dates, coredata(VaR_xts)), Realized_losses = data.frame(Date = out_dates, coredata(realized_xts))), path = paste0("VaR_rolling_results_", ASSET_NAME, ".xlsx"))
cat(sprintf("Saved: VaR_rolling_results_%s.xlsx\n", ASSET_NAME))

#----------------------------------------------------------------------------------------------
# TYPE 2 PLOT — Realised returns vs. VaR estimates (Echaust Fig.2 style)
# All threshold methods shown on a single plot: returns in light grey, each VaR line in a distinct colour, violations marked with filled circles.
#----------------------------------------------------------------------------------------------
METHOD_COLORS <- c(
  dAMSE = "#E74C3C",         # red
  eye = "#2980B9",           # blue
  PS = "#27AE60",            # green
  mindist.mad = "#8E44AD",   # purple
  mindist.ks = "#E67E22",    # orange
  HW = "#16A085",            # teal
  GH = "#D35400",            # dark orange
  Himp = "#C0392B",          # dark red
  hall = "#2471A3"           # steel blue
)
ret_plot_pct <- -realized_vec * 100   # convert loss series to return series (%)

# VaR lines in return space: negative values = loss thresholds
var_mat <- sapply(thr_methods, function(nm) { -as.numeric(coredata(VaR_xts[, paste0("VaR_", nm)])) * 100})
y_lim <- range(c(ret_plot_pct, var_mat), na.rm = TRUE)
y_pad <- diff(y_lim) * 0.08
y_lim <- c(y_lim[1] - y_pad, y_lim[2] + y_pad)
fname_type2 <- file.path("plots", paste0("VaR_backtest_", ASSET_NAME, "_", round(ALPHA * 100), "pct.png"))
png(fname_type2, width = 2400, height = 850, res = 150, bg = "white")
layout(matrix(c(1, 2), nrow = 1), widths = c(5.8, 1.2))
par(mar = c(5.2, 4.5, 3, 1.5))

plot(out_dates, ret_plot_pct,
     type = "l", lwd = 0.5, col = "grey72",
     ylim = y_lim,
     xlab = "Date",
     ylab = "Log-Returns / VaR (%)",
     main = sprintf("%s — Realised Returns vs. %.0f%% Conditional VaR  |  Window = %d obs.", ASSET_NAME, ALPHA * 100, WIN),
     bty = "l", las = 1,
     cex.axis = 0.85, cex.lab = 0.95, cex.main = 0.95)
abline(h = 0, col = "grey50", lwd = 0.4, lty = 2)

for (nm in thr_methods)
  lines(out_dates, var_mat[, nm], col = METHOD_COLORS[nm], lwd = 1.4)

# Violations: days where realised loss exceeded the VaR estimate
for (nm in thr_methods) {
  var_loss <- as.numeric(coredata(VaR_xts[, paste0("VaR_", nm)]))
  viol_idx <- which(is.finite(var_loss) & realized_vec > var_loss)
  if (length(viol_idx) > 0)
    points(out_dates[viol_idx], ret_plot_pct[viol_idx], pch = 16, cex = 0.55, col = METHOD_COLORS[nm])
}

par(mar = c(5.2, 0.5, 3, 0.5))
plot.new()
legend("center",
       legend = c("Realised Returns", thr_methods),
       col = c("grey72", METHOD_COLORS[thr_methods]),
       lwd = c(0.8, rep(1.4, length(thr_methods))),
       lty = 1,
       cex = 0.80,
       bty = "n")

dev.off()
cat(sprintf("TYPE 2 plot saved: %s\n", basename(fname_type2)))


#----------------------------------------------------------------------------------------------
# SECTION 5 — BACKTESTING
# Kupiec (1995) Unconditional Coverage (UC) and Christoffersen (1998) Conditional Coverage (CC = UC + Independence).
# Implemented natively from the original likelihood-ratio statistics.
# GAS::BacktestVaR is not available for R >= 4.5 and is therefore not used.
#----------------------------------------------------------------------------------------------
BacktestVaR_manual <- function(realized, var_hat, alpha) {
  p0 <- 1 - alpha
  hit <- as.integer(realized > var_hat)
  T_obs <- length(hit)
  n1 <- sum(hit)
  n0 <- T_obs - n1
  p_hat <- n1 / T_obs

  # Kupiec (1995) UC: LR_uc ~ chi^2(1) under H0: p_hat = p0
  LR_uc <- if (n1 == 0 || n1 == T_obs) NA else 2 * (n1 * log(p_hat / p0) + n0 * log((1 - p_hat) / (1 - p0)))
  pval_uc <- if (is.na(LR_uc)) NA else pchisq(LR_uc, df = 1, lower.tail = FALSE)

  # Christoffersen (1998) independence: transition counts
  n00 <- sum(hit[-T_obs] == 0 & hit[-1] == 0)
  n01 <- sum(hit[-T_obs] == 0 & hit[-1] == 1)
  n10 <- sum(hit[-T_obs] == 1 & hit[-1] == 0)
  n11 <- sum(hit[-T_obs] == 1 & hit[-1] == 1)

  pi01 <- if ((n00 + n01) > 0) n01 / (n00 + n01) else 0
  pi11 <- if ((n10 + n11) > 0) n11 / (n10 + n11) else 0
  pi <- (n01 + n11) / (T_obs-1)

  LR_ind <- tryCatch({
    L_u <- sum(c(
      if (pi01 > 0 & pi01 < 1) n00 * log(1 - pi01) + n01 * log(pi01) else 0,
      if (pi11 > 0 & pi11 < 1) n10 * log(1 - pi11) + n11 * log(pi11) else 0
    ))
    L_r <- if (pi > 0 & pi < 1)
      (n00 + n10) * log(1 - pi) + (n01 + n11) * log(pi) else 0
    -2 * (L_r - L_u)
  }, error = function(e) NA)
  pval_ind <- if (is.na(LR_ind)) NA else pchisq(LR_ind, df = 1, lower.tail = FALSE)
  
  # CC: LR_cc = LR_uc + LR_ind ~ chi^2(2)
  LR_cc   <- if (!is.na(LR_uc) && !is.na(LR_ind)) LR_uc + LR_ind else NA
  pval_cc <- if (is.na(LR_cc)) NA else
    pchisq(LR_cc, df = 2, lower.tail = FALSE)

  AE <- p_hat / p0   # Actual/Expected ratio: ~1 = correct calibration

  list(N = T_obs,
       Violations = n1,
       Viol_pct = round(100 * p_hat, 4),
       Expected_pct = round(100 * p0, 4),
       UC_stat = round(LR_uc, 4),
       UC_pval = round(pval_uc, 4),
       IND_stat = round(LR_ind, 4),
       IND_pval = round(pval_ind, 4),
       CC_stat = round(LR_cc, 4),
       CC_pval = round(pval_cc, 4),
       AE = round(AE, 4),
       UC_pass = if (!is.na(pval_uc)) pval_uc > 0.05 else NA,
       IND_pass = if (!is.na(pval_ind)) pval_ind > 0.05 else NA,
       CC_pass = if (!is.na(pval_cc)) pval_cc > 0.05 else NA)
}

backtest_df <- do.call(rbind, lapply(thr_methods, function(m) {
  var_vec <- as.numeric(coredata(VaR_xts[, paste0("VaR_", m)]))
  valid <- is.finite(realized_vec) & is.finite(var_vec)
  bt <- BacktestVaR_manual(realized_vec[valid], var_vec[valid], alpha = ALPHA)
  data.frame(Method = m, as.data.frame(bt), stringsAsFactors = FALSE)
}))

cat(sprintf("\n%s\nBACKTEST RESULTS — %s  |  alpha = %.2f  |  window = %d\n%s\n", strrep("=", 90), ASSET_NAME, ALPHA, WIN, strrep("=", 90)))
print(backtest_df[, c("Method", "N", "Violations", "Viol_pct", "Expected_pct", "UC_stat", "UC_pval", "IND_stat", "IND_pval", "CC_stat", "CC_pval", "AE", "UC_pass", "IND_pass", "CC_pass")], row.names = FALSE)

write_xlsx(backtest_df, path = paste0("backtest_results_", ASSET_NAME, ".xlsx"))
cat(sprintf("\nSaved: backtest_results_%s.xlsx\n", ASSET_NAME))

passed <- backtest_df[
  !is.na(backtest_df$UC_pass) & backtest_df$UC_pass &
  !is.na(backtest_df$CC_pass) & backtest_df$CC_pass, "Method"]
cat("\nMethods passing both UC and CC:",
    if (length(passed) > 0) paste(passed, collapse = ", ") else "none", "\n")

cat("\nDone. All outputs saved in working directory and /plots sub-folder.\n")