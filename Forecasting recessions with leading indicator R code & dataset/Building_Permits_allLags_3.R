#install.packages("lubridate")
library(lubridate)
library(ggplot2)
library(readxl)
library(dplyr)

##########################################################

set.seed(123)
#path<- "Dati_scaricati_FRED.xlsx"
path<- "C:\\Users\\115878\\Desktop2\\Desktop\\MIURA-Quant\\miura-forecast yield curve\\Dati_scaricati_FRED (3).xlsx"


#read_excel(path, sheet = "buildingPermits")
USRECD_modificato_Monthly<-read_excel(path, sheet ="USRECD_modificato_Monthly")
building_permits<-read_excel(path, sheet = "buildingPermits")

#setting date
USRECD_modificato_Monthly$observation_date <- ymd(USRECD_modificato_Monthly$observation_date)
building_permits$observation_date <- ymd(building_permits$observation_date)

start = ymd('2000-12-01'); 
end= ymd('2025-06-01')
#Selezione dati in modo che partano tutti dalla stessa data
USRECD_modificato_Monthly = USRECD_modificato_Monthly[c(USRECD_modificato_Monthly$observation_date >= start & USRECD_modificato_Monthly$observation_date <= end),]
building_permits = building_permits[c(building_permits$observation_date >= start & building_permits$observation_date <= end), ]

cat("Righe USREC prima allineamento:", nrow(USRECD_modificato_Monthly), "\n")
cat("Righe Building Permits prima allineamento:", nrow(building_permits), "\n")

str(USRECD_modificato_Monthly$observation_date)
str(building_permits$observation_date)

#################################################

building_permits$var = building_permits$PERMIT / dplyr::lag(building_permits$PERMIT) - 1
building_permits$var[1]=building_permits$var[2]

#recessioni
UsRec=USRECD_modificato_Monthly$USREC *-1#correzione perché abbiamo segnalato al contrario le recessioni
USRECD_modificato_Monthly$USREC=UsRec

# Allineamento esplicito per data (obbligatorio)
building_permits <- building_permits[building_permits$observation_date %in% USRECD_modificato_Monthly$observation_date, ]
building_permits <- building_permits[order(building_permits$observation_date), ]
USRECD_modificato_Monthly <- USRECD_modificato_Monthly[order(USRECD_modificato_Monthly$observation_date), ]

# Controllo allineamento
stopifnot(nrow(USRECD_modificato_Monthly) == nrow(building_permits))
stopifnot(all(USRECD_modificato_Monthly$observation_date == building_permits$observation_date))

# --- Recession shading intervals (start/end) ---
make_recession_periods <- function(dates, flag01){
  stopifnot(length(dates) == length(flag01))
  r <- rle(flag01 == 1)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  idx <- which(r$values)
  
  data.frame(
    xmin = dates[starts[idx]],
    xmax = dates[ends[idx]] %m+% months(1)  # cover the full last recession month
  )
}
recession_flag <- as.integer(USRECD_modificato_Monthly$USREC == -1)
recession_periods <- make_recession_periods(
  USRECD_modificato_Monthly$observation_date,
  recession_flag
)

x11()
ggplot(building_permits, aes(x = observation_date, y = as.numeric(var))) +
  geom_rect(
    data = recession_periods,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE,
    fill = "grey90",
    alpha = 0.6
  ) +
  geom_line(linewidth = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  labs(
    title = "Building Permits - Monthly Change (MoM)",
    subtitle = "var = PERMIT / lag(PERMIT) - 1",
    x = "Date",
    y = "Monthly change"
  ) +
  theme_minimal()

###############################
# TEST SOGLIE (sul campione allineato)
# Calcolo quantili sul campione effettivamente usato nel test
P5  <- quantile(building_permits$var, 0.05, na.rm = TRUE)
P10 <- quantile(building_permits$var, 0.10, na.rm = TRUE)
P15 <- quantile(building_permits$var, 0.15, na.rm = TRUE)
P20 <- quantile(building_permits$var, 0.20, na.rm = TRUE)
P25 <- quantile(building_permits$var, 0.25, na.rm = TRUE)

signal_P5  <- ifelse(building_permits$var <= P5,  -1, 0)
signal_P10 <- ifelse(building_permits$var <= P10, -1, 0)
signal_P15 <- ifelse(building_permits$var <= P15, -1, 0)
signal_P20 <- ifelse(building_permits$var <= P20, -1, 0)
signal_P25 <- ifelse(building_permits$var <= P25, -1, 0)

cat("Quota segnale P5  :", mean(signal_P5  == -1, na.rm = TRUE), "\n")
cat("Quota segnale P10 :", mean(signal_P10 == -1, na.rm = TRUE), "\n")
cat("Quota segnale P15 :", mean(signal_P15 == -1, na.rm = TRUE), "\n")
cat("Quota segnale P20 :", mean(signal_P20 == -1, na.rm = TRUE), "\n")
cat("Quota segnale P25 :", mean(signal_P25 == -1, na.rm = TRUE), "\n")
cat("Quota recessioni  :", mean(USRECD_modificato_Monthly$USREC == -1, na.rm = TRUE), "\n")

# Parameters
T <- nrow(USRECD_modificato_Monthly)  # always defined after alignment
Nsim <- 1000
B <- 8
lags <- c(1, 6, 12)
bootstrap_label <- paste0("Block bootstrap (B = ", B, ", Nsim = ", Nsim, ")")
lags_label <- paste0("Tested lags: ", paste(lags, collapse = ", "), " months")

#Predittore reale
recession <- USRECD_modificato_Monthly$USREC

#=== P&L reale con lag 12 ===
#shifted_real <- c(rep(NA, Lag), real_predictor[1:(T-Lag)])
#result_real <- recession * shifted_real
#result_real[is.na(result_real)] <- 0
#PnL_real <- cumsum(result_real)

#sostituisco con una funzione, piu facile da richiamare
#=== Funzione P&L ===
compute_pnl <- function(predictor, recession, Lag){
  stopifnot(length(predictor) == length(recession))
  T_local <- length(predictor)
  stopifnot(Lag < T_local)
  
  shifted <- c(rep(NA, Lag), predictor[1:(T_local - Lag)])
  temp <- recession * shifted
  temp[is.na(temp)] <- 0
  cumsum(temp)
}

#=== Funzione block bootstrap ===
blockBootstrap <- function(series, T, B, Nsim){
  out <- matrix(NA, nrow = T, ncol = Nsim)
  for(i in 1:Nsim){
    idx <- base::sample(1:(T - B + 1), ceiling(T / B), replace = TRUE)
    blocks <- unlist(lapply(idx, function(j) series[j:(j + B - 1)]))
    out[, i] <- blocks[1:T]
  }
  return(out)
}
# ==========================================
# ROBUSTEZZA SOGLIE: prova più quantili
# ==========================================
threshold_probs <- c(0.05, 0.10, 0.15, 0.20, 0.25)
threshold_results <- data.frame(
  prob = threshold_probs,
  threshold_value = NA_real_,
  signal_rate = NA_real_,
  perc_lag1 = NA_real_,
  perc_lag6 = NA_real_,
  perc_lag12 = NA_real_
)

for (k in seq_along(threshold_probs)) {
  p <- threshold_probs[k]
  thr <- quantile(building_permits$var, probs = p, na.rm = TRUE)
  signal_k <- -1 * (building_permits$var <= thr)
  
  real_predictor_k <- signal_k
  recession_k <- USRECD_modificato_Monthly$USREC
  T_k <- length(real_predictor_k)
  
  sim_matrix_k <- blockBootstrap(real_predictor_k, T_k, B, Nsim)
  
  PnL_real_list_k <- lapply(lags, function(L) {
    compute_pnl(real_predictor_k, recession_k, L)
  })
  
  PnL_random_list_k <- lapply(lags, function(L) {
    apply(sim_matrix_k, 2, function(x) {
      compute_pnl(x, recession_k, L)
    })
  })
  
  PnL_real_up_list_k <- vector("list", length(lags))
  PnL_random_up_list_k <- vector("list", length(lags))
  
  for (i in seq_along(lags)) {
    mean_random_k <- rowMeans(PnL_random_list_k[[i]])
    PnL_random_up_list_k[[i]] <- sweep(PnL_random_list_k[[i]], 1, mean_random_k, "-")
    PnL_real_up_list_k[[i]] <- PnL_real_list_k[[i]] - mean_random_k
  }
  
  terminal_real_k <- sapply(PnL_real_up_list_k, function(x) x[T_k])
  terminal_random_1_k <- PnL_random_up_list_k[[1]][T_k, ]
  terminal_random_6_k <- PnL_random_up_list_k[[2]][T_k, ]
  terminal_random_12_k <- PnL_random_up_list_k[[3]][T_k, ]
  
  threshold_results$threshold_value[k] <- as.numeric(thr)
  threshold_results$signal_rate[k] <- mean(signal_k == -1, na.rm = TRUE)
  threshold_results$perc_lag1[k] <- mean(terminal_random_1_k <= terminal_real_k[1])
  threshold_results$perc_lag6[k] <- mean(terminal_random_6_k <= terminal_real_k[2])
  threshold_results$perc_lag12[k] <- mean(terminal_random_12_k <= terminal_real_k[3])
}

print(threshold_results)
# ==========================================
# ABSOLUTE THRESHOLDS
# ==========================================
absolute_thresholds <- c(1000, 1200, 1400, 1600, 1800, 2000, 2200, 2400)   # <-- metti qui i tuoi valori assoluti
# ==========================================
# ==========================================
# CREATE ONE P&L PLOT + ONE HISTOGRAM PER THRESHOLD
# Thresholds = quantiles (threshold_probs) + absolute_thresholds
# ==========================================

# (A) Build threshold list: quantiles on var + absolute thresholds on PERMIT
quantile_threshold_values <- as.numeric(quantile(building_permits$var, probs = threshold_probs, na.rm = TRUE))
quantile_threshold_labels <- paste0("MoM quantile ", threshold_probs * 100, "% (thr=", round(quantile_threshold_values, 4), ")")

absolute_threshold_values <- as.numeric(absolute_thresholds)
absolute_threshold_labels <- paste0("PERMIT absolute thr=", round(absolute_threshold_values, 4))

all_threshold_values <- c(quantile_threshold_values, absolute_threshold_values)
all_threshold_labels <- c(quantile_threshold_labels, absolute_threshold_labels)

# NEW: type tells which variable the threshold applies to
all_threshold_type <- c(rep("var", length(quantile_threshold_values)), rep("PERMIT", length(absolute_threshold_values)))
cat("Quantile thresholds (var):", paste(round(quantile_threshold_values, 4), collapse=", "), "\n")
cat("Absolute thresholds (PERMIT):", paste(round(absolute_threshold_values, 4), collapse=", "), "\n")

# (B) Fixed objects reused in every loop
recession <- USRECD_modificato_Monthly$USREC
sample_label <- paste0("Sample: ", format(start, "%Y-%m"), " / ", format(end, "%Y-%m"))
bootstrap_label <- paste0("Block bootstrap (B = ", B, ", Nsim = ", Nsim, ")")

# (C) Loop over thresholds
for (k in seq_along(all_threshold_values)) {
  
  thr_k <- all_threshold_values[k]
  threshold_label <- paste0("Threshold: ", all_threshold_labels[k])
  
  # predictor for THIS threshold
  if (all_threshold_type[k] == "var") {
    real_predictor <- -1 * (building_permits$var <= thr_k)
  } else {
    real_predictor <- -1 * (building_permits$PERMIT <= thr_k)
  }
  T <- length(real_predictor)
  
  # randomized predictors (block bootstrap)
  sim_matrix <- blockBootstrap(real_predictor, T, B, Nsim)
  
  # P&L paths
  PnL_real_list <- lapply(lags, function(L) compute_pnl(real_predictor, recession, L))
  PnL_random_list <- lapply(lags, function(L) {
    apply(sim_matrix, 2, function(x) compute_pnl(x, recession, L))
  })
  
  # drift adjustment
  PnL_real_up_list <- vector("list", length(lags))
  PnL_random_up_list <- vector("list", length(lags))
  for (i in seq_along(lags)) {
    mean_random <- rowMeans(PnL_random_list[[i]])
    PnL_random_up_list[[i]] <- sweep(PnL_random_list[[i]], 1, mean_random, "-")
    PnL_real_up_list[[i]] <- PnL_real_list[[i]] - mean_random
  }
  
  # y-limits for THIS threshold
  y_min <- min(sapply(PnL_real_up_list, min), sapply(PnL_random_up_list, min))
  y_max <- max(sapply(PnL_real_up_list, max), sapply(PnL_random_up_list, max))
  
  # -----------------------------
  # Plot 1: P&L
  # -----------------------------
  x11()
  plot(PnL_real_up_list[[1]], type = "l", col = "red", lwd = 2,
       main = "Building Permits -> US Recessions: cumulative score vs randomized simulations",
       sub  = paste(sample_label, "|", threshold_label, "|", bootstrap_label),
       xlab = "Time index (months in the aligned sample)",
       ylab = "Cumulative score (drift-adjusted)",
       ylim = c(y_min, y_max))
  
  for (j in 1:Nsim) {
    lines(PnL_random_up_list[[1]][, j], col = rgb(0.7, 0.7, 0.7, 0.2))
  }
  
  lines(PnL_real_up_list[[2]], col = "blue", lwd = 2)
  lines(PnL_real_up_list[[3]], col = "darkgreen", lwd = 2)
  
  mtext("Grey lines = randomized simulations (shown only for Lag 1)", side = 3, line = 0.2, cex = 0.75)
  legend("topleft",
         legend = c("Actual - Lag 1 month", "Actual - Lag 6 months", "Actual - Lag 12 months"),
         col = c("red", "blue", "darkgreen"),
         lwd = 2,
         bty = "n")
  
  # -----------------------------
  # Plot 2: Histogram (Lag 1)
  # -----------------------------
  terminal_random_1 <- PnL_random_up_list[[1]][T, ]
  terminal_random_6 <- PnL_random_up_list[[2]][T, ]
  terminal_random_12 <- PnL_random_up_list[[3]][T, ]
  
  terminal_real_1 <- PnL_real_up_list[[1]][T]
  terminal_real_6 <- PnL_real_up_list[[2]][T]
  terminal_real_12 <- PnL_real_up_list[[3]][T]
  
  perc_1 <- mean(terminal_random_1 <= terminal_real_1)
  perc_6 <- mean(terminal_random_6 <= terminal_real_6)
  perc_12 <- mean(terminal_random_12 <= terminal_real_12)
  
  x11()
  hist(terminal_random_1, breaks = 40, col = "grey",
       main = "Distribution of randomized terminal score (Lag 1)",
       sub  = paste(sample_label, "|", threshold_label, "|", bootstrap_label),
       xlab = "Randomized terminal score (drift-adjusted)",
       ylab = "Frequency")
  
  abline(v = terminal_real_1, col = "red", lwd = 2)
  abline(v = terminal_real_6, col = "blue", lwd = 2)
  abline(v = terminal_real_12, col = "darkgreen", lwd = 2)
  
  legend("topright",
         legend = c(
           paste0("Actual Lag 1 (percentile vs random): ", round(perc_1 * 100, 1), "%"),
           paste0("Actual Lag 6 (percentile vs random): ", round(perc_6 * 100, 1), "%"),
           paste0("Actual Lag 12 (percentile vs random): ", round(perc_12 * 100, 1), "%")
         ),
         col = c("red", "blue", "darkgreen"),
         lwd = 2,
         bty = "n")
}