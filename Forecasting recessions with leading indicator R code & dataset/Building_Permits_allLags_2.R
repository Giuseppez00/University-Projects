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
USRECD_modificato_Monthly$observation_date <-  ymd(USRECD_modificato_Monthly$observation_date)
building_permits$observation_date <-  ymd(building_permits$observation_date)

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
# punti dove finisce recessione (-1)
recession_starts <- USRECD_modificato_Monthly$observation_date[
  USRECD_modificato_Monthly$USREC == 1 & lag(USRECD_modificato_Monthly$USREC, default = -1) == -1
]

recession_ends <- USRECD_modificato_Monthly$observation_date[
  USRECD_modificato_Monthly$USREC == 1 & lead(USRECD_modificato_Monthly$USREC, default = -1) == -1
]

# 
recession_periods <- data.frame(start = recession_starts, end = recession_ends)

#  variazione percentuale 
building_permits$pct_change = building_permits$PERMIT / dplyr::lag(building_permits$PERMIT) - 1
building_permits$pct_change[1]=building_permits$pct_change[2]
# --- GRAFICO 1: seires ---
x11()
ggplot() +
  # Bande grigie (NBER Recessions)
  geom_rect(data = recession_periods, 
            aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = "NBER Recessions"), 
            alpha = 0.3) +
  # Linea dati
  geom_line(data = building_permits, aes(x = observation_date, y = as.numeric(PERMIT), color = "Total Energy"), linewidth = 0.7) +
  # Estetica
  scale_fill_manual(name = "", values = c("NBER Recessions" = "grey70")) +
  scale_color_manual(name = "", values = c("Building Permits" = "black")) +
  labs(title = "Building Permits level with NBER Recessions", x = "Date", y = "Value") +
  theme_minimal() + theme(legend.position = "bottom")

# --- GRAFICO 2: VARIAZIONE PERCENTUALE ---
x11()
ggplot() +
  # Bande grigie
  geom_rect(data = recession_periods, 
            aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = "NBER Recessions"), 
            alpha = 0.3) +
  # Linea rossa a zero (come yline in MATLAB)
  #geom_hline(yintercept = 0, color = "red", linewidth = 0.8) +
  # Linea variazione
  geom_line(data = building_permits, aes(x = observation_date, y = pct_change, color = "Percentage Variation"), linewidth = 0.7) +
  # Estetica
  scale_fill_manual(name = "", values = c("NBER Recessions" = "grey70")) +
  scale_color_manual(name = "", values = c("Percentage Variation" = "black")) +
  labs(title = "Building Permits Variation (%) with NBER Recessions", x = "Date", y = "Variation (%)") +
  theme_minimal() + theme(legend.position = "bottom")






#################################################

building_permits$var = building_permits$PERMIT / dplyr::lag(building_permits$PERMIT) - 1
building_permits$var[1]=building_permits$var[2]

x11()
ggplot(building_permits, aes(x = observation_date, y = as.numeric(var))) +
  geom_line(linewidth = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  labs(
    title = "Building Permits - Variazione mensile (MoM)",
    subtitle = "var = PERMIT / lag(PERMIT) - 1",
    x = "Data",
    y = "Variazione mensile"
  ) +
  theme_minimal()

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

###############################
# TEST SOGLIE (sul campione allineato)
# Calcolo quantili sul campione effettivamente usato nel test
P5  <- quantile(building_permits$pct_change, 0.05, na.rm = TRUE)
P10 <- quantile(building_permits$pct_change, 0.10, na.rm = TRUE)
P15 <- quantile(building_permits$pct_change, 0.15, na.rm = TRUE)
P20 <- quantile(building_permits$pct_change, 0.20, na.rm = TRUE)
P25 <- quantile(building_permits$pct_change, 0.25, na.rm = TRUE)

signal_P5  <- ifelse(building_permits$pct_change <= P5,  -1, 0)
signal_P10 <- ifelse(building_permits$pct_change <= P10, -1, 0)
signal_P15 <- ifelse(building_permits$pct_change <= P15, -1, 0)
signal_P20 <- ifelse(building_permits$pct_change <= P20, -1, 0)

cat("Quota segnale P5  :", mean(signal_P5  == -1, na.rm = TRUE), "\n")
cat("Quota segnale P10 :", mean(signal_P10 == -1, na.rm = TRUE), "\n")
cat("Quota segnale P15 :", mean(signal_P15 == -1, na.rm = TRUE), "\n")
cat("Quota segnale P20 :", mean(signal_P20 == -1, na.rm = TRUE), "\n")
cat("Quota recessioni  :", mean(USRECD_modificato_Monthly$USREC == -1, na.rm = TRUE), "\n")

# Opzione usa P10
threshold_used <- P20
threshold_label <- paste0("Soglia = P10 (quantile 10%) = ", round(as.numeric(threshold_used), 4))
sample_label <- paste0("Campione: ", format(start, "%Y-%m"), " / ", format(end, "%Y-%m"))

building_permits$signal_bp <- -1 * (building_permits$pct_change <= threshold_used)
USRECD_modificato_Monthly$signal_bp <- building_permits$signal_bp

#Parametri
T <- length(USRECD_modificato_Monthly$signal_bp)
Nsim <- 10000
B <- 8   # lunghezza blocchi per autocorrelazione
lags <- c(1, 6, 12)
bootstrap_label <- paste0("Block bootstrap (B = ", B, ", Nsim = ", Nsim, ")")
lags_label <- paste0("Lag testati: ", paste(lags, collapse = ", "), " mesi")

#Predittore reale
real_predictor <- USRECD_modificato_Monthly$signal_bp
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
threshold_probs <- c(0.05, 0.10, 0.15, 0.20)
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
  thr <- quantile(building_permits$pct_change, probs = p, na.rm = TRUE)
  signal_k <- -1 * (building_permits$pct_change <= thr)
  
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
#=== Random con autocorrelazione ===
sim_matrix <- blockBootstrap(real_predictor, T, B, Nsim)

#P&L randomizzati per ogni lag
#result_sample <- apply(sim_matrix, 2, function(x){
#  shifted <- c(rep(NA, Lag), x[1:(T-Lag)])
#   temp <- recession * shifted
#  temp[is.na(temp)] <- 0
#  cumsum(temp)
#})

PnL_real_list <- lapply(lags, function(L){
  compute_pnl(real_predictor, recession, L)
})

names(PnL_real_list) <- paste0("Lag_", lags)

PnL_random_list <- lapply(lags, function(L){
  apply(sim_matrix, 2, function(x){
    compute_pnl(x, recession, L)
  })
})

#=== Updrift: aggiungo la media dei randomizzati a ogni step ===
#mean_random <- rowMeans(result_sample)
#PnL_random_up <- sweep(result_sample, 1, mean_random, FUN = "-")
#PnL_real_up   <- PnL_real - mean_random
PnL_real_up_list <- list()
PnL_random_up_list <- list()

for(i in 1:length(lags)){
  
  mean_random <- rowMeans(PnL_random_list[[i]])
  
  PnL_random_up_list[[i]] <- sweep(PnL_random_list[[i]], 1, mean_random, "-")
  PnL_real_up_list[[i]] <- PnL_real_list[[i]] - mean_random
  
}
#Controllo: la media finale dei randomizzati deve essere ~0
#cat("Media finale randomizzati (dopo updrift):", mean(PnL_random_up[nrow(PnL_random_up), ]), "\n")

#=== Grafico ===
######impostazioni scala asse y###############
date_vector <- as.Date(USRECD_modificato_Monthly$observation_date)
date_list <- list(date_vector, date_vector, date_vector)
y_min <- min(sapply(PnL_real_up_list, min), sapply(PnL_random_up_list, min))
y_max <- max(sapply(PnL_real_up_list, max), sapply(PnL_random_up_list, max))

x11()
par(mar = c(7, 4, 5, 2) + 0.1)#per fare spazio alla legenda esterna

plot(date_list[[1]],PnL_real_up_list[[1]], type = "l", col = "red", lwd = 2,
     main = "",
     xlab = "Date", ylab = "Cumulative PnL",
     ylim = c(y_min, y_max),xaxt = "n")

mtext("PnL vs Random Noise with Autocorrelation for PERMITS", 
      side = 3, line = 3, adj = 0, cex = 1.2, font = 2) # font=2 è grassetto
mtext("Lags 1, 6, 12 months", side = 3,line = 1.5,adj=0, cex = 0.9)

axis.Date(1, at = seq(min(date_vector), max(date_vector), by = "5 years"), format = "%Y")#segna date  ogni 5 anni
# Linee grigie: simulazioni random (solo lag 1 per leggibilita')
#for (i in 1:Nsim) {
#  lines(date_list[[1]][, i], PnL_random_up_list[[1]][, i], col = rgb(0.7, 0.7, 0.7, 0.2))
#}
for (j in 1:length(PnL_random_up_list)) {
  for (i in 1:1000) {
    lines(date_list[[j]], PnL_random_up_list[[j]][, i], col = rgb(0.7, 0.7, 0.7, 0.1))
  }
}
# Linee reali per i 3 lag
lines(date_vector,PnL_real_up_list[[1]], col = "red",       lwd = 2)
lines(date_vector,PnL_real_up_list[[2]], col = "blue",      lwd = 2)
lines(date_vector,PnL_real_up_list[[3]], col = "darkgreen", lwd = 2)

legend("bottom", 
       legend = c("Lag 1", "Lag 6", "Lag 12"), 
       col    = c("red", "blue", "darkgreen"), 
       lwd    = 2, 
       horiz  = TRUE,      # Legenda orizzontale come nello screenshot
       inset  = c(0, -0.3), # Sposta la legenda verso il basso fuori dal plot
       xpd    = TRUE,      # Necessario per renderla visibile fuori dai margini
       bty    = "n",       # Rimuove il bordo della legenda
)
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
par(mar = c(5, 4, 6, 2) + 0.1)#margine superiore per far spazio al sottotitolo
x_limit_max <- max(terminal_random_1, terminal_real_1, terminal_real_6, terminal_real_12) * 1.3
hist(terminal_random_1, breaks = 40, col = "grey",
     main = "",
     xlab = "Terminal PnL",
     ylab ="Count",
     xlim = c(min(terminal_random_1), x_limit_max))
mtext("PERMIT - Distribution of Terminal Randomized PnL", 
      side = 3, line = 2.5, adj = 0, cex = 1.1, font = 2)
mtext("Vertical lines = Real PnLs; annotations show percentile position", 
      side = 3, line = 0.5, cex = 0.8, adj = 0) # adj = 0 lo allinea a sinistra

abline(v = terminal_real_1,  col = "red",       lwd = 2)
abline(v = terminal_real_6,  col = "blue",      lwd = 2)
abline(v = terminal_real_12, col = "darkgreen", lwd = 2)

legend("topright",
       legend = c(
         paste0("Lag 1m: ",  round(perc_1  * 100, 1), "%"),
         paste0("Lag 6m: ",  round(perc_6  * 100, 1), "%"),
         paste0("Lag 12m: ", round(perc_12 * 100, 1), "%")
       ),
       col = c("red", "blue", "darkgreen"),
       lwd = 2,
       bty = "n",      # Rimuove il bordo della legenda (Border TYpe = none)
       cex = 0.9)
