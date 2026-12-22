#install.packages("lubridate")
library(lubridate)
library(ggplot2)
library(readxl)
library(dplyr)


##########################################################


set.seed(123)
path <- "C:\\Users\\goges\\OneDrive\\Desktop\\Progetto_R\\Dati_scaricati_FRED.xlsx"

USRECD_modificato_Monthly <- read_excel(path, sheet = "USRECD_modificato_Monthly")
pmi_data <- read_excel(path, sheet = "PMI")


# Setting date
USRECD_modificato_Monthly$observation_date <- ymd(USRECD_modificato_Monthly$observation_date)
pmi_data$observation_date <- ymd(pmi_data$observation_date)


start = ymd('2000-12-01') 
end= ymd('2025-06-01')

USRECD_modificato_Monthly <- USRECD_modificato_Monthly[
  USRECD_modificato_Monthly$observation_date >= start &
  USRECD_modificato_Monthly$observation_date <= end, ]

pmi_data <- pmi_data[
  pmi_data$observation_date >= start &
  pmi_data$observation_date <= end, ]

# Verifica che le date siano allineate
all(USRECD_modificato_Monthly$observation_date == pmi_data$observation_date)

str(USRECD_modificato_Monthly$observation_date)
str(pmi_data$observation_date)


##########################################################
# punti dove finisce recessione (-1)
recession_starts <- USRECD_modificato_Monthly$observation_date[
  USRECD_modificato_Monthly$USREC == 1 & lag(USRECD_modificato_Monthly$USREC, default = -1) == -1
]

recession_ends <- USRECD_modificato_Monthly$observation_date[
  USRECD_modificato_Monthly$USREC == 1 & lead(USRECD_modificato_Monthly$USREC, default = -1) == -1
]

# 
recession_periods <- data.frame(start = recession_starts, end = recession_ends)



# --- GRAFICO 1: seires ---
ggplot() +
  # Bande grigie (NBER Recessions)
  geom_rect(data = recession_periods, 
            aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = "NBER Recessions"), 
            alpha = 0.3) +
  # Linea dati
  geom_line(data = pmi_data, aes(x = observation_date, y = as.numeric(close), color = "Total Energy"), linewidth = 0.7) +
  # Estetica
  scale_fill_manual(name = "", values = c("NBER Recessions" = "grey70")) +
  scale_color_manual(name = "", values = c("PMI" = "black")) +
  labs(title = "PMI with NBER Recessions", x = "Date", y = "Value") +
  theme_minimal() + theme(legend.position = "bottom")


#############################


# Plot serie storica PMI
x11()
ggplot(pmi_data, aes(x = observation_date, y = as.numeric(close))) +
  geom_line() +
  geom_hline(yintercept = 50, linetype = "dashed", color = "red") +
  labs(title = "PMI - Manufacturing Index",
       x = "Date", y = "PMI") +
  theme_minimal()


# Recessioni: correzione segno (come nel codice originale)
USRECD_modificato_Monthly$USREC <- USRECD_modificato_Monthly$USREC * -1


##########################################################
# Soglia PMI: il livello naturale e' 50
# Sotto 50 = contrazione -> segnale di recessione -> codificato come -1

pmi_data$pmi_signal <- -1 * (as.numeric(pmi_data$close) < 50)
USRECD_modificato_Monthly$pmi_signal <- pmi_data$pmi_signal

# Quante volte il PMI segnala recessione (quota sul totale)
cat("Quota mesi con PMI < 50:", mean(pmi_data$pmi_signal == -1, na.rm = TRUE), "\n")
cat("Quota mesi in recessione:", mean(USRECD_modificato_Monthly$USREC == -1), "\n")


##########################################################
# Parametri

T_len <- length(USRECD_modificato_Monthly$pmi_signal)
Nsim  <- 1000
B     <- 8       # block length for bootstrap (tiene conto dell'autocorrelazione)
lags  <- c(1, 6, 12)

# Predittore reale e variabile recessione
real_predictor <- USRECD_modificato_Monthly$pmi_signal
recession      <- USRECD_modificato_Monthly$USREC


# === Funzione P&L ===
compute_pnl <- function(predictor, recession, Lag) {
  shifted <- c(rep(NA, Lag), predictor[1:(T_len - Lag)])
  temp    <- recession * shifted
  temp[is.na(temp)] <- 0
  cumsum(temp)
}


# === Funzione block bootstrap ===
blockBootstrap <- function(series, T_len, B, Nsim) {
  out <- matrix(NA, nrow = T_len, ncol = Nsim)
  for (i in 1:Nsim) {
    idx    <- sample(1:(T_len - B + 1), ceiling(T_len / B), replace = TRUE)
    blocks <- unlist(lapply(idx, function(j) series[j:(j + B - 1)]))
    out[, i] <- blocks[1:T_len]
  }
  return(out)
}


# === Simulazioni randomizzate ===
sim_matrix <- blockBootstrap(real_predictor, T_len, B, Nsim)


# P&L reali per ogni lag
PnL_real_list <- lapply(lags, function(L) {
  compute_pnl(real_predictor, recession, L)
})
names(PnL_real_list) <- paste0("Lag_", lags)


# P&L randomizzati per ogni lag
PnL_random_list <- lapply(lags, function(L) {
  apply(sim_matrix, 2, function(x) {
    compute_pnl(x, recession, L)
  })
})


# === Drift adjustment: sottraggo la media dei randomizzati ===
PnL_real_up_list   <- list()
PnL_random_up_list <- list()

for (i in 1:length(lags)) {
  mean_random          <- rowMeans(PnL_random_list[[i]])
  PnL_random_up_list[[i]] <- sweep(PnL_random_list[[i]], 1, mean_random, "-")
  PnL_real_up_list[[i]]   <- PnL_real_list[[i]] - mean_random
}


##########################################################
# === Plot PnL reale vs randomizzati ===

y_min <- min(sapply(PnL_real_up_list, min), sapply(PnL_random_up_list, min))
y_max <- max(sapply(PnL_real_up_list, max), sapply(PnL_random_up_list, max))

x11()

plot(PnL_real_up_list[[1]], type = "l", col = "red", lwd = 2,
     main = "PnL vs Random Noise with Autocorrelation for PMI (Lag 1, 6, 12)",
     xlab = "Time", ylab = "Cumulative PnL",
     ylim = c(y_min, y_max))

# Linee grigie: simulazioni random (solo lag 1 per leggibilita')
for (i in 1:Nsim) {
  lines(PnL_random_up_list[[1]][, i], col = rgb(0.7, 0.7, 0.7, 0.2))
}

# Linee reali per i 3 lag
lines(PnL_real_up_list[[1]], col = "red",       lwd = 2)
lines(PnL_real_up_list[[2]], col = "blue",      lwd = 2)
lines(PnL_real_up_list[[3]], col = "darkgreen", lwd = 2)

legend("topleft",
       legend = c("PMI Lag 1m", "PMI Lag 6m", "PMI Lag 12m"),
       col    = c("red", "blue", "darkgreen"),
       lwd    = 2)


##########################################################
# === Istogramma terminal PnL ===

terminal_random_1  <- PnL_random_up_list[[1]][T_len, ]
terminal_random_6  <- PnL_random_up_list[[2]][T_len, ]
terminal_random_12 <- PnL_random_up_list[[3]][T_len, ]

terminal_real_1  <- PnL_real_up_list[[1]][T_len]
terminal_real_6  <- PnL_real_up_list[[2]][T_len]
terminal_real_12 <- PnL_real_up_list[[3]][T_len]

perc_1  <- mean(terminal_random_1  <= terminal_real_1)
perc_6  <- mean(terminal_random_6  <= terminal_real_6)
perc_12 <- mean(terminal_random_12 <= terminal_real_12)

# Stampa percentili in console
cat("Percentile Lag 1: ",  round(perc_1  * 100, 1), "%\n")
cat("Percentile Lag 6: ",  round(perc_6  * 100, 1), "%\n")
cat("Percentile Lag 12:", round(perc_12 * 100, 1), "%\n")

x11()

hist(terminal_random_1, breaks = 40, col = "grey",
     main = "PMI - Distribution of Terminal Randomized PnL",
     xlab = "Terminal PnL")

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
       lwd = 2)
