#install.packages("lubridate")
library(lubridate)
library(ggplot2)
library(readxl)
library(dplyr)





##########################################################



set.seed(123)
#path<- "C:\\path\\Dati_scaricati_FRED (3).xlsx"
path<- "C:\\Users\\115878\\Desktop2\\Desktop\\MIURA-Quant\\miura-forecast yield curve\\Dati_scaricati_FRED (3).xlsx"


#read_excel(path, sheet = "JOLTS_UNE_monthly")
USRECD_modificato_Monthly<-read_excel(path, sheet ="USRECD_modificato_Monthly")
jolts_unemp<-read_excel(path, sheet = "JOLTS_UNE_monthly")




#setting date
USRECD_modificato_Monthly$observation_date <-  ymd(USRECD_modificato_Monthly$observation_date)
jolts_unemp$observation_date <-  ymd(jolts_unemp$observation_date)



start = ymd('2000-12-01') 
end= ymd('2025-06-01')
#Selezione dati in modo che partano tutti dalla stessa data:'1982-01-01'
USRECD_modificato_Monthly = USRECD_modificato_Monthly[c(USRECD_modificato_Monthly$observation_date >= start & USRECD_modificato_Monthly$observation_date <= end),]
jolts_unemp = jolts_unemp[c(jolts_unemp$observation_date >= start-61 & jolts_unemp$observation_date <= end), ]

#all(USRECD_modificato_Monthly$observation_date == jolts_unemp$observation_date)#per verificare se le date sono allineate

#str(USRECD_modificato_Monthly$observation_date)
#str(jolts_unemp$observation_date)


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
jolts_unemp$pct_change <- (jolts_unemp$Ratio / lag(jolts_unemp$Ratio) - 1) 
jolts_unemp$pct_change[1] <- jolts_unemp$pct_change[2]

# --- GRAFICO 1: seires ---
x11()
ggplot() +
  # Bande grigie (NBER Recessions)
  geom_rect(data = recession_periods, 
            aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = "NBER Recessions"), 
            alpha = 0.3) +
  # Linea dati
  geom_line(data = jolts_unemp, aes(x = observation_date, y = as.numeric(Ratio), color = "Total Energy"), linewidth = 0.7) +
  # Estetica
  scale_fill_manual(name = "", values = c("NBER Recessions" = "grey70")) +
  scale_color_manual(name = "", values = c("JOLTS/UNEMPLOYMENT" = "black")) +
  labs(title = "JOLTS/UNEMPLOYMENT level with NBER Recessions", x = "Date", y = "Value") +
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
  geom_line(data = jolts_unemp, aes(x = observation_date, y = pct_change, color = "Percentage Variation"), linewidth = 0.7) +
  # Estetica
  scale_fill_manual(name = "", values = c("NBER Recessions" = "grey70")) +
  scale_color_manual(name = "", values = c("Percentage Variation" = "black")) +
  labs(title = "JOLTS/UNEMPLOYMENT Variation (%) with NBER Recessions", x = "Date", y = "Variation (%)") +
  theme_minimal() + theme(legend.position = "bottom")




#############################################

#recessioni
UsRec=USRECD_modificato_Monthly$USREC *-1#correzione perche abbiamo segnalato al contrario le recessioni
USRECD_modificato_Monthly$USREC=UsRec

###############################
#test soglia
P5  = quantile(jolts_unemp$pct_change, 0.05, na.rm = TRUE)
P10= quantile(jolts_unemp$pct_change, 0.1, na.rm = TRUE)
P15=quantile(jolts_unemp$pct_change, 0.15, na.rm = TRUE)
P20=quantile(jolts_unemp$pct_change, 0.2, na.rm = TRUE)
P25=quantile(jolts_unemp$pct_change, 0.25, na.rm = TRUE)



signal_P5  <- ifelse(jolts_unemp$pct_change <= P5,  -1, 0)
signal_P10 <- ifelse(jolts_unemp$pct_change <= P10, -1, 0)
signal_P15 <- ifelse(jolts_unemp$pct_change <= P15, -1, 0)
signal_P20 <- ifelse(jolts_unemp$pct_change <= P20, -1, 0)
signal_P25 <- ifelse(jolts_unemp$pct_change <= P25, -1, 0)


mean(signal_P5  == -1)
mean(signal_P10 == -1)
mean(signal_P15 == -1)
mean(signal_P20 == -1)

mean(USRECD_modificato_Monthly$USREC == -1)
#a = mean(jolts_unemp$var[jolts_unemp$var <= P10], na.rm = TRUE)
#######################################
#TRASFORMAZIONE PREDICTOR IN UNA VARIABILE DICOTOMICA
jolts_unemp$jolts_unemp = -1 * (jolts_unemp$pct_change <= P20)
#jolts_unemp$jolts_unemp = -1 * (jolts_unemp$Ratio <= 0.7)


USRECD_modificato_Monthly$jolts_unemp = jolts_unemp$jolts_unemp

#Parametri
T <- length(USRECD_modificato_Monthly$jolts_unemp)
Nsim <- 10000
B <- 8   # lunghezza blocchi per autocorrelazione
lags <- c(1, 6, 12)

#Predittore reale
real_predictor <- USRECD_modificato_Monthly$jolts_unemp
recession <- USRECD_modificato_Monthly$USREC

#=== P&L reale con lag 12 ===
#shifted_real <- c(rep(NA, Lag), real_predictor[1:(T-Lag)])
#result_real <- recession * shifted_real
#result_real[is.na(result_real)] <- 0
#PnL_real <- cumsum(result_real)

#sostituisco con una funzione, piu facile da richiamare
#=== Funzione P&L ===
compute_pnl <- function(predictor, recession, Lag){
  
  shifted <- c(rep(NA, Lag), predictor[1:(T-Lag)])
  temp <- recession * shifted
  temp[is.na(temp)] <- 0
  cumsum(temp)
}


#=== Funzione block bootstrap ===
blockBootstrap <- function(series, T, B, Nsim){
  out <- matrix(NA, nrow = T, ncol = Nsim)
  for(i in 1:Nsim){
    idx <- sample(1:(T-B+1), ceiling(T/B), replace = TRUE)
    blocks <- unlist(lapply(idx, function(j) series[j:(j+B-1)]))
    out[,i] <- blocks[1:T]
  }
  return(out)
}

#=== Random con autocorrelazione ===
sample <- blockBootstrap(real_predictor, T, B, Nsim)

#P&L randomizzati per ogni lag
#result_sample <- apply(sample, 2, function(x){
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
  
  apply(sample, 2, function(x){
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
y_min <- min(
  sapply(PnL_real_up_list, min),
  sapply(PnL_random_up_list, min))

y_max <- max(
  sapply(PnL_real_up_list, max),
  sapply(PnL_random_up_list, max))
#############################################

x11()
par(mar = c(8, 4, 7, 2) + 0.1)
plot(date_list[[1]],PnL_real_up_list[[1]], type="l", col="red", lwd=2,
     main="",
     xlab="Date", ylab="Cumulative PnL",
     ylim=c(y_min, y_max),xaxt="n")

# Titoli ALLINEATI A SX
mtext("PnL vs Random Noise with Autocorrelation for JTSJOL/UNEMPLOY", 
      side = 3, line = 3, adj = 0, cex = 1.2, font = 2) 
mtext("Lags 1, 6, 12 months", 
      side = 3, line = 1.5, adj = 0, cex = 0.9)

# Asse delle date
axis.Date(1, at = seq(min(date_vector), max(date_vector), by = "5 years"), format = "%Y")
# Random grigi 
for (j in 1:length(PnL_random_up_list)) {
  for (i in 1:1000) {
    lines(date_list[[j]], PnL_random_up_list[[j]][, i], col = rgb(0.7, 0.7, 0.7, 0.05))
  }
}
# Linee reali
lines(date_vector, PnL_real_up_list[[1]], col = "red",       lwd = 2)
lines(date_vector, PnL_real_up_list[[2]], col = "blue",      lwd = 2)
lines(date_vector, PnL_real_up_list[[3]], col = "darkgreen", lwd = 2)
legend("bottom", 
       legend = c("Lag 1", "Lag 6", "Lag 12"), 
       col    = c("red", "blue", "darkgreen"), 
       lwd    = 3, 
       horiz  = TRUE, 
       inset  = c(0, -0.4), # Sposta più giù se copre l'asse
       xpd    = TRUE, 
       bty    = "n")

#istogramma
terminal_random_1  <- PnL_random_up_list[[1]][T,]
terminal_random_6  <- PnL_random_up_list[[2]][T,]
terminal_random_12 <- PnL_random_up_list[[3]][T,]

terminal_real_1  <- PnL_real_up_list[[1]][T]
terminal_real_6  <- PnL_real_up_list[[2]][T]
terminal_real_12 <- PnL_real_up_list[[3]][T]

perc_1  <- mean(terminal_random_1  <= terminal_real_1)
perc_6  <- mean(terminal_random_6  <= terminal_real_6)
perc_12 <- mean(terminal_random_12 <= terminal_real_12)

x11()
par(mar = c(5, 4, 7, 2) + 0.1)
x_limit_max <- max(terminal_random_1, terminal_real_1, terminal_real_6, terminal_real_12) * 1.6
hist(terminal_random_1, breaks=40, col="grey",
     main="",
     xlab="Terminal PnL", ylab = 'Count',xlim = c(min(terminal_random_1), x_limit_max)) # Espansione asse X

mtext("JTSJOL/UNEMPLOY - Distribution of Terminal Randomized PnL", 
      side = 3, line = 2.5, adj = 0, cex = 1.1, font = 2)
mtext("Vertical lines = Real PnLs; annotations show percentile position", 
      side = 3, line = 1.2, adj = 0, cex = 0.8)
#J
abline(v=terminal_real_1,  col="red", lwd=2)
abline(v=terminal_real_6,  col="blue", lwd=2)
abline(v=terminal_real_12, col="darkgreen", lwd=2)

legend("topright",
       legend=c(
         paste0("Lag 1: ", round(perc_1*100,1), "%"),
         paste0("Lag 6: ", round(perc_6*100,1), "%"),
         paste0("Lag 12: ", round(perc_12*100,1), "%")
       ),
       col=c("red","blue","darkgreen"),
       lwd=2,bty = "n", cex = 0.9)