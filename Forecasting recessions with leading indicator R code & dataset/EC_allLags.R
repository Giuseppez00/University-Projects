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
cons_elect<-read_excel(path, sheet = "consumption_electricity")




#setting date
#setting date
USRECD_modificato_Monthly$observation_date <-  ymd(USRECD_modificato_Monthly$observation_date)
cons_elect$observation_date <-  ymd(cons_elect$observation_date)


start = ymd('2000-12-01'); 
end= ymd('2025-06-01')
#Selezione dati in modo che partano tutti dalla stessa data:'1982-01-01'
USRECD_modificato_Monthly = USRECD_modificato_Monthly[c(USRECD_modificato_Monthly$observation_date >= start & USRECD_modificato_Monthly$observation_date <= end),]
cons_elect = cons_elect[c(cons_elect$observation_date >= start & cons_elect$observation_date <= end), ]

all(USRECD_modificato_Monthly$observation_date == cons_elect$observation_date)#per verificare se le date sono allineate


str(USRECD_modificato_Monthly$observation_date)
str(cons_elect$observation_date)


#################################################

recession_starts <- USRECD_modificato_Monthly$observation_date[
  USRECD_modificato_Monthly$USREC == 1 & lag(USRECD_modificato_Monthly$USREC, default = -1) == -1
]

recession_ends <- USRECD_modificato_Monthly$observation_date[
  USRECD_modificato_Monthly$USREC == 1 & lead(USRECD_modificato_Monthly$USREC, default = -1) == -1
]
cons_elect
# 
recession_periods <- data.frame(start = recession_starts, end = recession_ends)

#  variazione percentuale 
cons_elect$pct_change = cons_elect$Total_Energy / dplyr::lag(cons_elect$Total_Energy) - 1
cons_elect$pct_change[1]=cons_elect$pct_change[2]
# --- GRAFICO 1: seires ---
x11()
ggplot() +
  # Bande grigie (NBER Recessions)
  geom_rect(data = recession_periods, 
            aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = "NBER Recessions"), 
            alpha = 0.3) +
  # Linea dati
  geom_line(data = cons_elect, aes(x = observation_date, y = as.numeric(Total_Energy), color = "Total Energy"), linewidth = 0.7) +
  # Estetica
  scale_fill_manual(name = "", values = c("NBER Recessions" = "grey70")) +
  scale_color_manual(name = "", values = c("Electricity" = "black")) +
  labs(title = "EC level with NBER Recessions", x = "Date", y = "Value") +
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
  geom_line(data = cons_elect, aes(x = observation_date, y = pct_change, color = "Percentage Variation"), linewidth = 0.7) +
  # Estetica
  scale_fill_manual(name = "", values = c("NBER Recessions" = "grey70")) +
  scale_color_manual(name = "", values = c("Percentage Variation" = "black")) +
  labs(title = "EC Variation (%) with NBER Recessions", x = "Date", y = "Variation (%)") +
  theme_minimal() + theme(legend.position = "bottom")






############################################

x11()
ggplot(cons_elect, aes(x = observation_date, y =as.numeric(Total_Energy))) +
  geom_line() +
  theme_minimal()


cons_elect$var= (cons_elect$Total_Energy  / lag(cons_elect$Total_Energy )-1)
cons_elect$var[1]=cons_elect$var[2]#temporanea, poi sara da aggiustare e allineare alle date di tutti i dati
x11()
ggplot(cons_elect, aes(x = observation_date, y =as.numeric(var))) +
  geom_line() +
  theme_minimal()




#recessioni
UsRec=USRECD_modificato_Monthly$USREC *-1#correzione perche abbiamo segnalato al contrario le recessioni
USRECD_modificato_Monthly$USREC=UsRec

###############################
#test soglia
P5  = quantile(cons_elect$var, 0.05, na.rm = TRUE)
P10= quantile(cons_elect$var, 0.1, na.rm = TRUE)
P15=quantile(cons_elect$var, 0.15, na.rm = TRUE)
P20=quantile(cons_elect$var, 0.2, na.rm = TRUE)
P25=quantile(cons_elect$var, 0.25, na.rm = TRUE)



mean(USRECD_modificato_Monthly$USREC == -1)
#a = mean(jolts_unemp$var[jolts_unemp$var <= P10], na.rm = TRUE)
#######################################

cons_elect$cons_elect = -1 * (cons_elect$var <= P25)
USRECD_modificato_Monthly$cons_elect = cons_elect$cons_elect

#Parametri
T <- length(USRECD_modificato_Monthly$cons_elect)
Nsim <- 10000
B <- 8   # lunghezza blocchi per autocorrelazione
lags <- c(1, 6, 12)

#Predittore reale
real_predictor <- USRECD_modificato_Monthly$cons_elect
recession <- USRECD_modificato_Monthly$USREC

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
par(mar = c(7, 4, 5, 2) + 0.1)#per fare spazio alla legenda esterna


plot(date_list[[1]],PnL_real_up_list[[1]], type = "l", col = "red", lwd = 2,
     main = "",
     xlab = "Date", ylab = "Cumulative PnL",
     ylim = c(y_min, y_max),xaxt = "n")

mtext("PnL vs Random Noise with Autocorrelation for Electricity Consumption", 
      side = 3, line = 3, adj = 0, cex = 1.2, font = 2) # font=2 è grassetto
mtext("Lags 1, 6, 12 months", side = 3,line = 1.5,adj=0, cex = 0.9)

axis.Date(1, at = seq(min(date_vector), max(date_vector), by = "5 years"), format = "%Y")
# Random grigi (per leggibilità mostriamo solo primo lag)
#for(i in 1:Nsim){
#  lines(PnL_random_up_list[[1]][,i], col=rgb(0.7,0.7,0.7,0.2))
#}
for (j in 1:length(PnL_random_up_list)) {
  for (i in 1:1000) {
    lines(date_list[[j]], PnL_random_up_list[[j]][, i], col = rgb(0.7, 0.7, 0.7, 0.1))
  }
}

# Linee reali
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
par(mar = c(5, 4, 6, 2) + 0.1)#margine superiore per far spazio al sottotitolo
x_limit_max <- max(terminal_random_1, terminal_real_1, terminal_real_6, terminal_real_12) * 1.3
hist(terminal_random_1, breaks = 40, col = "grey",
     main = "",
     xlab = "Terminal PnL",
     ylab ="Count",
     xlim = c(min(terminal_random_1), x_limit_max))
mtext("EC - Distribution of Terminal Randomized PnL", 
      side = 3, line = 2.5, adj = 0, cex = 1.1, font = 2)
mtext("Vertical lines = Real PnLs; annotations show percentile position", 
      side = 3, line = 0.5, cex = 0.8, adj = 0) # adj = 0 lo allinea a sinistra

abline(v=terminal_real_1,  col="red", lwd=2)
abline(v=terminal_real_6,  col="blue", lwd=2)
abline(v=terminal_real_12, col="darkgreen", lwd=2)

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
