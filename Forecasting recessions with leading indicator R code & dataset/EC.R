#install.packages("lubridate")
library(lubridate)
library(ggplot2)
library(readxl)
library(dplyr)





##########################################################



set.seed(123)
path<- "C:\\inserire vostor path\\Dati_scaricati_FRED (3).xlsx"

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

#plot serie storica originale
x11()
ggplot(cons_elect, aes(x = observation_date, y =as.numeric(Total_Energy))) +
  geom_line() +
  theme_minimal()

#plot variazione percentuale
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
#soglia ho matenuto il 10 percentile, non so ancora se è corretta il modo in cui l ho determinata
P10= quantile(cons_elect$var, 0.1, na.rm = TRUE)

#######################################

cons_elect$cons_elect = -1 * (cons_elect$var <= P10)
USRECD_modificato_Monthly$cons_elect = cons_elect$cons_elect

#Parametri
T <- length(USRECD_modificato_Monthly$cons_elect)
Nsim <- 10000
B <- 8   # lunghezza blocchi per autocorrelazione
Lag <- 1 # anche qui da fare aggiustamenti per i rispettivi lag

#Predittore reale
real_predictor <- USRECD_modificato_Monthly$cons_elect
recession <- USRECD_modificato_Monthly$USREC

#=== P&L reale con lag 12 ===
shifted_real <- c(rep(NA, Lag), real_predictor[1:(T-Lag)])
result_real <- recession * shifted_real
result_real[is.na(result_real)] <- 0
PnL_real <- cumsum(result_real)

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

#P&L randomizzati con lag 12
result_sample <- apply(sample, 2, function(x){
  shifted <- c(rep(NA, Lag), x[1:(T-Lag)])
  temp <- recession * shifted
  temp[is.na(temp)] <- 0
  cumsum(temp)
})

#=== Updrift: aggiungo la media dei randomizzati a ogni step ===
mean_random <- rowMeans(result_sample)
PnL_random_up <- sweep(result_sample, 1, mean_random, FUN = "-")
PnL_real_up   <- PnL_real - mean_random

#Controllo: la media finale dei randomizzati deve essere ~0
cat("Media finale randomizzati (dopo updrift):", mean(PnL_random_up[nrow(PnL_random_up), ]), "\n")

#=== Grafico ===
x11()
plot(PnL_real_up, type="l", col="red", lwd=2,
     main="PnL reale vs 100 randomizzati (lag 12 mesi, block bootstrap, updrift)",
     xlab="Tempo", ylab="PnL")
for(i in 1:Nsim){
  lines(PnL_random_up[,i], col=rgb(0.7,0.7,0.7,0.5))
}
legend("topleft", legend=c("Reale (lag 12)"), col=c("red"), lwd=2)


