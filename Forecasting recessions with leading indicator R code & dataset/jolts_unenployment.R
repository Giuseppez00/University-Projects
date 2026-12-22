#install.packages("lubridate")
library(lubridate)
library(ggplot2)
library(readxl)
library(dplyr)





##########################################################



set.seed(123)
path<- "C:\\Users\\115878\\Desktop2\\Desktop\\MIURA-Quant\\miura-forecast yield curve\\Dati_scaricati_FRED (3).xlsx"

#read_excel(path, sheet = "JOLTS_UNE_monthly")
USRECD_modificato_Monthly<-read_excel(path, sheet ="USRECD_modificato_Monthly")
jolts_unemp<-read_excel(path, sheet = "JOLTS_UNE_monthly")




#setting date
USRECD_modificato_Monthly$observation_date <-  ymd(USRECD_modificato_Monthly$observation_date)
jolts_unemp$observation_date <-  ymd(jolts_unemp$observation_date)



start = ymd('2000-12-01'); 
end= ymd('2025-06-01')
#Selezione dati in modo che partano tutti dalla stessa data:'1982-01-01'
USRECD_modificato_Monthly = USRECD_modificato_Monthly[c(USRECD_modificato_Monthly$observation_date >= start & USRECD_modificato_Monthly$observation_date <= end),]
jolts_unemp = jolts_unemp[c(jolts_unemp$observation_date >= start-61 & jolts_unemp$observation_date <= end), ]

all(USRECD_modificato_Monthly$observation_date == jolts_unemp$observation_date)#per verificare se le date sono allineate


str(USRECD_modificato_Monthly$observation_date)
str(jolts_unemp$observation_date)


#################################################

jolts_unemp$var= (jolts_unemp$Ratio / lag(jolts_unemp$Ratio)-1)
jolts_unemp$var[1]=jolts_unemp$var[2]#temporanea perche la serie storica dei jolts è troppo corta e devo scaricarla almeno per un periodo in piu, in quanto calcolando la variazione perdo un osservazione

x11()
ggplot(jolts_unemp, aes(x = observation_date, y =as.numeric(var))) +
  geom_line() +
  theme_minimal()




#recessioni
UsRec=USRECD_modificato_Monthly$USREC *-1#correzione perche abbiamo segnalato al contrario le recessioni
USRECD_modificato_Monthly$USREC=UsRec

###############################
#test soglia
P5  = quantile(jolts_unemp$var, 0.05, na.rm = TRUE)
P10= quantile(jolts_unemp$var, 0.1, na.rm = TRUE)
P15=quantile(jolts_unemp$var, 0.15, na.rm = TRUE)
P20=quantile(jolts_unemp$var, 0.2, na.rm = TRUE)

signal_P5  <- ifelse(jolts_unemp$var <= P5,  -1, 0)
signal_P10 <- ifelse(jolts_unemp$var <= P10, -1, 0)
signal_P15 <- ifelse(jolts_unemp$var <= P15, -1, 0)
signal_P20 <- ifelse(jolts_unemp$var <= P20, -1, 0)

mean(signal_P5  == -1)
mean(signal_P10 == -1)
mean(signal_P15 == -1)
mean(signal_P20 == -1)

mean(USRECD_modificato_Monthly$USREC == -1)
#a = mean(jolts_unemp$var[jolts_unemp$var <= P10], na.rm = TRUE)
#######################################

jolts_unemp$jolts_unemp = -1 * (jolts_unemp$var <= P10)
USRECD_modificato_Monthly$jolts_unemp = jolts_unemp$jolts_unemp

#Parametri
T <- length(USRECD_modificato_Monthly$jolts_unemp)
Nsim <- 10000
B <- 8   # lunghezza blocchi per autocorrelazione
Lag <- 1

#Predittore reale
real_predictor <- USRECD_modificato_Monthly$jolts_unemp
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




################## test per verificare se presente overfitting
#acf(jolts_unemp$jolts_unemp)

# quota di mesi di recessione in cui il segnale è attivo (con lag)
hit_rate <- mean(shifted_real[recession == -1] == -1, na.rm = TRUE)

# quota di mesi non recessivi in cui il segnale è attivo
false_alarm <- mean(shifted_real[recession == 1] == -1, na.rm = TRUE)