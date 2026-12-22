#test robustezza soglia con verifica MC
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
start = ymd('2000-12-01'); 
end= ymd('2025-06-01')
#Selezione dati in modo che partano tutti dalla stessa data:'1982-01-01'
USRECD_modificato_Monthly = USRECD_modificato_Monthly[c(USRECD_modificato_Monthly$observation_date >= start & USRECD_modificato_Monthly$observation_date <= end),]
jolts_unemp = jolts_unemp[c(jolts_unemp$observation_date >= start-61 & jolts_unemp$observation_date <= end), ]
jolts_unemp$var= (jolts_unemp$Ratio / lag(jolts_unemp$Ratio)-1)
jolts_unemp$var[1]=jolts_unemp$var[2]#temporanea perche la serie storica dei jolts è troppo corta e devo scaricarla almeno per un periodo in piu, in quanto calcolando la variazione perdo un osservazione






#recessioni
UsRec=USRECD_modificato_Monthly$USREC *-1#correzione perche abbiamo segnalato al contrario le recessioni
USRECD_modificato_Monthly$USREC=UsRec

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

recession=USRECD_modificato_Monthly$USREC

####################################
####################################
#FUNZIONE PER TEST

run_MC_test <- function(signal_vector, recession, T, Lag, B, Nsim){
  
  # === P&L reale ===
  shifted_real <- c(rep(NA, Lag), signal_vector[1:(T-Lag)])
  result_real <- recession * shifted_real
  result_real[is.na(result_real)] <- 0
  PnL_real <- cumsum(result_real)
  
  # === Block bootstrap ===
  blockBootstrap <- function(series, T, B, Nsim){
    out <- matrix(NA, nrow = T, ncol = Nsim)
    for(i in 1:Nsim){
      idx <- sample(1:(T-B+1), ceiling(T/B), replace = TRUE)
      blocks <- unlist(lapply(idx, function(j) series[j:(j+B-1)]))
      out[,i] <- blocks[1:T]
    }
    return(out)
  }
  
  sample <- blockBootstrap(signal_vector, T, B, Nsim)
  
  result_sample <- apply(sample, 2, function(x){
    shifted <- c(rep(NA, Lag), x[1:(T-Lag)])
    temp <- recession * shifted
    temp[is.na(temp)] <- 0
    cumsum(temp)
  })
  
  # === Updrift ===
  mean_random <- rowMeans(result_sample)
  PnL_random_up <- sweep(result_sample, 1, mean_random, FUN = "-")
  PnL_real_up   <- PnL_real - mean_random
  
  # === Percentile finale ===
  final_real  <- tail(PnL_real_up, 1)
  final_random <- PnL_random_up[nrow(PnL_random_up), ]
  
  percentile <- mean(final_random < final_real)
  
  return(percentile)
  return(final_random)
  return(final_real)
}

#################################à
###################################
T <- length(signal_P10)
Lag <- 1
B <- 8
Nsim <- 10000

perc_P5  <- run_MC_test(signal_P5,  recession, T, Lag, B, Nsim)
perc_P10 <- run_MC_test(signal_P10, recession, T, Lag, B, Nsim)
perc_P15 <- run_MC_test(signal_P15, recession, T, Lag, B, Nsim)
perc_P20 <- run_MC_test(signal_P20, recession, T, Lag, B, Nsim)

perc_P5
perc_P10
perc_P15
perc_P20