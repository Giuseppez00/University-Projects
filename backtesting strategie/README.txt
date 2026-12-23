Ho provato due metodologie differenti di backtest:
-Usando l'oggetto Backtester di MATLAB (file:backtest_ptfOpt)
-Provato a fare un backtest manuale con un for (file: backtest_2)
Ribilanciamenti trimestrali
window size 12 o 18 mesi ipotizzando 21 gg per mese


Dataset -> df_etf_sector.xlsx
per matlab l'ho trasformato in un oggetto timetable-> DatasetTT


funzioni:
EW
hrp
MeanVariance_optLong
MinVariance
RiskParity
VolParity
