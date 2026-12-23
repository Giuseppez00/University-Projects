import numpy as np
import PSR
from scipy.stats import norm
import DSR


# Simulations of Sharpe Ratios (one for each trial of our backtest)
SR_trials= np.random.normal(0.4,0.5,100)

SR_hat=np.max(SR_trials)#sharpe ratio of the selected strategy in our backtest

#Number of trials
N=len(SR_trials)

mu= SR_trials.mean()
sigma=SR_trials.std()

#characteristics oof the selected strategy
T=60 # NUM OF OBSERVATIONS
skew=0.5
kurt=4

#Expected maximum sharpe ratio
SR_0= DSR.getExpMaxSR(mu,sigma,numTrials=N)

#Deflated Sharpe ratio
DSR_value= DSR.dsr(SR_hat=SR_hat,sr_0=SR_0,num_obs=T,skewness=skew,kurtosis=kurt)

print("Selected SR:", SR_hat)
print("Expected maximum SR:", SR_0)
print("Deflated Sharpe Ratio:", DSR_value)