import pandas as pd
import numpy as np
from scipy.stats import norm
from PSR import std_SR_hat
#import sympy


def getExpMaxSR(mu,sigma,numTrials):
    # Compute the expected maximum Sharpe ratio (Analytically)
    EULER_MASCHERONI_K=np.euler_gamma #sympy.EulerGamma.evalf() #emc=0.5772156649 # Euler-Mascheroni constant
    maxZ=(1-EULER_MASCHERONI_K)*norm.ppf(1-1./numTrials)+EULER_MASCHERONI_K*norm.ppf(1-1./(numTrials*np.e))
    return mu+sigma*maxZ




def dsr(SR_hat, sr_0,num_obs,skewness,kurtosis):
    num=(SR_hat-sr_0)#*np.sqrt(T-1)
    denom=std_SR_hat(SR_hat,n=num_obs,y3=skewness,y4=kurtosis)

    return norm.cdf(num/denom)

