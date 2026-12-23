import pandas as pd
import numpy as np
from scipy.stats import norm

# Although skewness and kurtosis does not affect the point estimate of Sharpe ratio,
# it greatly impacts its confidence bands, and consequently its statistical significance.

# This module contain function based on:
# Bailey DH, López de Prado, M. The Sharpe Ratio Efficient Frontier. Journal of Risk. 2012

# - skewness(returns)
# - kurtosis(returns)
# - std_SR_hat(sharpe_ratio, n, y3, y4) -> P.[5-9] skew and kurtosis impact standard deviation of the Sharpe Ratio.
# - two_side_IC(SR,sigma_SR,confidence_level=0.95) -> help to gauge the reliability of Sharpe Ratio estimate. 
# - psr(SR, bench_SR, n, skewness, kurtosis)  --> P.[9] account for non-normal characteristics that can impact statistical significance. possibly reducing the rate of Type I errors.
# - MinTRL(SR,bench_SR,y3,y4,confidence_level=0.95) --> P.[10] minimum track record length required to have statistical confidence that a Sharpe Ratio is above a given threshold.

# this framework allow a better risk assesment, bypassing the well known shortcomings of SR
# PSR can be used in Portfolio Optimization

#Skewness & Kurtosis
def skewness(returns):
    """
    Alternative to scipy.stats.skew()
    Computes the skewness of the supplied Series or DataFrame
    Returns a float or a Series
    """
    
    demeaned_ret = returns - returns.mean()
    # use the population standard deviation, so set dof = 0
    sigma_r = returns.std(ddof = 0)
    exp = (demeaned_ret**3).mean()
    return exp/sigma_r**3


def kurtosis(returns):
    """
    Alternative to scipy.stats.kurtosis()
    Computes the kurtosis of the supplied Series or DataFrame
    Returns a float or a Series
    """
    
    demeaned_ret = returns - returns.mean()
    # use the population standard deviation, so set dof = 0
    sigma_r = returns.std(ddof = 0)
    exp = (demeaned_ret**4).mean()
    return exp/sigma_r**4

# Confidence Bands of the sharpe ratio

#the distribution around the estimate of the Sharpe Ratio is found to follow asimptotically the normal distribution with variance as described in the following function.
def std_SR_hat(sharpe_ratio, n, y3=0, y4=3):
    """Estimates standard Deviation of sample Sharpe Ratio
    
    Parameters:
        - sharpe_ratio: Sharpe ratio of the strategy
        - n: Number of observations
        - y3: Skewness of the strategy returns (default 0)
        - y4: Kurtosis of the strategy returns (default 3)
    Returns:  Standard Deviation of Sharpe Ratio
    """
    sigma_SR_hat=np.sqrt((1-y3*sharpe_ratio+
                        ((y4-1)/4)*sharpe_ratio**2)
                        /(n -1))

    return sigma_SR_hat


    
def two_side_IC(SR,sigma_SR,confidence_level=0.95):
     """Sharpe Ratio two-sided confidence intervals

    Parameters:
        - SR: Sharpe ratio of the strategy
        - sigma_SR: Standard Deviation of Sharpe Ratio
        - confidence_level
    Returns:
        - lower_bound: two-sided lower bound
        - upper_bound: two-sided upper bound
    """
     alpha=1-confidence_level
     Z_alpha_2=norm.ppf(1-alpha/2)

     upper = SR + Z_alpha_2 * sigma_SR
     lower = SR - Z_alpha_2 * sigma_SR
     return lower, upper


#Probabilistic sharpe ratio
def psr(SR, bench_SR, n, skewness, kurtosis):
    """
    Calculates the Probabilistic Sharpe Ratio
    
    Parameters:
        - SR: Sharpe ratio of the strategy
        - bench_SR: Sharpe ratio of the benchmark
        - n: Number of observations
        - skewness: Skewness of the strategy returns
        - kurtosis: Kurtosis of the strategy returns
    Returns: Probabilistic Sharpe Ratio
    """
    a=(SR-bench_SR)#*np.sqrt(n-1)
    b= std_SR_hat(SR, n, skewness, kurtosis)

    return norm.cdf(a/b)


def MinTRL(SR,bench_SR,y3,y4,confidence_level=0.95):
    """
    Calculates the Minimum Track Record Lenght, since SR estimates are subject to significant error, 
    it  answer to the question:
    "How long should a track record be in order to have statistical confidence that its Sharpe ratio
    is above a given threshold?” 
    For SR_hat > SR* --> {n|PSR_hat(SR*)>1- alpha}:

    Parameters:
        - SR: Sharpe ratio of the strategy
        - bench_SR: Sharpe ratio of the benchmark
        - skewness: Skewness of the strategy returns
        - kurtosis: Kurtosis of the strategy returns
        - confidence_level
    Returns:MinTRL
    """
    alpha=1-confidence_level
    Z_alpha=norm.ppf(1-alpha)
    second_term= (1-y3*SR + ((y4-1)/4)*SR**2)
    third_term=(Z_alpha/(SR-bench_SR))**2
    n_star= 1+ (second_term)*third_term

    return np.ceil(n_star)
    
    