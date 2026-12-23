import PSR
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import norm

# Sample data
SR_hat = 0.5  # strategy's Sharpe Ratio
ref_SR = 0.3  # ref Sharpe Ratio
skew = -0.2  # Skewness of your strategy
kurt = 3.5  # Kurtosis of your strategy
N = 252  # Number of observations (trading days in a year)

# PSR
PSR_value = PSR.psr(SR_hat, ref_SR, N, skew, kurt)
print()
print(f"Probabilistic Sharpe Ratio: {PSR_value}")
print()

# MinTRL \ {n|PSR_hat(SR*)>1- alpha}
n_star= PSR.MinTRL(SR_hat,ref_SR,y3=skew,y4=kurt,confidence_level=0.95)
print()
print(f"Minimum Track Record Length (n*): {n_star}") 
print()


################################################################
################################################################
##########################  CI  ################################

# when comparing portfolios with identical Sharpe Ratio, the portfolio with normally distributed returns has much tigher confidence intervals compared to the portfolio with Non-Normally Distributed returns at the 95% confidence level.
# Portfolio Normal Returns  
sigma_hat_normal = PSR.std_SR_hat(sharpe_ratio=SR_hat,n=N)

# Portfolio Returns with skewness and larger kurtosis
sigma_hat_non_normal = PSR.std_SR_hat(sharpe_ratio=SR_hat, n=N, y3=-3.5,y4= 10)


#Confidence bands of sharpe ratio
lb_norm, ub_norm = PSR.two_side_IC(SR_hat, sigma_hat_normal, 0.95)

lb_non_norm, ub_non_norm = PSR.two_side_IC(SR_hat, sigma_hat_non_normal, 0.95)

print()
print(f"Normally Distributed; Two-sided 95% CI:     [{lb_norm:2.4f}, {ub_norm:2.4f}]")
print(f"Non-Normally Distributed; Two-sided 95% CI: [{lb_non_norm:2.4f}, {ub_non_norm:2.4f}]")
print()

# CI for SR with normal and non Normal returns, as N obs varying
n_obs= np.arange(1,40,1)

# std dev (Normal Returns)
sigma_hat = PSR.std_SR_hat(sharpe_ratio=SR_hat, n=n_obs, y3=0, y4=3)
# lower and upper bounds for SR (Normal Returns)
lower,upper= PSR.two_side_IC(SR_hat, sigma_hat, 0.95)

# std dev (Non-Normal Returns)
sigma_hat_non_norm=PSR.std_SR_hat(sharpe_ratio=SR_hat, n=n_obs, y3=-3.5,y4= 10)
# lower and upper bounds for SR (Non-Normal Returns)
lower_non_norm,upper_non_norm= PSR.two_side_IC(SR_hat, sigma_hat_non_norm, 0.95)


SR_array=np.repeat(SR_hat,len(n_obs))

CI_stack=np.stack((lower_non_norm,lower,SR_array,upper,upper_non_norm))[:,1:]
print()
print(CI_stack)
print()

# Plot of Confidence Bands
n = np.asarray(n_obs)[1:]
fig, ax = plt.subplots(figsize=(7, 5))
# External band (Non-Normal Returns): between rows 0-1 (lower) and rows 3-4 (upper)
ax.fill_between(n, CI_stack[0], CI_stack[1], color="tab:red", alpha=0.22, linewidth=0)
ax.fill_between(n, CI_stack[3], CI_stack[4], color="tab:red", alpha=0.22, linewidth=0)

# Inner band (Normal Returns): between row 1 and row 3
ax.fill_between(n, CI_stack[1], CI_stack[3], color="tab:blue", alpha=0.28, linewidth=0)

#  red line: Non-Normal, blue line: Normal
ax.plot(n,CI_stack[0], color="tab:red",lw=1.4,label="Non-Normal Returns",)
ax.plot(n, CI_stack[4], color="tab:red", lw=1.4)
ax.plot(n, CI_stack[1], color="darkblue", lw=1.4, label="Normal Returns")
ax.plot(n, CI_stack[3], color="darkblue", lw=1.4)

# SR line dotted
ax.plot(n,CI_stack[2],color="black",lw=1.6,ls="--",label="True Sharpe Ratio",)
ax.set_title("95% Confidence Intervals of Sharpe Ratio Estimate")
ax.set_xlabel("Number of Observations")
ax.set_ylabel("Sharpe Ratio")
ax.legend(loc="upper right")
plt.tight_layout()
plt.show(block=False)




print()