import PBO
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import linregress
import seaborn as sns
from scipy.stats import norm

np.random.seed(42)

returns = pd.DataFrame(
    np.random.normal(0.001, 0.02, (1000, 10)),
    columns=[f"Strategy_{i}" for i in range(10)]
)
#substitute with the (pd.DataFrame or np.ndarray) of Performance matrix of shape (T, N), where T represents
# observations and N represents strategy configurations from the backtest trials.
#e.g if you have tested 10 combinations of parameters, in your backtest, you should save the returns series of each combination
#and create a matrix T x N.

#CSCV function, that returns a dictionary with(PBO, logit series, results, n_combinations) results is a dataframe which contain:
#"IS_partitions","OOS_partitions","IS_best_strategy","IS_best_performance","OOS_selected_performance","OOS_selected_rank","OOS_relative_rank","OOS_mean_performance","logit"
output = PBO.cscv(returns=returns,performance_metric=PBO.sharpe_ratio)
print("PBO:", output["PBO"])
print("Number of combinations:", output["n_combinations"])
print(output["results"].head())

#Performance degradation
results=output['results']
X=results['IS_best_performance']
Y=results['OOS_selected_performance']
performance_degradation= linregress(X,Y)

B=performance_degradation.slope
R_2=performance_degradation.rvalue**2
p=performance_degradation.pvalue
perf_degr_df=pd.DataFrame([B,R_2,p],index=['Beta','R-squared','P-value'])

#plt.figure(figsize=(8, 6))
#sns.regplot(x=X, y=Y, ci=False, scatter_kws={'alpha': 0.8, 's':8, 'color': 'royalblue'}, line_kws={'color': 'red', 'linewidth': 2})

#plt.xlabel("IS Best Performance", fontsize=11)
#plt.ylabel("OOS Performance", fontsize=11)
#plt.title("Performance Degradation (IS vs OOS)", fontsize=13, fontweight='bold')
#plt.grid(True, linestyle='--', alpha=0.5)

#stats_text = f"Beta = {B:.3f}\n$R^2$ = {R_2:.3f}\np-value = {p:.3e}"
#plt.gca().text( 0.05, 0.95, stats_text, transform=plt.gca().transAxes, fontsize=10, verticalalignment='top', bbox=dict(boxstyle='round,pad=0.5', facecolor='white', edgecolor='gray', alpha=0.8))

#plt.tight_layout()
#plt.show(block=False)


#Probability of OOS loss given IS schosen strategy
p_loss=np.mean(results['OOS_selected_performance']<0)

# Logits obtained from CSCV
logits = results.logit

# Estimate normal distribution parameters
mu, sigma = norm.fit(logits)

fig, ax = plt.subplots(figsize=(9, 6))
# Histogram (normalized as frequency density)
ax.hist(logits, bins=40, density=True,
        color='forestgreen', edgecolor='black',
        alpha=0.85, label='Logits')
# Fitted normal distribution
x = np.linspace(min(logits), max(logits), 500)
ax.plot(x, norm.pdf(x, mu, sigma),
        color='red', linewidth=1.5, label='Fitted Normal')
# PBO
pbo = np.mean(logits < 0)
ax.text(0.05, 0.93, f'Prob Overfit = {pbo:.2f}',
        transform=ax.transAxes,
        bbox=dict(facecolor='white', edgecolor='gray'))

ax.set_xlabel('Logits')
ax.set_ylabel('Frequency density')
ax.set_title('Histogram of Rank Logits')
ax.legend()
ax.grid(alpha=0.2)
plt.tight_layout()
plt.show()


print('a')
#stochastic dominance
Oos_selected=results.OOS_selected_performance# R^c_n*  in the paper/ Performance OOS of strategy n*, selected as best IS, for the combination c.
Oos_mean= results.OOS_mean_performance#Mean(R)^c in the paper/ mean of OOS performance of all strategies for each partition
#results=results.copy c in C_S in the paper / set of CSVC combinations

fsd=PBO.FSD(Oos_selected,Oos_mean)#first order stochastic dominance
ssd=PBO.SSD(Oos_selected,Oos_mean)#second order stochastic dominance
print()
# Extract results for representation of stochastic dominance
_, _, _, grid_fsd, Fx, Fy = fsd
_, _, _, grid_ssd, int_Fx, int_Fy = ssd

# Calculate SD2
SD2 = int_Fy - int_Fx
fig, ax1 = plt.subplots(figsize=(9, 6))
# First axis: empirical CDFs
ax1.plot(grid_fsd, Fx, label='Optimized', linestyle='--')
ax1.plot(grid_fsd, Fy, label='Non-optimized')

ax1.set_xlabel('OOS performance')
ax1.set_ylabel('Frequency')
ax1.set_ylim(0, 1)
ax1.legend(loc='upper left')

# Second axis: SD2
ax2 = ax1.twinx()
ax2.plot(grid_ssd, SD2, color='green', label='SD2')
ax2.set_ylabel('Second Order Stochastic Dominance')

#legend
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2, loc='best')
ax1.grid(alpha=0.3)
plt.title('OOS Cumulative Distributions and Stochastic Dominance')
plt.tight_layout()
plt.show()

#summary of PBO framework
PBO_summary = pd.Series({
    'PBO': output['PBO'],
    'Performance degradation beta': B,
    'Performance degradation R2': R_2,
    'Performance degradation p-value': p,
    'Probability of OOS loss': p_loss,
    'FSD': fsd[0],
    'SSD': ssd[0],
    'Mean rank logit': mu,
    'Std rank logit': sigma
})
print(PBO_summary)

print()