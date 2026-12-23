Python modules and  scripts on how use it, for evaluating backtest statistical significance and overfitting risk, based on López de Prado & Bailey's papers.

## Modules & Scripts
- `PSR.py` — Sample skewness/kurtosis helpers, asymptotic Sharpe Ratio standard error (`std_SR_hat`), confidence intervals (`two_side_IC`), Probabilistic Sharpe Ratio (`psr`), and Minimum Track Record Length (`MinTRL`).
- `DSR.py` — Analytical expected maximum Sharpe Ratio across trials (`getExpMaxSR`) and Deflated Sharpe Ratio (`dsr`).
- `PBO.py` — Combinatorially Symmetric Cross-Validation (`cscv`) for Probability of Backtest Overfitting, plus First- and Second-Order Stochastic Dominance (`FSD`, `SSD`).
- `psr_test.py` — Synthetic example and plots for `PSR`, `MinTRL`, and Sharpe Ratio confidence bands under normal vs. non-normal returns.
- `pbo_test.py` — Synthetic example for `cscv`, performance degradation regression, logit distribution, and stochastic dominance diagnostics.
- *(DSR example)* — Script/notebook testing `getExpMaxSR` and `dsr` on simulated trial Sharpe Ratios.

## Requirements
- `numpy`, `pandas`, `scipy`, `matplotlib`, `seaborn`

## Notes & Things to Watch Out For
- **Keep units consistent:** `PSR`, `DSR`, and `cscv` expect the Sharpe Ratio, benchmark, skew, kurtosis, and `n` to be on the same frequency (for example, all weekly or all non-annualized). Mixing daily and annualized numbers breaks the math.
- **CSCV partition math:** `cscv` requires `T` to be divisible by `S` (and `S` even), which can force you to trim data. Also double-check rank ties and boundary cases in `omega` when you have few strategies.
- **Don't pair small `T` with large `N` (like in `DSR_test`):** `T=60` with `N=100` trials is way too noisy. the expected max SR penalty will  give false confidence. Either increase sample length `T` (more observations) or cut down the number of tested variants `N`.
- **Return overlap / autocorrelation:** these scripts assume returns are roughly independent across periods (following López de Prado & Bailey). If the strategy has serial correlation (like overlapping windows), variance estimates can look tighter than they are.

## References
- Bailey, D. H., & López de Prado, M. (2012). *The Sharpe Ratio Efficient Frontier*. Journal of Risk.
- Bailey, D. H., Borwein, J. M., López de Prado, M., & Zhu, Q. J. (2015). *The Probability of Backtest Overfitting*.
- López de Prado, M. *Advances in Financial Machine Learning* (multiple-testing and deflated Sharpe Ratio concepts).
