
import numpy as np
import pandas as pd

from itertools import combinations
from scipy.stats import rankdata

# Backtest Overfitting arises when a researcher tests multiple strategy
# configurations and selects the one displaying the best historical
# performance. Even when the underlying strategies have no genuine
# predictive power, the selection process can identify configurations
# that appear profitable simply because of random noise.

# This creates a selection bias: the best in-sample result is likely
# to overestimate the strategy's true performance and may not persist
# out-of-sample.

# Traditional hold-out methods attempt to address this problem by
# separating the available data into IS and OOS. However, a
# single hold-out does not fully account for the number of trials
# performed during strategy development.

# This module provides a battery of functions (based on # Bailey, D. H., Borwein, J. M., López de Prado, M., & Zhu, Q. J. (2015). "The Probability of Backtest Overfitting."#
# to quantify the risk associated with selecting strategies based on historical performance.

# - sharpe_ratio(returns) --> Computes the non-annualized Sharpe Ratio.
# - cscv(returns, S, performance_metric=sharpe_ratio,higher_is_better) --> P.[10-13] Implements the CSCV algorithm and estimates the PBO.
# - FSD(x, y) --> Tests for First-Order Stochastic Dominance between two empirical distributions.
# - SSD(x, y) --> Tests for Second-Order Stochastic Dominance between two empirical distributions.

# This set of functions can be useful in the developement of systematic 
# strategies involving parameter optimization, model selection,
# or the comparison of multiple investment rules.


## - Model-free and nonparametric
## - Flexibility: The procedure is not restricted to the Sharpe Ratio. Alternative performance metrics are allowed.
## - No single fixed hold-out: All possible combinations of S/2 partitions are considered as IS samples, with the complementary partitions used as OOS.

# The CSCV results can be used to perform additional diagnostic analyses: P.[13-18] (section 3)
# - Performance degradation --> P.[14-15] Examines the relationship between the selected strategy's IS and OOS performance, through a regression of OOS performance on IS performance.
# - Probability of loss --> P.[14-15] proportion of CSCV combinations in which the selected strategy generates negative OOS performance.
# - Stochastic Dominance --> P.[18] Compares the distribution of the selected strategy's OOS performance with the distribution of the mean OOS performance across all candidate strategies.



def sharpe_ratio(returns):
    """
    Calculate the non-annualized Sharpe ratio.
    """
    std = np.std(returns, ddof=1)
    if std == 0:
        return np.nan

    return np.mean(returns) / std


def cscv(returns, S=20, performance_metric=sharpe_ratio,
         higher_is_better=True):
    """
    Combinatorially Symmetric Cross-Validation (CSCV) algorithm
    to estimate the Probability of Backtest Overfitting (PBO).

    Based on Algorithm 2.3 in Bailey et al. (2015).

    Parameters:
    
    returns : pd.DataFrame or np.ndarray
        Performance matrix of shape (T, N), where T represents
        observations and N represents strategy configurations.

    S : int
        Number of equally sized, non-overlapping partitions.
        Must be an even integer.

    performance_metric : callable
        Function used to evaluate the performance of each strategy.
        Must accept a one-dimensional array and return a scalar.

    higher_is_better : bool, related to performance metric chosen, 
        If True, higher performance values are preferred.
        If False, lower values are preferred.
        e.g for SR select TRUE.

    Returns
    
    dict
        Dictionary containing:
        - PBO: Probability of Backtest Overfitting.
        - logits: Logit values across all combinations.
        - results: Detailed results for each combination.
        - n_combinations: Total number of combinations.
    """    
    # 1. Input check
    if isinstance(returns, pd.DataFrame):
        strategy_names = returns.columns.to_list()
        M = returns.to_numpy(dtype=float)
    else:
        M = np.asarray(returns, dtype=float)
        strategy_names = list(range(M.shape[1])) if M.ndim == 2 else []
    if M.ndim != 2:
        raise ValueError("Returns must be a 2-dimensional matrix.")
    T, N = M.shape
    if N < 2:
        raise ValueError("At least two strategies are required.")
    if not np.isfinite(M).all():
        raise ValueError("Returns contain NaN or infinite values.")
    if not isinstance(S, (int, np.integer)) or isinstance(S, bool):
        raise ValueError("S must be an integer.")
    if S < 2 or S % 2 != 0:
        raise ValueError("S must be an even integer greater than 1.")
    if S > T or T % S != 0:
        raise ValueError("T must be divisible by S, with S <= T.")
    # 2. Partition the performance matrix
    partitions = np.split(M, S, axis=0) #S partitions form the M matrix

    # 3. all possible combinations of S/2 partitions
    half_S = S // 2
    all_combinations = list(combinations(range(S), half_S))
    n_combinations = len(all_combinations)

    logits = []
    results = []
    # 4. CSCV procedure
    for combination in all_combinations:
        # 4a. IS and OOS datasets
        is_indices = list(combination)
        oos_indices = [i for i in range(S) if i not in is_indices]
        # Preserve original chronological order
        M_is = np.concatenate([partitions[i] for i in is_indices], axis=0)
        M_oos = np.concatenate([partitions[i] for i in oos_indices], axis=0)
        
        # 4b. IS and OOS performance for each strategy
        is_performance = np.array([performance_metric(M_is[:, j]) for j in range(N)])
        oos_performance = np.array([performance_metric(M_oos[:, j]) for j in range(N)])
        if not np.isfinite(is_performance).all():
            raise ValueError("Invalid IS performance metric.")
        if not np.isfinite(oos_performance).all():
            raise ValueError("Invalid OOS performance metric.")
        
        # 4c. Select the optimal IS strategy
        if higher_is_better:
            best_idx = np.argmax(is_performance)
        else:
            best_idx = np.argmin(is_performance)
        # 4d. Rank all strategies OOS     
        oos_scores = (oos_performance if higher_is_better else -oos_performance)
        oos_ranks = rankdata(oos_scores, method="average")
        # OOS rank of the strategy selected IS
        selected_oos_rank = oos_ranks[best_idx]
        
        # 4e. relative rank and logit
        omega = selected_oos_rank / (N + 1)
        logit = np.log(omega / (1 - omega))
        logits.append(logit)
        results.append({
            "IS_partitions": is_indices,
            "OOS_partitions": oos_indices,
            "IS_best_strategy": strategy_names[best_idx],
            "IS_best_performance": is_performance[best_idx],
            "OOS_selected_performance": oos_performance[best_idx],
            "OOS_selected_rank": selected_oos_rank,
            "OOS_relative_rank": omega,
            #"OOS_all_performances": oos_performance.copy(),
            "OOS_mean_performance": np.mean(oos_performance),# necessary for stochastic dominance analysis
            "logit": logit
        })

    # 5. Estimate Probability of Backtest Overfitting
    logits = np.asarray(logits)
    PBO = np.mean(logits < 0)
    results = pd.DataFrame(results)
    return {
        "PBO": PBO,
        "logits": logits,
        "results": results,
        "n_combinations": n_combinations
    }


def FSD(x,y):
    """
    1^st Order Stochastic Dominance:
    Given two probability distributions X and Y, with cumulative
    distribution functions F_X and F_Y, X dominates Y in the
    first-order stochastic sense if:

    F_X(z) <= F_Y(z) for all z,
    with strict inequality for at least one z.

    Equivalently:

    P(X >= z) >= P(Y >= z) for all z.

    FSD implies that X is preferred to Y
    if the utility functions is non-decreasing .
    """
    x = np.asarray(x)
    y = np.asarray(y)
    grid = np.unique(np.concatenate((x, y)))  

    Fx=np.array([np.mean(x<=z) for z in grid])
    Fy=np.array([np.mean(y<=z) for z in grid])

    check1 = np.all(Fx <= Fy)
    check2 = np.any(Fx < Fy)
    res = check1 and check2
    return res,check1,check2,grid, Fx,Fy



def SSD(x,y):
    """
    2^st order Stochastic Dominance:
    Given two Probability distributions X and Y, with cumulative
    distribution functions F_X and F_Y, X dominates Y in the
    second-order stochastic sense if for all concave and non decreasing function x : R+ --> R:

    integral(-inf, z) F_X(t) dt <= integral(-inf, z) F_Y(t) dt
    for all z, with strict inequality for at least one z.
    """
    x = np.asarray(x)
    y = np.asarray(y)
    grid = np.unique(np.concatenate((x, y)))  

    Fx=np.array([np.mean(x<=z) for z in grid])
    Fy=np.array([np.mean(y<=z) for z in grid])

    dx=dy=np.diff(grid)
    integral_Fx=np.zeros_like(grid, dtype=float)
    integral_Fx[1:]=np.cumsum(Fx[:-1]*dx)

    integral_Fy=np.zeros_like(grid, dtype=float)
    integral_Fy[1:]=np.cumsum(Fy[:-1]*dy)
    check1= np.all(integral_Fx <= integral_Fy)
    check2 = np.any(integral_Fx < integral_Fy)
    res=(check1 and check2)

    return res,check1,check2, grid,integral_Fx, integral_Fy


    