import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def plot_states(df, title='Returns grouped by States'):
    for state in df['State'].unique():
        subset = df[df['State'] == state]

        plt.scatter(
            subset.index,
            subset['SPY_Return'],
            label=f'State {state}',
            alpha=0.6
        )

    plt.title(title)
    plt.xlabel('Date')
    plt.ylabel('SPY Log Returns')
    plt.legend()
    plt.grid(True)
    plt.show()


def strategy_stats(log_returns, frequency='daily'):
    periods_per_year = {
        'daily': 252,
        'weekly': 52,
        'monthly': 12
    }

    returns = log_returns.dropna()
    n_periods = len(returns)
    years = n_periods / periods_per_year[frequency]

    # Wealth index: correct compounding of log returns
    wealth = np.exp(returns.cumsum())

    # Annualized arithmetic mean of simple returns
    simple_returns = np.expm1(returns)
    mean_return = simple_returns.mean() * periods_per_year[frequency]

    # CAGR
    cagr = wealth.iloc[-1] ** (1 / years) - 1

    # Annualized standard deviation of simple returns
    std_dev = simple_returns.std() * np.sqrt(periods_per_year[frequency])

    # Drawdowns
    peaks = wealth.cummax()
    drawdowns = 1 - wealth / peaks
    max_dd = drawdowns.max()
    avg_dd = drawdowns[drawdowns > 0].mean()

    # Annualized Sharpe ratio, assuming zero risk-free rate
    sharpe_ratio = (
        simple_returns.mean() / simple_returns.std()
        * np.sqrt(periods_per_year[frequency])
        if simple_returns.std() > 0 else np.nan
    )

    return {
        'Mean Return (Annualized)': mean_return,
        'CAGR': cagr,
        'Standard Deviation (Annualized)': std_dev,
        'Max Drawdown': max_dd,
        'Average Drawdown': avg_dd,
        'Sharpe Ratio (Annualized)': sharpe_ratio,
    }



def strategy_stats2(returns, frequency='daily'):
    periods_per_year = {'daily': 252, 'weekly': 52, 'monthly': 12}
    #CAGR = (Ending Value / Beginning Value) ^ (1 / Number of Years) - 1
    cumulative_return = (1 + returns).prod()
    n_periods = len(returns)
    years = n_periods / periods_per_year[frequency]
    cagr= cumulative_return ** (1 / years) - 1

    #Drawdown = (Peak - Trough) / Peak and Max Drawdown = max(Drawdown)
    cumulative_returns = (1 + returns).cumprod()
    peaks = cumulative_returns.cummax()
    dd = (peaks - cumulative_returns) / peaks
    max_dd = dd.max()
    avg_dd= dd[dd>0].mean()  # Average drawdown 

    #Sharpe Ratio = (Mean Return / Standard Deviation) * sqrt(Periods per Year)
    mean_return = returns.mean()* periods_per_year[frequency]  # Annualized mean return
    std_dev = returns.std()* np.sqrt(periods_per_year[frequency])  # Annualized standard deviation
    sharpe_ratio = mean_return / std_dev  # Annualized Sharpe Ratio

    return {
        'Mean Return (Annualized)': mean_return,
        'CAGR': cagr,
        'Standard Deviation (Annualized)': std_dev,
        'Max Drawdown': max_dd,
        'Average Drawdown': avg_dd,
        'Sharpe Ratio (Annualized)': sharpe_ratio,
    }