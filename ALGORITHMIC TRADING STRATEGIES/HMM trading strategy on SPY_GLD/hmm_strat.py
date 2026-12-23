"""
This script implements a Hidden Markov Model (HMM)  trading strategy ON SPY and GLD ETFs. The strategy involves the following steps:
1. Load historical price data from Excel files. 
2. Resample the data to weekly frequency and calculate log returns for both ETFs.
3. Define the number of hidden states. in this case,  2 hidden states and a window size of 104 weeks (approximately 2 years) is used.

4. Perform a walk-forward analysis where, for each week, the model is trained on the previous window of data and used to predict the next week's returns.
5. The HMM is fitted to the training data, and the posterior probabilities of the hidden states are calculated. The state with the lowest mean return is identified as the "bear" state.
6. Based on the predicted probabilities of being in the bear state, the strategy allocates weights to SPY and GLD for the next week's returns.
7. The strategy's returns are calculated using the weighted returns of SPY and GLD.

SPECIFICATIONS OF THE MODEL:
- The model uses a Gaussian HMM with 2 hidden states and diagonal covariance.
- GAUSSIAN modelling is used to capture the nature of the returns. other improvements could be mixture of gaussians or t-distribution to capture fat tails.
- benchmark used is SPY, but in this case, the strategy is designed to switch between SPY and GLD, so a equal weight of SPY and GLD must be more appropriate?
"""


import pandas as pd
import numpy as np
from hmmlearn import hmm
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from fun import plot_states, strategy_stats


# load the data from CSV files
#spy= pd.read_excel('CSSPX_ishares.xlsx', index_col=0, header=2)
spy= pd.read_excel('SPY.xlsx', index_col=0, header=2)

gld = pd.read_excel('GLD.xlsx', index_col=0, header=2)

spy.sort_index(inplace=True)
gld.sort_index(inplace=True)

print()
# Weekly resampling and calculating returns
spy_weekly = spy['Price'].resample('W-FRI').last()
gld_weekly = gld['Price'].resample('W-FRI').last()

#log returns
spy_weekly_log_returns = np.log(spy_weekly / spy_weekly.shift(1)).dropna().to_frame(name='SPY_Return')
gld_weekly_log_returns = np.log(gld_weekly / gld_weekly.shift(1)).dropna().to_frame(name='GLD_Return')
# Combine the two DataFrames on the index (Date)
df_returns = spy_weekly_log_returns.join(gld_weekly_log_returns, how='inner')

#Strategy Parameters
n_components = 2  # Number of hidden states in the HMM
window_size = 104  # Number of weeks to consider for the moving average (approx 2 years of 52 weeks)

strategy_returns = []

# Walk-forward 
for i in range(window_size, len(df_returns)-1):
    train_data = df_returns.iloc[i-window_size:i]
    test_data = df_returns.index[i]#giorno della data attuale 
    scaler = StandardScaler()#non sempre è necessario, valutare se serve o meno
    train_scaled = scaler.fit_transform(train_data[['SPY_Return']])

    #model fitting
    model = hmm.GaussianHMM(n_components=n_components, covariance_type="diag",random_state=0, n_iter=100)
    model.fit(train_scaled)

    #Parameters of the model(probabilities matrix, transiction matrix, means and covariances)
    #posterior probabilities of the hidden states for the training data
    posteriors = model.predict_proba(train_scaled) #posterior prob to stand in state 0 or 1

    #probabilità di trovarsi nello stato attuale pi_t
    pi_t = posteriors[-1]  # posterior probabilities for the last observation in the training data

    #probabilità di trovarsi nello stato successivo pi_t+1
    pi_t_plus_1 = np.dot(pi_t, model.transmat_)  # transition to the next state (oppure pi_t @ model.transmat_)

    #states prediction  
    states = model.predict(train_scaled)  # predict the hidden states for the training data [array di 104 valori, che presenta gli stati associati a ciascuna osservazione passata (in sample)]
    train_data= train_data.copy()
    train_data['State'] = states  # add the predicted states to the training data

    #plotting the states
    #plot_states(train_data)

    #classification of the states
    state_ret = train_data.groupby('State')['SPY_Return'].mean()
    bear_state = state_ret.idxmin()  # state with the lowest mean return

    #allocation( weight = probability of being in state 0 or 1 respectively, if the state is bear, invest in GLD, otherwise invest in SPY)
    w_gld = pi_t_plus_1[bear_state]  # weight for GLD
    w_spy = 1 - w_gld  # weight for SPY

    #strategy return 
    #strategy_return = w_spy * df_returns.loc[test_data, 'SPY_Return'] + w_gld * df_returns.loc[test_data, 'GLD_Return']
    #avendo i rendimenti logaritmici, la formula corretta per calcolare il rendimento della strategia è: r_p=ln(R_p)=ln(w_spy*e^(r_spy)+w_gld*e^(r_gld))
    r_gld = df_returns.loc[test_data, 'GLD_Return']
    r_spy = df_returns.loc[test_data, 'SPY_Return']
    strategy_return = np.log(w_spy * np.exp(r_spy) + w_gld * np.exp(r_gld))

     # store the date and strategy return
    strategy_returns.append((test_data, strategy_return, r_spy, r_gld, w_spy, w_gld))

#Results
strategy_df = pd.DataFrame(strategy_returns, columns=['Date', 'Strategy_Return', 'SPY_Return', 'GLD_Return', 'w_SPY', 'w_GLD'])
strategy_df.set_index('Date', inplace=True)
strategy_df['Cumulative_Strategy_Return'] = (1+ strategy_df['Strategy_Return']).cumprod()
strategy_df['Cumulative_SPY_Return'] = (1+ strategy_df['SPY_Return']).cumprod()

# cumulative returns plot
strategy_df[['Cumulative_Strategy_Return', 'Cumulative_SPY_Return']].plot(figsize=(12, 6), title='HMM strategy')
plt.ylabel('Cumulative Returns')
plt.grid(True)
plt.tight_layout()
plt.show()


#performance analysis
strategy = strategy_stats(strategy_df['Strategy_Return'], frequency='weekly')
spy_stats = strategy_stats(strategy_df['SPY_Return'], frequency='weekly')
gld_stats = strategy_stats(strategy_df['GLD_Return'], frequency='weekly')

summary= pd.DataFrame([strategy, spy_stats, gld_stats], index=['Strategy', 'SPY', 'GLD'])
print(summary.round(4))

print()