DISCLAIMER 
This script is a prototype in active development for educational and research purposes only. 
Known limitations to be addressed before the final release:

- Transaction costs and frictions: commissions and transaction costs are not yet modeled.

- Benchmark choice: comparing solely against SPY is incomplete. Because the strategy dynamically rotates between SPY and GLD, an Equal-Weight (50/50) SPY/GLD benchmark is more appropriate.

- Performance metrics and statistical validation: current summary statistics are preliminary. Final validation will incorporate PSR (Probabilistic Sharpe Ratio), DSR (Deflated Sharpe Ratio), PBO (Probability of Backtest Overfitting), and adjustments for multiple testing.

the current implementation uses a 2state Gaussian HMM with a rolling window of 104 week.

This repository will be updated once the final version is ready.
