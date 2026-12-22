%filename = 'df_etf_sector.xlsx';

%DatasetTT= table2timetable(readtable(filename, Sheet=2));
%save("DatasetTT", 'DatasetTT');
clear all
etf_names = {'XLU', 'XLY', 'XLC', 'XLP', 'XLE', 'XLF', 'XLV', 'XLI', 'XLB', 'XLRE', 'XLK'};

%% Loading dataset
load("DatasetTT.mat");
%load("assetClass_category.mat");

%category= categorical(Category.assetClass);


% Window size (proviamo con 12m e 18m) ipotizziamo 21 gg/m
formationPeriod=252;
%formationPeriod=378;


Dataset_TT = DatasetTT;
num_cluster=4;

%% Definizione dei periodi di Backtest
prices = Dataset_TT(timerange("2018-06-19","2025-04-10"), :); % Full sample
%prices = Dataset_TT(timerange("2018-06-19","2022-12-31"), :); % In sample
%prices = Dataset_TT(timerange("2023-01-01","2025-04-10"), :); % Out of sample

disp("prova")

% Dataset Size
numAssets=size(prices.Variables,2);
numrows=size(prices.Variables,1);

disp("prova")

%Partiamo dall'ipotesi di base (EW) per tutti i portafogli
initialWeights=ones(1,numAssets)/numAssets;


% Warm-up partition of data set timetable.
formationPeriodTT = prices(1:formationPeriod,:);

% Compute the initial portfolio weights for each strategy.
% Classical allocation strategies
start_risk_parity = RiskParity(initialWeights,formationPeriodTT);
start_equally_weighted = EW(initialWeights,formationPeriodTT);
start_markowitz = MeanVariance_optLong(initialWeights,formationPeriodTT);
start_markowitz=start_markowitz';

start_min_variance = MinVariance(initialWeights,formationPeriodTT);
start_min_variance=start_min_variance';

start_volatility_parity = VolParity(initialWeights,formationPeriodTT);

start_HRP= hrp(initialWeights,formationPeriodTT,num_cluster);
start_HRP=start_HRP';

disp(sum(start_risk_parity))
disp(sum(start_equally_weighted))
disp(sum(start_markowitz))
disp(sum(start_min_variance))
disp(sum(start_volatility_parity))
disp(sum(start_HRP))

% ribilanciamenti trimestrali, ipotizzando 252 giorni (annuali) di
%negoziazione: approx (252 / 12 = 21)
rebalancing= 21*3;

% Set the rolling lookback window to be at most 252 days (coherenthly with the
% period of necessarly data needed for the estimates of COv matrix and returns.
% The minimum is set in a way to avoid an ill conditionet Var-Cov matrix.
% we have choose to set it as a proportional number to the number of assets
lookbackWindow  = [2*numAssets formationPeriod]; 
 


transactionsFee = 0.002; 

%Per la strategia EW abbiamo impostato la finestra di lookback a 0 in quanto non richiede informazioni pregresse per determinare lo schema di allocazione 

strategy_EW = backtestStrategy('Equally Weighted', @EW, ...
    'RebalanceFrequency', rebalancing, ...
    'LookbackWindow', 0, ...
    'TransactionCosts', transactionsFee, ...
    'InitialWeights', start_equally_weighted);

strategy_mw_long = backtestStrategy('Markowitz Long', @MeanVariance_optLong, ...
    'RebalanceFrequency', rebalancing, ...
    'LookbackWindow', [formationPeriod, 252*4], ...
    'TransactionCosts', transactionsFee, ...
    'InitialWeights', start_markowitz);

strategy_minvar = backtestStrategy('Minimum Variance', @MinVariance, ...
    'RebalanceFrequency', rebalancing, ...
    'LookbackWindow', lookbackWindow, ...
    'TransactionCosts', transactionsFee, ...
    'InitialWeights', start_min_variance);

strategy_riskp = backtestStrategy('Risk Parity', @RiskParity, ...
    'RebalanceFrequency', rebalancing, ...
    'LookbackWindow', lookbackWindow, ...
    'TransactionCosts', transactionsFee, ...
    'InitialWeights', start_risk_parity);

strategy_volp = backtestStrategy('Volatility Parity', @VolParity, ...
    'RebalanceFrequency', rebalancing, ...
    'LookbackWindow', lookbackWindow, ...
    'TransactionCosts', transactionsFee, ...
    'InitialWeights', start_volatility_parity);

 
strategy_hrp = backtestStrategy('HRP', ...
    @(engineData, prices) hrp(engineData, prices, num_cluster), ...
    'RebalanceFrequency', rebalancing, ...
    'LookbackWindow', lookbackWindow, ...
    'TransactionCosts', transactionsFee, ...
    'InitialWeights', start_HRP);

% Aggregate the strategy objects.
strategies = [strategy_EW, strategy_mw_long, strategy_minvar,strategy_riskp, strategy_volp,strategy_hrp];

backtester = backtestEngine(strategies); % This creat a backtesting engine object

disp("prova3")
backtester = runBacktest(backtester, prices, 'Start', formationPeriod);

disp("prova4")
figure()
equityCurve(backtester)