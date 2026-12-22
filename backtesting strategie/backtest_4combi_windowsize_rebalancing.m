clear all
etf_names = {'XLU', 'XLY', 'XLC', 'XLP', 'XLE', 'XLF', 'XLV', 'XLI', 'XLB', 'XLRE', 'XLK'};

%% Loading dataset


% Window size (proviamo con 12m e 18m) ipotizziamo 21 gg/m
formationPeriod=252;
%formationPeriod=378;


%Dataset_TT = DatasetTT;
num_cluster=6;

Dataset_TT=readtable("dataret1.xlsx");
Dataset_TT=table2timetable(Dataset_TT);
sp500=Dataset_TT(:,"SP500");
Dataset_TT=Dataset_TT(:,1:end-1);
%% Definizione dei periodi di Backtest
ret = Dataset_TT(timerange("2018-06-19","2025-05-29"), :); % Full sample
prices= ret2tick(ret);

disp("prova")

% Dataset Size
numAssets=size(prices.Variables,2);
numrows=size(prices.Variables,1);

disp("prova")

%Partiamo dall'ipotesi di base (EW) per tutti i portafogli
initialWeights=ones(1,numAssets)/numAssets;

% Warm-up partition of data set timetable.
formationPeriodTT = prices(1:formationPeriod,:);

% ribilanciamenti trimestrali, ipotizzando 252 giorni (annuali) di
%negoziazione: approx (252 / 12 = 21)
rebalancing= 21*3;
%rebalancing= 21*1;

%% Backtest Variables Initialization 
% Parametri
windowSize = formationPeriod;    % 252 o 378
rebalanceStep = rebalancing;     % 63
dates = prices.Properties.RowTimes;

% Output: rendimento per ciascuna strategia ad ogni ribilanciamento
nSteps = floor((height(prices) - windowSize) / rebalanceStep); %floor
stratNames = {'Equally Weighted','HRP','Risk Parity','Volatility Parity','Minimum Variance','Mean-Variance','SP500'};
nStrat = numel(stratNames);

nSteps = floor((height(prices) - windowSize) / rebalanceStep);
RetMatrix = NaN(nSteps, nStrat);  % rendimento per strategia a ogni step
weightsMatrix = NaN(nSteps, numAssets, nStrat - 1);  % pesi (solo per le 6 strategie)

% === Backtest Loop ===
for i = 1:nSteps+1
    startIdx = (i-1)*rebalanceStep + 1;
    endIdx = startIdx + windowSize - 1;

    trainPrices = prices(startIdx:endIdx, :);

    testStartIdx = endIdx + 1;
    testEndIdx = min(testStartIdx + rebalanceStep - 1, height(prices));
    if testEndIdx > height(prices)
        break;
    end

    testPrices = prices(testStartIdx:testEndIdx, :);
    testReturns = tick2ret(testPrices);
    dailyRets = table2array(testReturns);  

    % === pesi  ===
    w_EW  = EW([], trainPrices);
    w_HRP = hrp([], trainPrices, num_cluster);
    w_RP  = RiskParity([], trainPrices)';
    w_VP  = VolParity([], trainPrices);
    w_MV  = MinVariance([], trainPrices);
    w_MVo = MeanVariance_optLong([], trainPrices);

    
    weightsMatrix(i,:,1) = w_EW;
    weightsMatrix(i,:,2) = w_HRP;
    weightsMatrix(i,:,3) = w_RP;
    weightsMatrix(i,:,4) = w_VP;
    weightsMatrix(i,:,5) = w_MV;
    weightsMatrix(i,:,6) = w_MVo;

    % === Rendimento delle strategie  ===
    ret_EW  = dailyRets * w_EW';
    ret_HRP = dailyRets * w_HRP';
    ret_RP  = dailyRets * w_RP';
    ret_VP  = dailyRets * w_VP';
    ret_MV  = dailyRets * w_MV';
    ret_MVo = dailyRets * w_MVo';

    % Rendimento S&P 500
    ret_SPX = sp500(testStartIdx+1:testEndIdx, :) 

   cum_EW  = cumsum(ret_EW);
    cum_HRP = cumsum(ret_HRP);
    cum_RP  = cumsum(ret_RP);
    cum_VP  = cumsum(ret_VP);
    cum_MV  = cumsum(ret_MV);
    cum_MVo = cumsum(ret_MVo);
    cum_SPX = cumsum(ret_SPX.Variables);

RetMatrix(i,:) = [
    cum_EW(end), ...
    cum_HRP(end), ...
    cum_RP(end), ...
    cum_VP(end), ...
    cum_MV(end), ...
    cum_MVo(end), ...
    cum_SPX(end)
];
end

rebalanceDates = dates(windowSize : rebalanceStep : windowSize + rebalanceStep*(nSteps));
perfTT = array2timetable(RetMatrix, ...
    'RowTimes', rebalanceDates, ...
    'VariableNames', stratNames);

%equity curves
%cumulativeReturns = cumprod(1 + RetMatrix)-1; 
cumulativeReturns = cumsum(RetMatrix); 
cumretsp500=cumsum(sp500);
figure;
plot(rebalanceDates, cumulativeReturns(:,1:end-1), 'LineWidth', 1.5);
%plot(dates, cumretsp500, 'LineWidth', 1.5);

legend(stratNames, 'Location', 'southeast');
title('Cumulative Returns');
xlabel('Date');
ylabel('Ptf Value');
grid on;


skew= skewness(RetMatrix);
kurt= kurtosis(RetMatrix)-3;
n_obs= 23;


sd= std(RetMatrix);

mu= mean(RetMatrix);
mu_ann = mu * (4 );
sd_ann = sd * sqrt(4 );

SR=mu./sd;
SR_ann=mu_ann./sd_ann;

sortino_ratio=sortinoRatio(RetMatrix);

PSR= probabilistic_sharpe_ratio(SR,0,n_obs,skew,kurt);



%% export in excel
T = array2table(RetMatrix, 'VariableNames', stratNames);
T = addvars(T, rebalanceDates, 'Before', 1, 'NewVariableNames', 'Date');

% Salva su Excel
writetable(T, 'RetMatrix18m_3m.xlsx');