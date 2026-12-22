function sr = sortinoRatio(returns, Rf)
% Calcola Sortino Ratio
% returns: vettore dei rendimenti del portafoglio 
% Rf: rendimento minimo accettabile (default = 0)

    if nargin < 2
        Rf = 0; % valore di default
    end

    % Calcola i rendimenti in eccesso
    excessReturns = returns - Rf;

    % solo rendimenti negativi (downside)
    downsideReturns = excessReturns(excessReturns < 0);

    % evita divisione per zero
    if isempty(downsideReturns)
        sr = Inf;
        return;
    end

    % Sortino Ratio
    Rp = mean(returns);
    downsideDeviation = std(downsideReturns);
    sr = (Rp - Rf) / downsideDeviation;
end