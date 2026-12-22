function new_weights = RiskParity(~, prices)
    
    numAssets = size(prices.Variables,2);
    sigma = robustcov(table2array(tick2ret(prices)));

    ub = ones(numAssets, 1);
    
    %  risk budgeting portfolio è una strategia di allocazione che si
    %  concentra solo sul rischio senza considerare i rendimenti, con
    %  l'obiettivo di ottenere un'allocazione in cui ciascun asset contribuisce ad un determinato livello di rischio.
    %  the budget is set the same for all assets.
    
    new_weights = riskBudgetingPortfolio(sigma, ub/numAssets);
    new_weights = new_weights/sum(new_weights);

end
%cercare sull'help riskBudgetingPortfolio per capire il funzionamento