function new_weights = VolParity(~, prices)
    
    returns = tick2ret(prices, "Method","continuous");
    volatility = sqrt(table2array(var(returns)));

    new_weights = (1./volatility)/sum(1./volatility);

end