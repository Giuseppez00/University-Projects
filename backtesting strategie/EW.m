function new_weights = EW(~, prices)
    
    numAssets = size(prices.Variables,2);
    new_weights = ones(1,numAssets)/numAssets;

end