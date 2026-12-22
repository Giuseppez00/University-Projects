function new_weights = MinVariance(~, prices)

    sigma = robustcov(table2array(tick2ret(prices)));
    numAssets = width(prices);
    ub = ones(numAssets, 1);
    lb = zeros(numAssets, 1);

    new_weights = fmincon(@(x)sum(x'*sigma*x) ...
        , ub/numAssets, [], [], ub', 1, lb, ub);
    new_weights=new_weights';
end