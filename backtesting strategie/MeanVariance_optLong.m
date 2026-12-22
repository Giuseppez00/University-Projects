function new_weights = MeanVariance_optLong(~, prices)

numAssets = width(prices);
numSample = height(prices);

sigma = robustcov(table2array(tick2ret(prices)));
mu = mean(table2array(tick2ret(prices)))';
mu0 = mean(mu);

unone = ones(numAssets, 1);

Aeq = [unone'; mu'];
beq = [1; mu0];
lower_bound = zeros(numAssets, 1);
upper_bound = ones(numAssets, 1);

new_weights = quadprog(2*sigma,[], ...
    [],[], ...
    Aeq, beq, ...
    lower_bound, upper_bound);
new_weights=new_weights';
end
