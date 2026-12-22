function std_dev = standard_deviation_sharpe_ratio(sharpe_ratio, num_obs, skewness, kurtosis)
    % Default skewness = 0, kurtosis = 3 se non forniti
    if nargin < 3
        skewness = 0;
    end
    if nargin < 4
        kurtosis = 3;
    end

    std_dev = sqrt(...
        (1 - skewness .* sharpe_ratio + ...
         ((kurtosis - 1)/4) .* sharpe_ratio.^2 ) ./ (num_obs - 1));
end