function psr = probabilistic_sharpe_ratio(sharpe_ratio, bench_sharpe_ratio, num_obs, skewness, kurtosis)
    sr_diff = sharpe_ratio - bench_sharpe_ratio;
    sr_vol = standard_deviation_sharpe_ratio(sharpe_ratio, num_obs, skewness, kurtosis);
    psr = normcdf(sr_diff ./ sr_vol);
end