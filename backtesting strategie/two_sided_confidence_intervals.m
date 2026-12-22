function [lower_bound, upper_bound] = two_sided_confidence_intervals(sharpe_ratio, standard_deviation, confidence_level)
    alpha = 1 - confidence_level;
    Z_alpha_over_2 = norminv(1 - alpha/2);
    
    lower_bound = sharpe_ratio - Z_alpha_over_2 .* standard_deviation;
    upper_bound = sharpe_ratio + Z_alpha_over_2 .* standard_deviation;
end