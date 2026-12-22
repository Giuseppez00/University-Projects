function weights = hrp_backtest_wrapper(~,num_cluster )
    % Wrapper per backtestEngine compatibile con HRP
    weights = hrp(prices, num_cluster);
end