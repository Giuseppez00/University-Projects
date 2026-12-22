function wHRP = hrpPortfolio(T, Sigma)
%HRPPORTFOLIO Costruisce un portafoglio Hierarchical Risk Parity per
%ciascun cluster
%
% INPUT:
%   T     - Vettore di assegnazione dei cluster (lunghezza = numAsset)
%   Sigma - Matrice di covarianza (numAsset x numAsset)
%
% OUTPUT:
%   wHRP  - Vettore pesi portafoglio HRP dei cluster

    numAssets = length(T);
    clusters = unique(T);
    numClusters = length(clusters);
    
    W = zeros(numAssets, numClusters);  % matrice pesi per ciascun cluster

    % 1: pesi in ciascun cluster con risk budgeting
    for i = 1:numClusters
        clusterAssets = find(T == clusters(i));
        Sigma_i = Sigma(clusterAssets, clusterAssets);

        % Pesi degli asset dell'i-esimo cluster 
        w_i = riskBudgetingPortfolio(Sigma_i, ones(length(clusterAssets),1) / length(clusterAssets));
        W(clusterAssets, i) = w_i;
    end

    %% CovMat tra cluster
    Gamma = W' * Sigma * W;

    %% risk budgeting tra cluster
    gamma = riskBudgetingPortfolio(Gamma, ones(numClusters,1) / numClusters);

    %% pesi finali = pesi nei cluster * pesi dei cluster
    wHRP = W * gamma;
    wHRP = wHRP / sum(wHRP);
end