function wHRP = hrp(~,prices,num_cluster)
%HRP Compute a Hierarchical Risk Parity (HRP) portfolio.
%
% INPUT:
%   prices       - timetable o table con i prezzi storici degli asset.
%   num_cluster  - numero di cluster da considerare nella segmentazione.
%
% OUTPUT:
%   wHRP         - vettore dei pesi del portafoglio secondo HRP.


%disp(class(prices));

numAssets = size(prices.Variables,2);
assetRetn=tick2ret(prices)
%sigma = robustcov(table2array(assetRetn));
 % covariance and correlation matrices
Sigma = cov(table2array(assetRetn));%%%%%%%%%%%%%%%%%%%
C = corrcov(Sigma);

%% grafico heatmap
%figure;
%heatmap(C);

%Hierarchical Clustering
% correlation distance matrix
distCorr = ((1-C)/2).^0.5;
disp(size(distCorr));
% linkage
link = linkage(distCorr);
disp(size(link)); 

%% dendrogram
%figure;
%h = dendrogram(link, ColorThreshold='default');
%set(h, LineWidth=2);
%title('Default Leaf Order');


% Sort assets for quasi-diagonalization 
dummyDist = pdist(eye(size(C,1)));
sortedIdx = optimalleaforder(link, dummyDist);
%heatmap(C(sortedIdx,sortedIdx), XData=sortedIdx, YData=sortedIdx);
% Get clusters
T = cluster(link, 'MaxClust',num_cluster);
% Compute HRP portfolio
wHRP = hrpPortfolio(T,Sigma)
wHRP=wHRP';
end