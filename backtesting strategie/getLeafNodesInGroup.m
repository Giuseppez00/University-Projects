function sortedIdx = getLeafNodesInGroup(link)
    D = pdist(eye(size(link,1)+1));  % dummy distance
    sortedIdx = optimalleaforder(link, D);
end