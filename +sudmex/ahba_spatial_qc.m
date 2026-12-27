function ahba_spatial_qc(xyz, maps, outputDir, label)
% Report observed and null spatial structure with the archived QC definitions.
n = size(xyz, 1);
D = sqrt(sum((reshape(xyz, [], 1, 3) - reshape(xyz, 1, [], 3)).^2, 3));
positive = D > 0;
assert(nnz(positive) == n*(n-1), 'sudmex:AHBASpatialQC', ...
    'Selected centroid coordinates must be finite and unique.');
W = zeros(size(D));
W(positive) = 1 ./ D(positive);
Z = (maps - mean(maps, 1)) ./ std(maps, 0, 1);
moran = n * sum(Z .* (W * Z), 1) ./ (sum(W, 'all') * sum(Z.^2, 1));
M = table(moran(1), mean(moran(2:end)), std(moran(2:end)), ...
    'VariableNames', {'ObservedMoranI','NullMean','NullSD'});
writetable(M, fullfile(outputDir, label + "_SpatialQC_MoranI.csv"));

[left, right] = find(triu(true(n), 1));
distance = D(sub2ind([n,n], left, right));
edges = unique(quantile(distance, linspace(0, 1, 13)));
if isscalar(edges)
    bins = ones(size(distance));
    nBins = 1;
else
    bins = discretize(distance, edges);
    nBins = numel(edges) - 1;
end
nMaps = size(maps, 2);
gamma = nan(nBins, nMaps);
counts = zeros(nBins, 1);
centers = nan(nBins, 1);
for j = 1:nBins
    use = bins == j;
    counts(j) = nnz(use);
    if counts(j) == 0
        continue
    end
    centers(j) = mean(distance(use));
    for first = 1:128:nMaps
        block = first:min(first+127, nMaps);
        difference = Z(left(use), block) - Z(right(use), block);
        gamma(j,block) = mean(difference.^2, 1) / 2;
    end
end
nullBands = prctile(gamma(:,2:end), [2.5, 97.5], 2);
T = table(centers, counts, gamma(:,1), mean(gamma(:,2:end), 2), ...
    nullBands(:,1), nullBands(:,2), 'VariableNames', ...
    {'MeanDistance','NPairs','Observed','NullMean','NullP025','NullP975'});
writetable(T(counts > 0, :), fullfile(outputDir, label + "_SpatialQC_variogram.csv"));
end
