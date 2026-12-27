function result = ahba_fit(options, data4, outputDir)
% Refitting inputs (all files are local):
% expressionFile: CSV, parcel ID in the first column, one column per gene.
% regionalGradientsFile: optional CSV with ROI, Gradient and t columns.
%   Without it, read the three aligned t-statistic vectors from Data 4.
% atlasNii: original resliced Schaefer1000 3-mm atlas NIfTI; requires SPM.
% centroidFile: alternative CSV (ROI ID and equivalent MNI R/A/S in mm).
% spinAssignmentFile: optional MAT overriding rotation generation, with
%   ROI_ID and SpinIndices (destination rows by rotation, source ROI IDs).
%   Original AHBA GUI spin_indices (indices of source rows) are accepted.
% Defaults: 500 left parcels, five components, 5000 spins and bootstrap
% replicates, seed 20261208. roiIDs, nRotations, nBootstrap and seed override
% these settings for sensitivity analyses or smaller validation datasets.

assert(isfield(options, 'expressionFile') && isfile(options.expressionFile), ...
    'sudmex:AHBAExpressionRequired', 'Set expressionFile to the ROI-by-gene AHBA CSV.');
roiIDs = getOption(options, 'roiIDs', (1:500)');
roiIDs = validateIDs(roiIDs);
nComponents = 5;
nRotations = getOption(options, 'nRotations', 5000);
nBootstrap = getOption(options, 'nBootstrap', 5000);
seed = getOption(options, 'seed', 20261208);
validateattributes(nRotations, {'numeric'}, {'scalar','integer','>=',2});
validateattributes(nBootstrap, {'numeric'}, {'scalar','integer','>=',2});
validateattributes(seed, {'numeric'}, {'scalar','integer','>=',0,'<=',2^32-1});
assert(numel(roiIDs) > nComponents + 1, 'sudmex:AHBAInsufficientParcels', ...
    'At least seven parcels are needed for five PLS components.');

priorRng = rng;
restoreRng = onCleanup(@() rng(priorRng)); %#ok<NASGU>
rng(seed, 'twister');
[X, genes, originalIndices] = readExpression(options.expressionFile, roiIDs);
observed = readImagingMaps(options, data4, roiIDs);
assert(all(isfinite(observed), 'all') && all(std(observed, 0, 1) > 0), ...
    'sudmex:AHBATstatisticInvalid', 'The aligned t maps must be finite and nonconstant.');
[A, V] = compressExpression(X, nComponents);
clear X
[spinRows, nullMethod, xyz] = sudmex.ahba_spins(options, roiIDs, nRotations);
rngAfterSpins = rng;

fitTables = cell(3, 1);
for gradient = 1:3
    rng(rngAfterSpins);
    label = "G" + gradient;
    y = observed(:, gradient);
    yStandardized = (y - mean(y)) / std(y);
    [score, weight, incrementalPct] = fitSimpls(A, yStandardized, nComponents);
    spinIncrements = refitSpatialMaps(A, y, spinRows, nComponents);
    incrementalP = spatialP(spinIncrements, incrementalPct);
    cumulativePct = cumsum(incrementalPct);
    cumulativeP = spatialP(cumsum(spinIncrements, 2), cumulativePct);
    q = sudmex.bh(incrementalP(:));
    qCumulative = sudmex.bh(cumulativeP(:));
    scoreR = (score' * (y - mean(y))) / norm(y - mean(y));
    selected = find(q < 0.05);
    selected = selected(1:min(numel(selected), 2));
    T = table(repmat(label, nComponents, 1), (1:nComponents)', ...
        incrementalPct(:), cumulativePct(:), scoreR, incrementalP(:), q(:), ...
        cumulativeP(:), qCumulative(:), ismember((1:nComponents)', selected), 'VariableNames', ...
        {'Gradient','Component','YVarianceIncrementalPct','YVarianceCumulativePct', ...
        'ScoreY_Pearson_Descriptive','PSpatial_Incremental','QBH_Incremental', ...
        'PSpatial_Cumulative','QBH_Cumulative','SelectedForBootstrap'});
    fitTables{gradient} = T;
    columns = cellstr("PLS" + (1:nComponents));
    writetable(T, fullfile(outputDir, label + "_components.csv"));
    writetable(array2table(spinIncrements, 'VariableNames', columns), ...
        fullfile(outputDir, label + "_spatial_null_increments.csv"));
    if ~isempty(xyz)
        sudmex.ahba_spatial_qc(xyz, [y, y(spinRows)], outputDir, label);
    end
    if ~isempty(selected)
        writeBootstraps(outputDir, label, A, V, y, roiIDs, genes, originalIndices, ...
            yStandardized, score, weight, selected, nBootstrap);
    end
end
components = vertcat(fitTables{:});
writetable(components, fullfile(outputDir, 'PLS_components.csv'));
SpinIndices = roiIDs(spinRows); %#ok<NASGU>
ROI_ID = roiIDs; %#ok<NASGU>
save(fullfile(outputDir, 'PLS_spin_assignments.mat'), 'SpinIndices', 'ROI_ID', 'nullMethod');
settings = struct('nParcels', numel(roiIDs), 'nGenes', numel(genes), ...
    'nComponents', nComponents, 'nRotations', nRotations, 'nBootstrap', nBootstrap, ...
    'maxBootstrapComponents', 2, 'randomSeed', seed, 'nullMethod', nullMethod);
writelines(string(jsonencode(settings, 'PrettyPrint', true)), ...
    fullfile(outputDir, 'Transcriptomics_settings.json'));
writelines(["Mode: refit with the supplied AHBA expression and spatial inputs."; ...
    "Spatial tests refit five components after each rotation and apply BH to incremental p values within gradient."; ...
    "The cumulative PLS results are diagnostic. Genes are selected using |BR| > 3 and approximate BH q < 0.05."; ...
    "Metascape and cell-type or developmental enrichment were not rerun."], ...
    fullfile(outputDir, 'Transcriptomics_sources.txt'));
result = struct('components', components, 'settings', settings);
end

function value = getOption(options, fieldName, default)
value = default;
if isfield(options, fieldName) && ~isempty(options.(fieldName))
    value = options.(fieldName);
end
end

function ids = validateIDs(ids)
if ~isnumeric(ids)
    ids = str2double(string(ids));
end
ids = double(ids(:));
assert(all(isfinite(ids) & ids > 0 & ids == fix(ids)) && numel(unique(ids)) == numel(ids), ...
    'sudmex:AHBARoiID', 'Parcel IDs must be unique positive integers.');
end

function [X, genes, originalIndices] = readExpression(path, roiIDs)
geneNames = readGeneHeader(path);
T = readtable(path, 'VariableNamingRule', 'preserve');
assert(width(T) >= 6 && numel(geneNames) == width(T)-1, 'sudmex:AHBAExpressionLayout', ...
    'Expected parcel ID in column 1 and at least five named gene columns.');
sourceIDs = validateIDs(T{:,1});
[present, rows] = ismember(roiIDs, sourceIDs);
assert(all(present), 'sudmex:AHBAExpressionAlignment', ...
    'The expression matrix is missing %d requested parcel IDs.', nnz(~present));
assert(all(strlength(geneNames) > 0) && numel(unique(upper(geneNames))) == numel(geneNames), ...
    'sudmex:AHBAExpressionLayout', 'Gene names must be nonempty and unique.');
try
    X = double(T{rows, 2:end});
catch
    X = nan(numel(rows), width(T)-1);
    for g = 1:size(X, 2)
        X(:,g) = str2double(string(T{rows,g+1}));
    end
end
assert(isreal(X), 'sudmex:AHBAExpressionLayout', 'Expression values must be real numbers.');
center = mean(X, 1);
scale = std(X, 0, 1);
keep = all(isfinite(X), 1) & isfinite(scale) & scale > 0;
originalIndices = find(keep(:));
genes = geneNames(keep(:));
X = (X(:,keep) - center(keep)) ./ scale(keep);
end

function names = readGeneHeader(path)
file = fopen(path, 'rt', 'n', 'UTF-8');
assert(file >= 0, 'sudmex:AHBAExpressionLayout', 'Unable to read the expression CSV.');
cleanup = onCleanup(@() fclose(file)); %#ok<NASGU>
line = fgetl(file);
assert(ischar(line) && ~isempty(line), 'sudmex:AHBAExpressionLayout', 'The expression CSV is empty.');
line = erase(line, char(65279));
quote = line == '"';
assert(mod(nnz(quote), 2) == 0, 'sudmex:AHBAExpressionLayout', 'Invalid quoted CSV header.');
commas = [0, find(line == ',' & mod(cumsum(quote), 2) == 0), numel(line) + 1];
assert(numel(commas) >= 3, 'sudmex:AHBAExpressionLayout', 'The expression CSV must have multiple columns.');
names = strings(numel(commas)-2, 1);
for j = 1:numel(names)
    value = strip(string(line(commas(j+1)+1:commas(j+2)-1)));
    names(j) = strip(replace(strip(value, 'both', '"'), '""', '"'));
end
end

function Y = readImagingMaps(options, data4, roiIDs)
path = string(getOption(options, 'regionalGradientsFile', ""));
Y = nan(numel(roiIDs), 3);
if strlength(path) > 0
    R = readtable(path, 'VariableNamingRule', 'preserve');
    assert(all(ismember({'ROI','Gradient','t'}, R.Properties.VariableNames)), ...
        'sudmex:AHBATstatisticLayout', 'Regional statistics must contain ROI, Gradient and t columns.');
    for j = 1:3
        G = R(R.Gradient == j, :);
        [present, rows] = ismember(roiIDs, validateIDs(G.ROI));
        assert(all(present), 'sudmex:AHBATstatisticAlignment', ...
            'Gradient G%d is missing requested parcel IDs.', j);
        Y(:,j) = G.t(rows);
    end
else
    assert(strlength(data4) > 0, 'sudmex:AHBATstatisticRequired', ...
        'Supply regionalGradientsFile or the Supplementary Data 4 archive.');
    for j = 1:3
        G = readtable(fullfile(data4, 'Quality checks', "G" + j + "_Imaging_aligned.csv"));
        [present, rows] = ismember(roiIDs, validateIDs(G.ROI_ID));
        assert(all(present), 'sudmex:AHBATstatisticAlignment', ...
            'Archived gradient G%d is missing requested parcel IDs.', j);
        Y(:,j) = G.Y_observed(rows);
    end
end
end

function [A, V] = compressExpression(X, k)
% Keep an orthonormal basis for the expression row space. Single-response
% SIMPLS gives the same scores and variance in this smaller feature basis.
U = null(ones(1, size(X,1)));
C = U' * X;
G = C * C';
[Q, d] = eig((G + G') / 2, 'vector');
keep = d > max(d) * size(G, 1) * eps;
assert(nnz(keep) >= k, 'sudmex:AHBAExpressionRank', ...
    'The aligned expression matrix has insufficient rank for %d components.', k);
scale = sqrt(d(keep))';
A = (U * Q(:,keep)) .* scale;
V = (C' * Q(:,keep)) ./ scale;
end

function [score, W, pct] = fitSimpls(X, y, k)
% Single-response SIMPLS, with orthonormal scores and positive score-y signs.
X = X - mean(X, 1);
y = y - mean(y);
covariance = X' * y;
score = zeros(size(X,1), k);
W = zeros(size(X,2), k);
basis = zeros(size(W));
pct = zeros(1, k);
totalY = y' * y;
for j = 1:k
    t = X * covariance;
    scale = norm(t);
    assert(isfinite(scale) && scale > 0 && totalY > 0, ...
        'sudmex:AHBAFitRank', 'Cannot fit SIMPLS component %d.', j);
    t = t / scale;
    w = covariance / scale;
    loading = X' * t;
    for i = 1:j-1
        v = basis(:,i);
        loading = loading - v * (v' * loading);
    end
    v = loading / norm(loading);
    basis(:,j) = v;
    covariance = covariance - v * (v' * covariance);
    projection = t' * y;
    orientation = 1 - 2 * (projection < 0);
    score(:,j) = t * orientation;
    W(:,j) = w * orientation;
    pct(j) = 100 * projection^2 / totalY;
end
end

function increments = refitSpatialMaps(X, y, spinRows, k)
nRotations = size(spinRows, 2);
increments = zeros(nRotations, k);
for b = 1:nRotations
    [~, ~, increments(b,:)] = fitSimpls(X, y(spinRows(:,b)), k);
end
end

function p = spatialP(nullPct, observedPct)
% Preserve numerical ties in the native SIMPLS statistic expressed as a fraction.
tolerancePct = 100 * 64 * eps;
p = (1 + sum(nullPct >= observedPct - tolerancePct, 1)) / (size(nullPct, 1) + 1);
end

function writeBootstraps(outputDir, label, A, V, y, roiIDs, genes, originalIndices, ...
        yStandardized, score, weight, selected, nBootstrap)
% Store bootstrap weights in the compressed basis, then propagate their
% covariance to gene-level SDs without expanding all draws to all genes.
n = numel(y);
replicates = zeros(size(A,2), numel(selected), nBootstrap);
alignment = zeros(nBootstrap, numel(selected));
reference = weight(:,selected);
for b = 1:nBootstrap
    rows = randi(n, n, 1);
    attempts = 1;
    while numel(unique(rows)) <= max(selected) || std(y(rows)) == 0
        assert(attempts < 100, 'sudmex:AHBABootstrapRank', ...
            'Unable to draw a usable bootstrap sample.');
        rows = randi(n, n, 1);
        attempts = attempts + 1;
    end
    [~, W, ~] = fitSimpls(A(rows,:), yStandardized(rows), max(selected));
    W = W(:,selected);
    dotWeights = sum(reference .* W, 1);
    alignment(b,:) = abs(dotWeights) ./ (vecnorm(reference, 2, 1) .* vecnorm(W, 2, 1));
    replicates(:,:,b) = W .* (1 - 2 * (dotWeights < 0));
end
writetable(array2table(alignment, 'VariableNames', cellstr("PLS" + selected')), ...
    fullfile(outputDir, label + "_bootstrap_alignment.csv"));
for idx = 1:numel(selected)
    j = selected(idx);
    W = reshape(replicates(:,idx,:), size(A,2), nBootstrap);
    W = W - mean(W, 2);
    variance = W * W' / (nBootstrap - 1);
    standardDeviation = sqrt(max(0, sum((V * variance) .* V, 2)));
    geneWeight = V * weight(:,j);
    ratio = geneWeight ./ standardDeviation;
    ratio(~isfinite(ratio)) = NaN;
    normalP = erfc(abs(ratio) / sqrt(2));
    adjusted = sudmex.bh(normalP);
    T = table(genes, originalIndices, geneWeight, standardDeviation, ratio, normalP, adjusted, ...
        'VariableNames', {'Gene','OriginalGeneIndex','PLSWeight','BootstrapSD', ...
        'BootstrapRatio','BootstrapNormalP','BootstrapNormalBH'});
    [~, order] = sort(ratio, 'descend', 'MissingPlacement', 'last');
    T = T(order,:);
    stem = label + "_PLS" + j;
    writetable(T, fullfile(outputDir, stem + "_weights.csv"));
    keep = abs(T.BootstrapRatio) > 3 & T.BootstrapNormalBH < 0.05;
    writelines(T.Gene(keep & T.PLSWeight > 0), fullfile(outputDir, stem + "_positive.txt"));
    writelines(T.Gene(keep & T.PLSWeight < 0), fullfile(outputDir, stem + "_negative.txt"));
    S = table(roiIDs, y, score(:,j), 'VariableNames', {'ROI_ID','ROIfeature','PLSScore'});
    writetable(S, fullfile(outputDir, stem + "_scores.csv"));
end
end
