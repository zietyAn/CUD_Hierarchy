function results = gradient_run(M, atlas, outDir, opts)
%GRADIENT_RUN BrainSpace embedding and the gradient contrasts used in the paper.
pathsBefore = path;
rngBefore = rng;
cleanupPaths = onCleanup(@() path(pathsBefore)); %#ok<NASGU>
cleanupRng = onCleanup(@() rng(rngBefore)); %#ok<NASGU>
brainspace = char(opts.BrainSpaceDir);
addpath(brainspace, fullfile(brainspace, 'analysis_code'));
assert(strcmp(which('GradientMaps'), fullfile(brainspace, '@GradientMaps', 'GradientMaps.m')), ...
    'The selected BrainSpace GradientMaps is shadowed or missing.');

n = height(M);
r = height(atlas);
controls = M.Group == 0;
meanFC = zeros(r);
for i = find(controls)'
    meanFC = meanFC + sudmex.load_connectivity(M.FCFile(i), r);
end
meanFC = meanFC / nnz(controls);
model = GradientMaps('kernel', 'cosine', 'approach', 'dm', ...
    'n_components', 3, 'random_state', 0);
fitArgs = {'sparsity',90,'alpha',0.5,'diffusion_time',0};
ref = fit(model, meanFC, fitArgs{:});
reference = ref.gradients{1};

% Use the archived HC axes only to settle arbitrary eigenvector signs.
anchor = readmatrix(opts.ReferenceAxesFile, 'NumHeaderLines', 1);
assert(isequal(size(anchor), [r 3]) && all(isfinite(anchor), 'all'), ...
    'ReferenceAxesFile must contain 1,000 rows of G1, G2, G3.');
agreement = diag(corr(reference, anchor));
assert(all(isfinite(agreement)), 'Unable to orient the HC reference gradients.');
if any(abs(agreement) < 0.99)
    warning('CUD:ReferenceMismatch', ...
        'The computed HC reference differs from the study reference. Check cohort, parcel order and FC inputs.');
end
reference(:, agreement < 0) = -reference(:, agreement < 0);

coords = zeros(r, 3, n);
spectrum = zeros(numel(ref.lambda{1}), n);
for i = 1:n
    fitResult = fit(model, sudmex.load_connectivity(M.FCFile(i), r), fitArgs{:});
    % Each person's embedding is rotated to the same fixed HC template.
    source = fitResult.gradients{1};
    [U, ~, V] = svd(reference' * source, 'econ');
    coords(:, :, i) = source * (V * U');
    spectrum(:, i) = fitResult.lambda{1}(:);
    if mod(i, 20) == 0 || i == n
        fprintf('Gradients: %d/%d\n', i, n);
    end
end

X = [ones(n, 1), M.Group, M.Age, M.Sex, M.MeanFD];
out = cell(3, 1);
meanMaps = cell(2, 1);
for g = 1:3
    Y = reshape(coords(:, g, :), r, n)';
    t = contrasts(Y, X);
    t.BHq = sudmex.bh(t.P);
    out{g} = [table(atlas.ROI, repmat(g, r, 1), 'VariableNames', {'ROI','Gradient'}), t];
end
for group = 0:1
    G = mean(coords(:, :, M.Group == group), 3);
    meanMaps{group + 1} = table(repmat(group, r, 1), atlas.ROI, G(:,1), G(:,2), G(:,3), ...
        'VariableNames', {'Group','ROI','G1','G2','G3'});
end
regional = vertcat(out{:});
[whole, wholeValues] = summarize_scope(coords, spectrum, X, atlas, true);
[network, ~] = summarize_scope(coords, spectrum, X, atlas, false);

writetable(regional, fullfile(outDir, 'Regional_gradients.csv'));
writetable(whole, fullfile(outDir, 'Cortical_gradients.csv'));
writetable(network, fullfile(outDir, 'Network_gradients.csv'));
writetable(vertcat(meanMaps{:}), fullfile(outDir, 'aligned_means.csv'));
writetable(array2table(reference, 'VariableNames', {'G1','G2','G3'}), ...
    fullfile(outDir, 'HC_reference.csv'));
names = ["G1","G2","G3","All"];
featureRows = [13:15 19]; % Spatial SD for three axes and their 3D dispersion.
metrics = ["Spatial_SD","Spatial_SD","Spatial_SD","Mean_Squared_Dispersion"];
group = repmat(M.Group, 4, 1);
component = repelem(names', n);
metric = repelem(metrics', n);
value = reshape(wholeValues(:, featureRows), [], 1);
writetable(table(group, component, metric, value, ...
    'VariableNames', {'Group','Component','Metric','Value'}), ...
    fullfile(outDir, 'Gradient_dispersion_values_no_identifiers.csv'));
if opts.SaveSubjectLevel
    ids = M.ID;
    save(fullfile(outDir, 'subject_gradients.mat'), 'ids', 'coords', 'spectrum', '-v7.3');
end
results.regionalFile = fullfile(outDir, 'Regional_gradients.csv');
results.referenceAgreement = agreement';
results.referenceSize = nnz(controls);
end

function [T, values] = summarize_scope(coords, spectrum, X, atlas, whole)
axisName = ["G1","G2","G3"];
metrics = ["Mean","Minimum","Maximum","Range","Spatial_SD","Coordinate_Variance_Percent"];
if whole
    regions = "WholeBrain";
else
    regions = unique(atlas.Network, 'stable');
end
n = size(coords, 3);
pieces = cell(numel(regions), 1);
values = [];
for j = 1:numel(regions)
    if whole
        include = true(height(atlas), 1);
    else
        include = atlas.Network == regions(j);
    end
    G = coords(include, :, :);
    m = nnz(include);
    avg = mean(G, 1);
    low = min(G, [], 1);
    high = max(G, [], 1);
    ss = sum((G - avg) .^ 2, 1);
    total = sum(ss, 2);
    components = [repmat(axisName, 1, numel(metrics)), "All"];
    featureNames = [repelem(metrics, 3), "Mean_Squared_Dispersion"];
    f = cat(2, avg, low, high, high - low, sqrt(ss / (m - 1)), ...
        100 * ss ./ total, total / m);
    if whole
        positive = max(spectrum, 0);
        shares = 100 * positive(1:3, :) ./ sum(positive, 1);
        f = cat(2, f, reshape(shares, 1, 3, n));
        featureNames = [featureNames, repmat("DM_Retained_Spectral_Percent", 1, 3)];
        components = [components, "Unaligned_" + axisName];
    end
    Y = reshape(f, [], n)';
    labels = table(repmat(regions(j), numel(components), 1), components', featureNames', ...
        repmat(m, numel(components), 1), 'VariableNames', {'Region','Component','Metric','N_ROI'});
    pieces{j} = [labels, contrasts(Y, X)];
    if whole
        values = Y;
    end
end
T = vertcat(pieces{:});
T.BHq = nan(height(T), 1);
for metric = unique(T.Metric, 'stable')'
    if whole
        groups = "all";
    else
        groups = unique(T.Component(T.Metric == metric), 'stable')';
    end
    for g = groups
        sel = T.Metric == metric & (whole | T.Component == g);
        if nnz(sel) > 1
            T.BHq(sel) = sudmex.bh(T.P(sel));
        else
            T.BHq(sel) = T.P(sel);
        end
    end
end
end

function T = contrasts(Y, X)
s = sudmex.ols(Y, X, 2);
control = X(:, 2) == 0;
T = table(mean(Y(control, :), 1)', mean(Y(~control, :), 1)', s.beta', s.se', ...
    s.lower', s.upper', s.t', repmat(s.df, size(Y, 2), 1), s.p', ...
    'VariableNames', {'MeanHC','MeanCUD','Difference','SE','CI95_Lower','CI95_Upper','t','DF','P'});
end
