function [spinRows, method, xyz] = ahba_spins(options, roiIDs, nRotations)
% Precomputed assignments take precedence over generating new centroid rotations.
xyz = [];
if isfield(options, 'spinAssignmentFile') && strlength(string(options.spinAssignmentFile)) > 0
    source = load(options.spinAssignmentFile, 'ROI_ID', 'SpinIndices', 'spin_indices', ...
        'nullMethod', 'null_method');
    assert(isfield(source, 'ROI_ID') && ...
        (isfield(source, 'SpinIndices') || isfield(source, 'spin_indices')), ...
        'sudmex:AHBASpinLayout', 'A spin MAT requires ROI_ID and SpinIndices or spin_indices.');
    sourceIDs = double(source.ROI_ID(:));
    if isfield(source, 'SpinIndices')
        assignments = source.SpinIndices;
    else
        % The original AHBA GUI saves source row positions within ROI_ID.
        indices = double(source.spin_indices);
        assert(all(indices >= 1 & indices <= numel(sourceIDs) & indices == fix(indices), 'all'), ...
            'sudmex:AHBASpinLayout', 'The original spin_indices contain invalid row positions.');
        assignments = sourceIDs(indices);
    end
    assert(isequal(sort(sourceIDs), sort(roiIDs)) && ...
        size(assignments, 1) == numel(sourceIDs) && ...
        size(assignments, 2) >= nRotations, 'sudmex:AHBASpinAlignment', ...
        'The spin assignments must cover exactly the requested parcels and rotations.');
    [~, rowOrder] = ismember(roiIDs, sourceIDs);
    [known, spinRows] = ismember(assignments(rowOrder, 1:nRotations), roiIDs);
    assert(all(known, 'all') && all(sort(spinRows, 1) == (1:numel(roiIDs))', 'all'), ...
        'sudmex:AHBASpinAlignment', 'Every assignment must be a permutation of the requested parcels.');
    method = "External spatial rotation assignments";
    if isfield(source, 'nullMethod')
        method = method + ": " + string(source.nullMethod);
    elseif isfield(source, 'null_method')
        method = method + ": " + string(source.null_method);
    end
    if (isfield(options, 'atlasNii') && isfile(options.atlasNii)) || ...
            (isfield(options, 'centroidFile') && isfile(options.centroidFile))
        xyz = getCentroids(options, roiIDs);
    end
    return
end

xyz = getCentroids(options, roiIDs);
n = numel(roiIDs);
assert(all(isfinite(xyz), 'all') && size(unique(xyz, 'rows'), 1) == n, ...
    'sudmex:AHBACentroidLayout', 'Requested MNI centroids must be finite and distinct.');
spinRows = zeros(n, nRotations, 'uint32');
accepted = 0;
identity = (1:n)';
for attempt = 1:10*nRotations
    [rotation, R] = qr(randn(3));
    rotation = rotation * diag(sign(diag(R)));
    if det(rotation) < 0
        rotation(:,1) = -rotation(:,1);
    end
    assignment = greedyRotationMatch(xyz, xyz * rotation);
    if isequal(assignment, identity)
        continue
    end
    accepted = accepted + 1;
    spinRows(:,accepted) = uint32(assignment);
    if accepted == nRotations
        method = "Spin (MNI volume centroids; one-to-one greedy matching)";
        return
    end
end
error('sudmex:AHBASpinFewRotations', 'Unable to generate %d non-identity rotations.', nRotations);
end

function xyz = getCentroids(options, roiIDs)
if isfield(options, 'atlasNii') && strlength(string(options.atlasNii)) > 0
    xyz = volumeCentroids(options.atlasNii, roiIDs);
    return
end
assert(isfield(options, 'centroidFile') && isfile(options.centroidFile), ...
    'sudmex:AHBASpinInputRequired', 'Provide atlasNii, centroidFile or spinAssignmentFile.');
C = readtable(options.centroidFile, 'VariableNamingRule', 'preserve');
names = string(C.Properties.VariableNames);
idColumn = find(ismember(names, ["ROI Label","ROI_ID","ROI","ID"]), 1);
assert(~isempty(idColumn), 'sudmex:AHBACentroidLayout', ...
    'The centroid table must have numeric IDs in ROI Label, ROI_ID, ROI or ID.');
sourceIDs = C{:,idColumn};
if ~isnumeric(sourceIDs)
    sourceIDs = str2double(string(sourceIDs));
end
assert(numel(unique(sourceIDs)) == height(C), 'sudmex:AHBACentroidLayout', ...
    'The centroid table contains duplicate parcel IDs.');
[present, rows] = ismember(roiIDs, sourceIDs);
assert(all(present), 'sudmex:AHBACentroidAlignment', ...
    'The centroid file is missing %d parcel IDs.', nnz(~present));
coordinateFields = ["R","A","S"];
if ~all(ismember(coordinateFields, names))
    coordinateFields = ["X","Y","Z"];
end
assert(all(ismember(coordinateFields, names)), 'sudmex:AHBACentroidLayout', ...
    'The centroid table must contain R/A/S or X/Y/Z MNI coordinate columns.');
xyz = double(C{rows, coordinateFields});
end

function xyz = volumeCentroids(path, roiIDs)
assert(isfile(path) && exist('spm_vol', 'file') ~= 0 && exist('spm_read_vols', 'file') ~= 0, ...
    'sudmex:AHBACentroidInput', 'Volume centroid extraction requires the atlas file and SPM on the MATLAB path.');
if endsWith(path, '.nii.gz', 'IgnoreCase', true)
    folder = tempname;
    mkdir(folder);
    cleanup = onCleanup(@() rmdir(folder, 's')); %#ok<NASGU>
    files = gunzip(path, folder);
    path = files{1};
end
header = spm_vol(char(path));
assert(isscalar(header) && all(isfinite(header.mat), 'all') && rcond(header.mat) > eps, ...
    'sudmex:AHBACentroidInput', 'Expected a 3D atlas and nonsingular spatial affine.');
atlas = spm_read_vols(header);
voxels = find(atlas > 0);
[matched, rows] = ismember(atlas(voxels), roiIDs);
rows = rows(matched);
[i, j, k] = ind2sub(size(atlas), voxels(matched));
dims = [numel(roiIDs), 1];
assert(all(accumarray(rows, 1, dims) > 0), 'sudmex:AHBACentroidAlignment', ...
    'The atlas is missing voxels for one or more requested parcel IDs.');
centers = [accumarray(rows, i, dims, @mean), accumarray(rows, j, dims, @mean), ...
    accumarray(rows, k, dims, @mean), ones(dims)];
xyz = centers * header.mat(1:3,:)';
end

function assignment = greedyRotationMatch(reference, rotated)
% Reassign the available closest centroid for the parcel whose closest
% remaining match is farthest away. Each source label is used once.
n = size(reference, 1);
distance = sum(reference.^2, 2) + sum(rotated.^2, 2)' - 2 * (reference * rotated');
[sorted, order] = sort(distance, 2, 'ascend');
cursor = ones(n, 1);
best = sorted(:,1);
bestColumn = order(:,1);
used = false(n, 1);
active = true(n, 1);
assignment = zeros(n, 1);
for i = 1:n
    [~, row] = max(best);
    column = bestColumn(row);
    assignment(row) = column;
    used(column) = true;
    active(row) = false;
    best(row) = -Inf;
    changed = find(active & bestColumn == column);
    while ~isempty(changed)
        cursor(changed) = cursor(changed) + 1;
        positions = sub2ind([n, n], changed, cursor(changed));
        best(changed) = sorted(positions);
        bestColumn(changed) = order(positions);
        changed = changed(used(bestColumn(changed)));
    end
end
end
