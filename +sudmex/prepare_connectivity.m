function M = prepare_connectivity(M, manifest, bundledCache, outDir, isTms, n)
%PREPARE_CONNECTIVITY Convert source scans or GUI cache entries to local MATs.
if ~isfolder(outDir)
    mkdir(outDir);
end
inputDir = fileparts(manifest);
usedStoredDegree = false(height(M), 1);
if strlength(bundledCache) > 0
    assert(isfile(bundledCache), 'Missing GUI cache: %s', bundledCache);
    cache = matfile(bundledCache);
    variables = who(cache);
    assert(all(ismember({'ids','FC'}, variables)), 'GUI cache must contain ids and FC.');
    if ismember('fcInfo', variables)
        info = cache.fcInfo;
        assert(isfield(info, 'rho') && info.rho == 0.5 ...
            && (~isfield(info, 'fc') || contains(string(info.fc), 'ridge', 'IgnoreCase', true)), ...
            'The GUI cache must use ridge partial correlation with rho = 0.5.');
    end
    allIds = string(cache.ids);
    allIds = allIds(:);
    dims = size(cache, 'FC');
    dims(end+1:3) = 1;
    assert(isequal(dims, [n n numel(allIds)]) && numel(unique(allIds)) == numel(allIds), ...
        'FC dimensions or cache IDs are invalid.');
    if isTms
        keys = "ses-" + lower(M.Visit) + "_" + M.ID;
    else
        keys = M.ID;
    end
    [found, ix] = ismember(keys, allIds);
    assert(all(found), 'The GUI cache has no matrix for %s.', strjoin(keys(~found), ', '));
    hasDC0 = ismember('DC0', variables);
end

for i = 1:height(M)
    if strlength(bundledCache) > 0
        assert(strlength(M.FCFile(i)) == 0 && strlength(M.SeriesFile(i)) == 0, ...
            'Clear the scan-level paths when using one GUI cache.');
        Z = cache.FC(:, :, ix(i));
        if hasDC0
            DC0 = double(cache.DC0(ix(i), :));
            usedStoredDegree(i) = true;
        else
            DC0 = [];
        end
    else
        assert(xor(strlength(M.FCFile(i)) > 0, strlength(M.SeriesFile(i)) > 0), ...
            'Supply exactly one of SeriesFile and FCFile for %s.', M.ID(i));
        if strlength(M.FCFile(i)) > 0
            source = sudmex.resolve_path(inputDir, M.FCFile(i));
            [storedZ, DC0, usedStoredDegree(i)] = sudmex.load_connectivity(source, n);
            Z = single(storedZ);
        else
            source = sudmex.resolve_path(inputDir, M.SeriesFile(i));
            ts = readmatrix(source);
            assert(size(ts, 2) == n && (isTms || size(ts, 1) == 290), ...
                'Expected %d parcel columns and 290 rows for SUDMEX-CONN: %s.', n, source);
            [Z, DC0] = sudmex.ridge_fc(ts);
            usedStoredDegree(i) = true;
        end
    end
    assert(isnumeric(Z) && isreal(Z) && all(isfinite(Z), 'all') ...
        && isequal(size(Z), [n n]) && max(abs(double(Z) - double(Z)'), [], 'all') < 1e-5 ...
        && max(abs(diag(Z))) < 1e-5, 'Invalid Fisher-z matrix for %s.', M.ID(i));
    F = double(Z);
    F = (F + F') / 2;
    F(1:n+1:end) = 0;
    Z = single(F);
    if isempty(DC0)
        DC0 = sum(double(Z), 2)';
    end
    assert(numel(DC0) == n && all(isfinite(DC0)) ...
        && max(abs(reshape(DC0, 1, []) - sum(double(Z), 2)')) < 1e-3, ...
        'Invalid or inconsistent DC0 for %s.', M.ID(i));
    file = fullfile(outDir, sprintf('scan_%03d.mat', i));
    save(file, 'Z', 'DC0');
    M.FCFile(i) = string(file);
end
M.StoredDegreePrecision = usedStoredDegree;
if ~isTms && any(~usedStoredDegree)
    warning('CUD:FCPrecision', ...
        'At least one input lacked DC0. Its screening degree was calculated from the stored Fisher-z matrix.');
end
end
