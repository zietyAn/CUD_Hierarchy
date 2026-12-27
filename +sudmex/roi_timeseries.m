function ts = roi_timeseries(scans, atlasFile)
%ROI_TIMESERIES Average already preprocessed volumes within atlas parcels.
% Requires SPM12. The supplied atlas must match the image grid and order.
assert(exist('spm_vol', 'file') == 2, 'Add SPM12 to the MATLAB path.');
A = spm_vol(char(atlasFile));
assert(isscalar(A), 'The parcel atlas must have one volume.');
labels = spm_read_vols(A);
keep = isfinite(labels) & labels > 0;
assert(isequal(unique(labels(keep)), (1:1000)'), ...
    'Expected Schaefer 1000 parcels with labels 1 to 1000.');
idx = labels(keep);
files = cellstr(string(scans));
headers = cellfun(@spm_vol, files, 'UniformOutput', false);
V = vertcat(headers{:});
ts = zeros(numel(V), 1000);
for t = 1:numel(V)
    assert(isequal(V(t).dim, A.dim) && max(abs(V(t).mat(:) - A.mat(:))) <= 0.001, ...
        'Volume %d does not match the parcel atlas grid.', t);
    v = spm_read_vols(V(t));
    samples = v(keep);
    finite = isfinite(samples);
    counts = accumarray(idx(finite), 1, [1000 1]);
    assert(all(counts > 0), 'Volume %d has a parcel with no finite voxels.', t);
    ts(t, :) = (accumarray(idx(finite), samples(finite), [1000 1]) ./ counts)';
end
end
