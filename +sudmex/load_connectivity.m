function [Z, DC0, usedStoredDegree] = load_connectivity(path, n)
%LOAD_CONNECTIVITY Read one Fisher-z matrix from the analysis cache.
s = load(path, 'Z', 'DC0');
assert(isfield(s, 'Z') && isnumeric(s.Z) && isreal(s.Z) ...
    && isequal(size(s.Z), [n n]) && all(isfinite(s.Z), 'all'), ...
    'Expected a finite %d-by-%d Fisher-z matrix named Z in %s.', n, n, path);
Z = double(s.Z);
assert(max(abs(Z - Z'), [], 'all') < 1e-5, 'Non-symmetric FC in %s.', path);
assert(max(abs(diag(Z))) < 1e-5, 'Expected zero diagonal in %s.', path);
Z = (Z + Z') / 2;
Z(1:n+1:end) = 0;

usedStoredDegree = isfield(s, 'DC0');
if usedStoredDegree
    DC0 = reshape(double(s.DC0), 1, []);
    assert(numel(DC0) == n && all(isfinite(DC0)), 'Invalid DC0 in %s.', path);
    assert(max(abs(DC0 - sum(Z, 2)')) < 1e-3, 'DC0 does not match Z in %s.', path);
else
    DC0 = sum(Z, 2)';
end
end
