function result = ols(Y, X, contrast)
%OLS Fit multiple outcomes to the same design and report one t contrast.
Y = double(Y);
X = double(X);
n = size(X, 1);
k = size(X, 2);
assert(size(Y, 1) == n && all(isfinite(Y), 'all') && all(isfinite(X), 'all'), ...
    'The design and outcomes must contain matching, complete rows.');
assert(n > k && rank(X) == k, 'The model design is rank deficient.');
if isscalar(contrast)
    c = zeros(k, 1);
    c(contrast) = 1;
else
    c = contrast(:);
end
assert(numel(c) == k && any(c ~= 0), 'Invalid contrast.');

[Q, R] = qr(X, 0);
coefficients = R \ (Q' * Y);
residuals = Y - X * coefficients;
df = n - k;
variance = sum(residuals .^ 2, 1) / df;
result.beta = c' * coefficients;
result.se = sqrt(sum((R' \ c) .^ 2) .* variance);
result.t = result.beta ./ result.se;
result.t(~isfinite(result.t)) = NaN;
result.p = 2 * tcdf(-abs(result.t), df);
crit = tinv(0.975, df);
result.lower = result.beta - crit * result.se;
result.upper = result.beta + crit * result.se;
result.df = df;
end
