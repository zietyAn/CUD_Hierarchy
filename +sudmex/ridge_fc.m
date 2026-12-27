function [Z, DC0] = ridge_fc(ts)
%RIDGE_FC Fisher-z ridge partial correlations, as in the study's SFC Lab.
ts = double(ts);
assert(ismatrix(ts) && size(ts, 1) > 2 && all(isfinite(ts), 'all'), ...
    'Time series must be a finite time-by-parcel matrix.');
assert(all(std(ts, 0, 1) > eps), 'A parcel time series is constant.');
n = size(ts, 2);
C = cov(ts);
C = C / sqrt(mean(diag(C) .^ 2));
P = -((C + 0.5 * eye(n)) \ eye(n));
d = sqrt(abs(diag(P)));
Z = P ./ (d * d');
Z(1:n+1:end) = 0;
Z = atanh(max(-0.999999, min(0.999999, Z)));
Z = (Z + Z') / 2;
DC0 = sum(Z, 2)';
Z = single(Z);
end
