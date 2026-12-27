function q = bh(p)
%BH Benjamini-Hochberg adjustment over one family of finite P values.
q = nan(size(p));
idx = find(isfinite(p));
if isempty(idx)
    return
end
assert(all(p(idx) >= 0 & p(idx) <= 1), 'P values must be between zero and one.');
[sorted, order] = sort(p(idx));
m = numel(sorted);
adjusted = cummin(sorted(:) .* m ./ (1:m)', 'reverse');
q(idx(order)) = min(adjusted, 1);
end
