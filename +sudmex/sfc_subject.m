function [sensory, whole, restricted] = sfc_subject(Z, seedIds, selectedIds)
% Exact-length walks in the two 5%-density graphs used in the study.
% Adapted from SFC Lab's sfc_six_walk and compute_subject_sfc.
Z = double(Z);
n = size(Z,1);
assert(isequal(size(Z), [n n]) && n >= 3 && isreal(Z) && all(isfinite(Z(:))), ...
    'Fisher-z connectivity must be a finite real square matrix.');
assert(max(abs(Z-Z.'),[],'all') < 1e-5, 'The Fisher-z matrix is not symmetric.');
Z = (Z+Z.')/2;
upper = find(triu(true(n),1));
edgeCount = round(0.05*numel(upper));
assert(edgeCount > 0, 'The 5%% graph contains no edges for this atlas.');
assert(all(ismember(selectedIds,1:n)) && numel(unique(selectedIds)) == numel(selectedIds), ...
    'Craving seeds must be distinct atlas parcel IDs.');

% Whole cortex: take the strongest signed edges, not the largest magnitudes.
A = top_edges(Z(upper), upper, edgeCount, n);
sensory = [];
if ~isempty(seedIds)
    assert(numel(seedIds) == 6 && numel(unique(seedIds)) == 6 && ...
        all(ismember(seedIds,1:n)), 'Expected six distinct sensory seed parcel IDs.');
    positive = Z(upper)>0;
    assert(nnz(positive) >= edgeCount,'Not enough positive edges for the sensory graph.');
    sensoryGraph = top_edges(tanh(Z(upper(positive))), upper(positive), edgeCount, n);
    indicators = zeros(n,8);
    indicators(sub2ind([n 8],reshape(seedIds,1,[]),1:6)) = 1;
    indicators(:,7) = sum(indicators(:,1:3),2);
    indicators(:,8) = sum(indicators(:,4:6),2);
    sensory = zeros(n,10,8);
    for step = 1:10
        indicators = sensoryGraph*indicators;
        sigma = std(indicators,0,1);
        values = zeros(n,8);
        ok = sigma > 0;
        values(:,ok) = (indicators(:,ok)-mean(indicators(:,ok),1))./sigma(ok);
        sensory(:,step,:) = reshape(values,n,1,8);
    end
end

whole = zeros(n,5,'single');
restricted = zeros(n,5,'single');
W = full(A);
offDiagonal = ~eye(n);
for step = 1:5
    % Return walks count in later powers even though the diagonal is excluded
    % from normalization and from the regional degree.
    offValues = W(offDiagonal);
    sigma = std(offValues,0);
    if sigma > 0
        standardized = zeros(n);
        standardized(offDiagonal) = (offValues-mean(offValues))/sigma;
        whole(:,step) = single(sum(standardized,1)).';
        if ~isempty(selectedIds)
            restricted(:,step) = single(sum(standardized(selectedIds,:),1)).';
        end
    end
    if step < 5
        W = W*A;
    end
end
end

function A = top_edges(values, index, count, n)
% The second column fixes cutoff ties in MATLAB's upper-triangle order.
[~,order] = sortrows([-values(:) index(:)],[1 2]);
[row,column] = ind2sub([n n],index(order(1:count)));
A = sparse(row,column,ones(count,1),n,n);
A = A+A.';
end
