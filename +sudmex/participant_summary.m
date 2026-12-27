function participant_summary(M, outDir)
%PARTICIPANT_SUMMARY Table 1 estimates and unadjusted comparisons.
isHC = M.Group == 0;
fields = ["Age","MeanFD","CCQN"];
rows = nan(numel(fields), 5);
for i = 1:numel(fields)
    values = M.(fields(i));
    controls = values(isHC & isfinite(values));
    patients = values(~isHC & isfinite(values));
    if fields(i) == "CCQN"
        rows(i,3:4) = [mean(patients), std(patients)];
    else
        [~,p] = ttest2(controls, patients, 'Vartype', 'unequal');
        rows(i,:) = [mean(controls), std(controls), mean(patients), std(patients), p];
    end
end
T = [table(fields', 'VariableNames', {'Measure'}), array2table(rows, ...
    'VariableNames', {'MeanHC','SD_HC','MeanCUD','SD_CUD','P'})];
writetable(T, fullfile(outDir, 'Participants_continuous.csv'));

blocks = cell(2, 1);
names = ["Sex","Education"];
for i = 1:numel(names)
    name = names(i);
    if ~ismember(name, string(M.Properties.VariableNames))
        continue
    end
    levels = string(M.(name));
    if name == "Education" && all(ismissing(levels) | strlength(levels) == 0)
        continue
    end
    assert(all(~ismissing(levels) & strlength(levels) > 0), ...
        'Complete %s for all retained participants or omit Education.', name);
    [labels, ~, ix] = unique(levels);
    C = accumarray([M.Group + 1, ix], 1);
    p = exact_rows(C);
    blocks{i} = table(repmat(name, numel(labels), 1), labels, C(1,:)', C(2,:)', ...
        repmat(p, numel(labels), 1), 'VariableNames', {'Measure','Level','N_HC','N_CUD','ExactP'});
end
writetable(vertcat(blocks{~cellfun(@isempty, blocks)}), fullfile(outDir, 'Participants_categorical.csv'));
end

function p = exact_rows(C)
% Conditional two-sided probability ordering for a 2-by-K table.
totals = sum(C, 1);
k = sum(C(1, :));
logchoose = @(a, b) gammaln(a+1) - gammaln(b+1) - gammaln(a-b+1);
observed = sum(logchoose(totals, C(1,:)));
denom = logchoose(sum(totals), k);
p = visit(1, k, 0);
p = min(1, p);

    function probability = visit(j, left, current)
        if j == numel(totals)
            weight = current + logchoose(totals(j), left);
            probability = exp(weight - denom) * (weight <= observed + 1e-10);
            return
        end
        lo = max(0, left - sum(totals(j+1:end)));
        hi = min(totals(j), left);
        probability = 0;
        for x = lo:hi
            probability = probability + visit(j + 1, left - x, current + logchoose(totals(j), x));
        end
    end
end
