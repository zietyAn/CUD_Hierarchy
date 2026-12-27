function [M, excluded] = read_manifest(path, isTms)
%READ_MANIFEST Read scan metadata and apply the paper's enrollment rules.
opts = detectImportOptions(path, 'TextType', 'string');
if isTms
    needed = ["ID","Visit","Arm"];
    textColumns = [needed,"SeriesFile","FCFile"];
    numericColumns = strings(1, 0);
else
    needed = ["ID","Group","Age","Sex","MeanFD","CCQN"];
    textColumns = ["ID","Education","SeriesFile","FCFile"];
    numericColumns = needed(2:end);
    if ~ismember("MeanFD", string(opts.VariableNames)) && ismember("meanFD", string(opts.VariableNames))
        numericColumns(numericColumns == "MeanFD") = "meanFD";
    end
end
assert(all(ismember(needed(needed ~= "MeanFD"), string(opts.VariableNames))), ...
    'Missing required manifest columns in %s.', path);
cols = intersect(textColumns, string(opts.VariableNames), 'stable');
opts = setvartype(opts, cellstr(cols), 'string');
if ~isempty(numericColumns)
    assert(all(ismember(numericColumns, string(opts.VariableNames))), 'Missing MeanFD in %s.', path);
    opts = setvartype(opts, cellstr(numericColumns), 'double');
end
M = readtable(path, opts);
assert(height(M) > 0, 'No participants in %s.', path);
if ~isTms && ismember("meanFD", string(M.Properties.VariableNames)) ...
        && ~ismember("MeanFD", string(M.Properties.VariableNames))
    M = renamevars(M, 'meanFD', 'MeanFD');
end
M.ID = strip(M.ID);
assert(all(~ismissing(M.ID) & strlength(M.ID) > 0), 'Empty participant ID in %s.', path);
for name = ["FCFile","SeriesFile"]
    if ~ismember(name, string(M.Properties.VariableNames))
        M.(name) = strings(height(M), 1);
    end
    M.(name) = fillmissing(strip(M.(name)), 'constant', '');
end

if isTms
    M.Visit = upper(strip(M.Visit));
    M.Arm = lower(strip(M.Arm));
    selected = ismember(M.Arm, "active") & ismember(M.Visit, ["T0","T1"]);
    excluded = M(~selected, {'ID','Visit','Arm'});
    M = M(selected, :);
    assert(height(M) > 0, 'No active T0 or T1 scans in %s.', path);
    keys = M.ID + "|" + M.Visit;
    assert(numel(unique(keys)) == height(M), 'Duplicate ID/visit in %s.', path);
else
    assert(all(ismember(M.Group, [0 1])) && numel(unique(M.ID)) == height(M), ...
        'Group must be 0/1 and participant IDs must be unique.');
    fdOK = isfinite(M.MeanFD) & M.MeanFD >= 0 & round(M.MeanFD, 2) <= 0.20;
    ccqOK = M.Group == 0 | isfinite(M.CCQN);
    selected = fdOK & ccqOK;
    excluded = table(M.ID(~selected), M.Group(~selected), ~fdOK(~selected), ~ccqOK(~selected), ...
        'VariableNames', {'ID','Group','FDExclusion','MissingCUDCraving'});
    M = M(selected, :);
    assert(all(isfinite(M.Age) & M.Age > 0 & ismember(M.Sex, [0 1])), ...
        'Retained participants need valid Age and Sex (0 male, 1 female).');
end
end
