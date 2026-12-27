function result = transcriptomics(options, outputDir)
%TRANSCRIPTOMICS Audit the manuscript archive or refit spatial AHBA models.
%   sudmex.transcriptomics(OPTIONS, OUTPUTDIR)
%   OPTIONS.mode is 'verify' (default) or 'fit'. For 'verify', specify
%   supplementaryData4 and supplementaryData5 as ZIPs or extracted folders.
%   For 'fit', specify expressionFile and either regionalGradientsFile or
%   supplementaryData4. See ahba_fit for expression and spatial input formats.

arguments
    options (1,1) struct
    outputDir (1,1) string
end

mode = "verify";
if isfield(options, 'mode')
    mode = string(options.mode);
end
mustBeMember(mode, ["verify", "fit"]);
if ~isfolder(outputDir)
    mkdir(outputDir);
end

switch mode
    case "verify"
        [data4, cleanup4] = openSupplement(options, 'supplementaryData4', ...
            'G1_components.csv'); %#ok<NASGU>
        [data5, cleanup5] = openSupplement(options, 'supplementaryData5', ...
            'BR3.csv'); %#ok<NASGU>
        result = verifyArchive(data4, data5, outputDir);
    case "fit"
        data4 = "";
        if isfield(options, 'supplementaryData4') && ...
                strlength(string(options.supplementaryData4)) > 0
            [data4, cleanup4] = openSupplement(options, 'supplementaryData4', ...
                'G1_components.csv'); %#ok<NASGU>
        end
        result = sudmex.ahba_fit(options, data4, outputDir);
end
result.mode = mode;
result.outputDir = outputDir;
end

function [dataDir, cleanup] = openSupplement(options, fieldName, indexFile)
assert(isfield(options, fieldName), 'sudmex:AHBAArchiveRequired', ...
    'Set options.%s to the corresponding Supplementary Data ZIP or folder.', fieldName);
source = string(options.(fieldName));
assert(isscalar(source) && ~ismissing(source) && strlength(source) > 0, ...
    'sudmex:AHBAArchiveRequired', 'Set options.%s to a ZIP or folder.', fieldName);
cleanup = [];
if isfolder(source)
    dataDir = source;
elseif isfile(source) && endsWith(source, '.zip', 'IgnoreCase', true)
    scratch = tempname;
    mkdir(scratch);
    cleanup = onCleanup(@() rmdir(scratch, 's'));
    unzip(source, scratch);
    dataDir = string(scratch);
else
    error('sudmex:AHBAArchiveMissing', 'Supplementary data not found: %s', source);
end
if ~isfile(fullfile(dataDir, indexFile))
    files = dir(fullfile(dataDir, '**', indexFile));
    assert(isscalar(files), 'sudmex:AHBAArchiveLayout', ...
        'Expected one %s in %s.', indexFile, source);
    dataDir = string(files.folder);
end
end

function result = verifyArchive(data4, data5, outputDir)
selected = [3, 0, 2];
components = cell(3, 1);
geneSetTables = cell(3, 1);
spinAuditTables = cell(3, 1);
for gradient = 1:3
    name = "G" + gradient;
    C = readtable(fullfile(data4, name + "_components.csv"));
    assert(isequal(C.Component, (1:5)'), 'sudmex:AHBAArchiveOrder', ...
        'Expected five components in %s.', name);
    mustMatch(cumsum(C.YVarianceIncrementalPct), C.YVarianceCumulativePct, ...
        name + " cumulative variance");
    q = sudmex.bh(C.PSpatial_Incremental);
    mustMatch(q, C.QBH_Incremental, name + " incremental BH q");
    mustMatch(sudmex.bh(C.PSpatial_Cumulative), C.QBH_Cumulative, ...
        name + " cumulative BH q");
    assert(isequal(find(q < 0.05), nonzeros(selected(gradient))), ...
        'sudmex:AHBAArchiveSelection', 'Unexpected manuscript selections for %s.', name);
    C.Gradient = repmat(name, height(C), 1);
    C.QBH_Incremental = q;
    C.PSpatialRecomputed = nan(height(C), 1);
    C.ArchivedSpinExceedances = nan(height(C), 1);
    data = readtable(fullfile(data4, 'Quality checks', name + "_Imaging_aligned.csv"));
    assert(isequal(data.ROI_ID, (1:500)') && all(isfinite(data.Y_observed)), ...
        'sudmex:AHBAArchiveOrder', 'Unexpected left-hemisphere t-map rows in %s.', name);
    component = selected(gradient);
    if component > 0
        label = name + "_PLS" + component;
        N = readtable(fullfile(data4, name + "_spins.csv"));
        assert(height(N) == 5000 && all(isfinite(N.IncrementalPercent)), ...
            'sudmex:AHBAArchiveSpins', 'Expected 5,000 finite archived spin increments for %s.', name);
        hits = sum(N.IncrementalPercent >= C.YVarianceIncrementalPct(component));
        p = (1 + hits) / (height(N) + 1);
        mustMatch(p, C.PSpatial_Incremental(component), label + " spatial p");
        C.PSpatialRecomputed(component) = p;
        C.ArchivedSpinExceedances(component) = hits;
        S = readtable(fullfile(data4, name + "_scores.csv"));
        assert(isequal(S.ROI_ID, data.ROI_ID), 'sudmex:AHBAArchiveOrder', ...
            'Score rows differ from t-map rows in %s.', name);
        mustMatch(S.ROIfeature, data.Y_observed, label + " score map alignment");
        assert(isfinite(norm(S.PLSScore)) && norm(S.PLSScore) > 0, ...
            'sudmex:AHBAArchiveScores', 'Invalid archived PLS scores in %s.', name);
        rho = corrcoef(S.PLSScore, data.Y_observed);
        mustMatch(rho(1,2), C.ScoreY_Pearson_Descriptive(component), label + " r");
        W = readTextColumns(fullfile(data4, label + "_weights.csv"), "Gene");
        assert(height(W) == 15631 && all(W.BootstrapSD > 0), ...
            'sudmex:AHBAArchiveWeights', 'Unexpected gene weights or bootstrap SD in %s.', name);
        ratio = W.PLSWeight ./ W.BootstrapSD;
        normalP = erfc(abs(ratio) / sqrt(2));
        qGene = sudmex.bh(normalP);
        mustMatch(ratio, W.BootstrapRatio, label + " bootstrap ratios");
        mustMatch(normalP, W.BootstrapNormalP, label + " gene p");
        mustMatch(qGene, W.BootstrapNormalBH, label + " gene BH q");
        W.BootstrapRatio = ratio;
        W.BootstrapNormalP = normalP;
        W.BootstrapNormalBH = qGene;
        geneSetTables{gradient} = verifyGeneSets(W, label, data5, outputDir);
        writetable(W, fullfile(outputDir, label + "_weights.csv"));
        writetable(S, fullfile(outputDir, label + "_scores.csv"));
        spinAuditTables{gradient} = table(name, component, height(N), hits, p, ...
            'VariableNames', {'Gradient','Component','RotationCount','Exceedances','PSpatial'});
    end
    components{gradient} = C;
end
components = vertcat(components{:});
counts = vertcat(geneSetTables{selected > 0});
spinAudit = vertcat(spinAuditTables{selected > 0});
terms = readTextColumns(fullfile(data5, 'BR3.csv'), ["Group", "ID", "Term"]);
terms = terms(terms.Order >= 1 & terms.Order <= 12, :);
terms = sortrows(terms, {'Group','Order'});
assert(height(terms) == 48 && all(terms.BackgroundN == 30653), ...
    'sudmex:AHBAArchiveEnrichment', 'Unexpected number of plotted terms or Metascape background.');
panelMap = readTextColumns(fullfile(data5, 'Cell_and_development_panel_map.csv'), ...
    ["Panel", "GradientSign", "Type", "OriginalSHA256"]);
writetable(components, fullfile(outputDir, 'PLS_components.csv'));
writetable(spinAudit, fullfile(outputDir, 'PLS_selected_spin_audit.csv'));
writetable(counts, fullfile(outputDir, 'PLS_gene_sets_audit.csv'));
writetable(terms, fullfile(outputDir, 'Metascape_archived_plotted_terms.csv'));
writetable(panelMap, fullfile(outputDir, 'Cell_and_development_archived_panel_index.csv'));
writeSourceNotes(outputDir);
result = struct('components', components, 'selectedSpinAudit', spinAudit, ...
    'geneSets', counts, 'archivedMetascapeTerms', terms);
end

function panelRows = verifyGeneSets(W, label, data5, outputDir)
sets = readTextColumns(fullfile(data5, 'Gene sets and panels.csv'), "GeneSet");
mapping = readTextColumns(fullfile(data5, 'Gene mapping.csv'), ...
    ["GeneSet", "Gene", "MetascapeGeneID"]);
setNames = label + ["_positive"; "_negative"];
panelRows = sets(ismember(sets.GeneSet, setNames), :);
assert(height(panelRows) == 2, 'sudmex:AHBAArchiveEnrichment', ...
    'Expected positive and negative enrichment gene lists for %s.', label);
keep = abs(W.BootstrapRatio) > 3 & W.BootstrapNormalBH < 0.05;
for idx = 1:height(panelRows)
    set = panelRows.GeneSet(idx);
    direction = 1 - 2 * endsWith(set, '_negative');
    names = W.Gene(keep & direction * W.PLSWeight > 0);
    archived = strip(readlines(fullfile(data5, 'BR3_gene_lists', set + ".txt")));
    archived = archived(strlength(archived) > 0);
    M = sortrows(mapping(mapping.GeneSet == set, :), 'InputRank');
    ids = M.MetascapeGeneID;
    ids = ids(~ismissing(ids) & strlength(ids) > 0);
    assert(isequal(sort(names), sort(archived)) && isequal(M.Gene, archived) && ...
        numel(names) == panelRows.InputEntries(idx) && ...
        numel(unique(ids)) == panelRows.UniqueMappedIDs(idx) && ...
        panelRows.BackgroundN(idx) == 30653, ...
        'sudmex:AHBAArchiveGeneSet', 'Archived lists or mappings disagree for %s.', set);
    writelines(archived, fullfile(outputDir, set + ".txt"));
end
end

function T = readTextColumns(path, names)
opts = detectImportOptions(path, 'VariableNamingRule', 'preserve');
opts = setvartype(opts, names, 'string');
T = readtable(path, opts);
end

function mustMatch(value, expected, description)
assert(isequal(size(value), size(expected)) && ...
    all(abs(value - expected) <= 1e-9 * max(1, abs(expected)), 'all'), ...
    'sudmex:AHBAArchiveMismatch', 'Archive audit mismatch: %s.', description);
end

function writeSourceNotes(outputDir)
notes = [
    "Mode: audit of archived numerical results, not a refit of AHBA PLS models."
    "Supplementary Data 4 contains 500 left-hemisphere t statistics per gradient, component results, and selected-component null increments, scores and weights."
    "Spatial P values were recalculated from 5,000 null increments for G1 PLS3 and G3 PLS2. Unselected-component P values are taken from the archive."
    "Benjamini-Hochberg q values were recalculated across five increments per gradient. The cumulative columns are diagnostic."
    "AHBA expression matrices, input spin indices and bootstrap draws are not included in these supplements."
    "The GO and KEGG table contains the 12 plotted terms per gene set exported from Metascape. No online enrichment was run."
    "Cell-type, young-adult and developmental reference outputs are indexed by panel. Exact enrichment P values are not available in the supplements."
    ];
writelines(notes, fullfile(outputDir, 'Transcriptomics_sources.txt'));
end
