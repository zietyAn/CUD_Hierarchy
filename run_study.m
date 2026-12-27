function result = run_study(config, stage)
%RUN_STUDY Run one study stage or the stages selected in a batch config.
%   run_study('examples/staged_study.json', 'prepare')
%   run_study('examples/study.json') uses the batch layout.
%   run_study(configStruct) resolves relative paths from the working folder.
root = fileparts(mfilename('fullpath'));
if isstruct(config)
    cfg = config;
    base = pwd;
else
    configPath = sudmex.resolve_path(pwd, config);
    cfg = jsondecode(fileread(configPath));
    base = fileparts(configPath);
end

cfg = use_default(cfg, 'Stages', ["gradients","sfc"]);
cfg = use_default(cfg, 'SaveSubjectLevel', false);
cfg = use_default(cfg, 'RandomSeed', 0);
cfg = use_default(cfg, 'CravingPermutations', 5000);
cfg = use_default(cfg, 'ConnManifest', "");
cfg = use_default(cfg, 'ConnCache', "");
cfg = use_default(cfg, 'PreparedConnDir', "");
cfg = use_default(cfg, 'TmsManifest', "");
cfg = use_default(cfg, 'TmsCache', "");
cfg = use_default(cfg, 'TmsDegreeFile', "");
cfg = use_default(cfg, 'TmsTargetsFile', "");
cfg = use_default(cfg, 'BrainSpaceDir', fullfile(root, 'vendor', 'BrainSpace-0.1.20', 'matlab'));
cfg = use_default(cfg, 'ReferenceAxesFile', fullfile(root, 'study', 'HC_reference_axes.csv'));
cfg = use_default(cfg, 'OutputDir', 'results');
staged = nargin == 2;
analysisStages = ["gradients","sfc","tms","ahba"];
if staged
    stages = lower(strip(string(stage)));
    assert(isscalar(stages) && ismember(stages, ["prepare",analysisStages]), ...
        'Select one stage: prepare, gradients, sfc, tms or ahba.');
else
    stages = lower(string(cfg.Stages));
    assert(~isempty(stages) && all(ismember(stages, analysisStages), 'all'), ...
        'Stages must be gradients, sfc, tms or ahba.');
end
for field = ["ConnManifest","ConnCache","PreparedConnDir","TmsManifest","TmsCache", ...
        "TmsDegreeFile","TmsTargetsFile","BrainSpaceDir","ReferenceAxesFile","OutputDir"]
    cfg.(field) = sudmex.resolve_path(base, cfg.(field));
end
assert(strlength(cfg.OutputDir) > 0, 'Supply an output directory.');
atlas = readtable(fullfile(root, 'study', 'parcels.csv'), 'TextType', 'string');
assert(isequal(atlas.ROI, (1:1000)') && numel(unique(atlas.Network)) == 7, ...
    'The study requires all Schaefer 1000 parcels in 7-network order.');
seeds = readtable(fullfile(root, 'study', 'sensory_seeds.csv'), 'TextType', 'string');
assert(height(seeds) == 6 && all(atlas.Label(seeds.ROI) == seeds.Region), ...
    'Sensory ROI labels do not match the paper atlas.');

runConn = any(ismember(stages, ["gradients","sfc"]), 'all');
prepareConn = ismember("prepare", stages) || (runConn && ~staged);
runTms = ismember("tms", stages);
runAhba = ismember("ahba", stages);
if prepareConn
    assert(isfile(cfg.ConnManifest), 'Supply ConnManifest to prepare SUDMEX-CONN.');
    [M, exclusions] = sudmex.read_manifest(cfg.ConnManifest, false);
elseif runConn
    prepared = cfg.PreparedConnDir;
    if strlength(prepared) == 0
        prepared = fullfile(cfg.OutputDir, 'prepare');
    end
    M = load_prepared_conn(prepared);
end
if prepareConn || runConn
    assert(nnz(M.Group == 0) == 49 && nnz(M.Group == 1) == 54, ...
        'The paper used 49 HC and 54 CUD after motion and craving exclusions. Found %d HC and %d CUD.', ...
        nnz(M.Group == 0), nnz(M.Group == 1));
end
if runTms
    assert(isfile(cfg.TmsManifest), 'Supply TmsManifest for the paired analysis.');
    [tms, tmsExclusions] = sudmex.read_manifest(cfg.TmsManifest, true);
    pre = tms.ID(tms.Visit == "T0");
    post = tms.ID(tms.Visit == "T1");
    assert(numel(pre) == 20 && numel(post) == 20 && all(ismember(pre, post)), ...
        'The paper used 20 active participants with one baseline and one week-2 scan.');
end
ahbaMode = "verify";
if runAhba
    assert(isfield(cfg, 'AHBA'), 'Supply the AHBA settings for the ahba stage.');
    fields = ["supplementaryData4","supplementaryData5","expressionFile", ...
        "regionalGradientsFile","centroidFile","spinAssignmentFile","atlasNii"];
    for field = fields
        if isfield(cfg.AHBA, field)
            cfg.AHBA.(field) = sudmex.resolve_path(base, cfg.AHBA.(field));
        end
    end
    if isfield(cfg.AHBA, 'mode')
        ahbaMode = string(cfg.AHBA.mode);
    end
    if staged
        ahbaMode = lower(strip(ahbaMode));
        assert(isscalar(ahbaMode) && ismember(ahbaMode, ["verify","fit"]), ...
            'AHBA.mode must be verify or fit.');
        cfg.AHBA.mode = ahbaMode;
    end
end
if prepareConn || runConn || runTms
    assert(license('test', 'Statistics_Toolbox'), ...
        'The MATLAB Statistics and Machine Learning Toolbox is required.');
end

result.TargetIds = [513; 592; 97]; % Study targets for standalone TMS.
if runTms && ~ismember("sfc", stages) && strlength(cfg.TmsTargetsFile) > 0
    result.TargetIds = read_tms_targets(cfg.TmsTargetsFile, atlas);
end

out = cfg.OutputDir;
if staged
    stageFolder = stages;
    if runAhba
        stageFolder = "ahba_" + ahbaMode;
    end
    out = fullfile(out, stageFolder);
end
assert(~isfile(out) && ~isfolder(out), ...
    'Output already exists at %s. Choose a fresh output directory or move the existing folder.', out);
[created, message] = mkdir(out);
assert(created && isempty(message), 'Cannot create a new output folder at %s. %s', out, message);
result.OutputDir = out;
if prepareConn
    fprintf('Preparing SUDMEX-CONN (%d scans)\n', height(M));
    M = sudmex.prepare_connectivity(M, cfg.ConnManifest, cfg.ConnCache, ...
        fullfile(out, 'private', 'conn_fc'), false, height(atlas));
    writetable(exclusions, fullfile(out, 'private', 'conn_exclusions.csv'));
    sudmex.participant_summary(M, out);
    if staged
        result.PreparedConnFile = save_prepared_conn(M, out);
    end
end
if ismember("gradients", stages)
    folder = analysis_folder(out, 'gradients', staged);
    result.Gradients = sudmex.gradient_run(M, atlas, folder, cfg);
end
if ismember("sfc", stages)
    folder = analysis_folder(out, 'sfc', staged);
    result.SFC = sudmex.sfc_run(M, atlas, seeds, folder, cfg);
    result.TargetIds = result.SFC.targetIds;
end
if runTms
    folder = analysis_folder(out, 'tms', staged);
    if strlength(cfg.TmsDegreeFile) == 0
        fprintf('Preparing SUDMEX-TMS (%d scans)\n', height(tms));
        tms = sudmex.prepare_connectivity(tms, cfg.TmsManifest, cfg.TmsCache, ...
            fullfile(out, 'private', 'tms_fc'), true, height(atlas));
    else
        if ~isfolder(fullfile(out, 'private'))
            mkdir(fullfile(out, 'private'));
        end
    end
    writetable(tmsExclusions, fullfile(out, 'private', 'tms_exclusions.csv'));
    tmsOpts = cfg;
    tmsOpts.DegreeFile = cfg.TmsDegreeFile;
    result.TMS = sudmex.tms_run(tms, atlas, result.TargetIds, folder, tmsOpts);
end
if runAhba
    folder = analysis_folder(out, 'ahba', staged);
    if strcmpi(ahbaMode, 'fit') && ismember("gradients", stages) ...
            && ~isfield(cfg.AHBA, 'regionalGradientsFile')
        cfg.AHBA.regionalGradientsFile = result.Gradients.regionalFile;
    end
    result.AHBA = sudmex.transcriptomics(cfg.AHBA, folder);
end
if staged
    writelines("Stage completed.", fullfile(out, 'COMPLETE'));
end
fprintf('Results: %s\n', out);
end

function folder = analysis_folder(out, label, staged)
folder = out;
if ~staged
    folder = fullfile(out, label);
    mkdir(folder);
end
end

function file = save_prepared_conn(M, out)
% Keep FC paths relative so the entire prepare folder can be moved together.
for i = 1:height(M)
    [~, name, extension] = fileparts(M.FCFile(i));
    M.FCFile(i) = name + extension;
end
file = fullfile(out, 'private', 'Prepared_CONN.mat');
save(file, 'M');
end

function M = load_prepared_conn(folder)
file = fullfile(folder, 'private', 'Prepared_CONN.mat');
assert(isfile(fullfile(folder, 'COMPLETE')) && isfile(file), ...
    'Run the prepare stage first or point PreparedConnDir to a completed prepare folder. Expected %s.', file);
saved = load(file, 'M');
required = {'ID','Group','Age','Sex','MeanFD','CCQN','FCFile','StoredDegreePrecision'};
assert(isfield(saved, 'M') && istable(saved.M) ...
    && all(ismember(required, saved.M.Properties.VariableNames)), ...
    'Invalid prepared SUDMEX-CONN index: %s.', file);
M = saved.M;
M.FCFile = fullfile(folder, 'private', 'conn_fc', M.FCFile);
assert(all(isfile(M.FCFile)), ...
    'Prepared FC matrices are missing. Keep private/conn_fc with the prepared index in %s.', folder);
end

function ids = read_tms_targets(file, atlas)
assert(isfile(file), 'TmsTargetsFile does not exist: %s.', file);
T = readtable(file, 'TextType', 'string');
assert(height(T) == 3 && ismember('Parcel', T.Properties.VariableNames), ...
    'TmsTargetsFile must be an SFC Table2A.csv with three Parcel rows.');
[found, rows] = ismember(string(T.Parcel), atlas.Label);
assert(all(found) && numel(unique(rows)) == 3, ...
    'TmsTargetsFile must list three distinct study atlas labels.');
ids = atlas.ROI(rows);
end

function s = use_default(s, field, value)
if ~isfield(s, field)
    s.(field) = value;
end
end
