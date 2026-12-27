function report = tms_run(participants, atlas, targetIds, outDir, opts)
% Paired comparison of baseline and week-2 whole-cortex stepwise degree.
if nargin < 5
    opts = struct();
end
required = {'ID','Visit','Arm'};
fromDegree = isfield(opts,'DegreeFile') && ~isempty(opts.DegreeFile) && ...
    strlength(string(opts.DegreeFile))>0;
if ~fromDegree, required{end+1}='FCFile'; end
assert(all(ismember(required,participants.Properties.VariableNames)), ...
    'The TMS manifest is missing required columns.');
participants = participants(lower(strtrim(string(participants.Arm)))=="active",:);
visit = upper(strtrim(string(participants.Visit)));
assert(~isempty(visit) && all(ismember(visit,["T0" "T1"])), ...
    'The active-arm manifest must contain only baseline T0 and week-2 T1.');
baseline = participants(visit=="T0",:);
week2 = participants(visit=="T1",:);
ids = string(baseline.ID);
postIds = string(week2.ID);
assert(~any(ismissing(ids)) && ~any(ismissing(postIds)) && all(strlength(ids)>0) && ...
    all(strlength(postIds)>0),'Every scan needs a participant ID.');
assert(numel(unique(ids))==height(baseline) && numel(unique(postIds))==height(week2), ...
    'A participant has duplicate scans for the same visit.');
[found,order] = ismember(ids,postIds);
assert(all(found) && height(baseline)==height(week2) && height(baseline)>=2, ...
    'The active arm needs one baseline and one week-2 scan per participant.');
N = numel(ids);
if N~=20
    warning('sudmex:tms:CohortSize','The paper used 20 active-arm pairs. This run has %d.',N);
end
week2 = week2(order,:);
targetIds = double(targetIds(:));
assert(numel(targetIds)==3 && numel(unique(targetIds))==3 && ...
    all(ismember(targetIds,atlas.ROI)), 'Expected the three sensory-SFC target parcel IDs.');

if fromDegree
    [pre,post] = recorded_degree(opts.DegreeFile,ids,targetIds,height(atlas));
else
    pre = zeros(N,3,5);
    post = pre;
    for i = 1:N
        [~,a] = sudmex.sfc_subject(sudmex.load_connectivity(baseline.FCFile(i),height(atlas)),[],[]);
        [~,b] = sudmex.sfc_subject(sudmex.load_connectivity(week2.FCFile(i),height(atlas)),[],[]);
        pre(i,:,:) = reshape(a(targetIds,:),1,3,5);
        post(i,:,:) = reshape(b(targetIds,:),1,3,5);
    end
end

% Rows are parcels, then steps, as in Supplementary Table 8.
pre = reshape(permute(pre,[1 3 2]),N,[]);
post = reshape(permute(post,[1 3 2]),N,[]);
change = post-pre;
mu = mean(change,1).';
se = std(change,0,1).'/sqrt(N);
t = mu./se;
p = 2*tcdf(-abs(t),N-1);
ci = tinv(.975,N-1)*se;
roi = repelem(targetIds,5);
if isfield(opts,'SaveSubjectLevel') && opts.SaveSubjectLevel
    if ~isfolder(outDir), mkdir(outDir); end
    save(fullfile(outDir,'paired_stepwise_degree.mat'),'ids','pre','post','roi','-v7.3');
end
report = table(roi,erase(string(atlas.Label(roi)),"7Networks_"),repmat((1:5)',3,1), ...
    repmat(N,15,1),mean(pre,1).',std(pre,0,1).',mean(post,1).',std(post,0,1).', ...
    mu,mu-ci,mu+ci,t,p,repmat(N-1,15,1),sudmex.bh(p), ...
    'VariableNames',{'ROI','Parcel','Step','N','BaselineMean','BaselineSD','Week2Mean', ...
    'Week2SD','Change','CILow','CIHigh','PairedT','P','DF','BHq'});
if ~isfolder(outDir), mkdir(outDir); end
writetable(report,fullfile(outDir,'Table S8.csv'));
end

function [baseline,week2] = recorded_degree(file,ids,parcels,R)
% Prior GUI export: one row per visit in roi_dc, indexed by BIDS scan ID.
C = load(file,'ids','roi_dc');
assert(isfield(C,'ids') && isfield(C,'roi_dc'),'Degree export needs ids and roi_dc.');
scanIds = string(C.ids(:));
assert(isequal(size(C.roi_dc),[numel(scanIds) R 5]) && ...
    isreal(C.roi_dc) && all(isfinite(C.roi_dc(:))) && ...
    ~any(ismissing(scanIds)) && numel(unique(scanIds))==numel(scanIds), ...
    'Invalid scan IDs or roi_dc dimensions in the degree export.');
bids = ~startsWith(ids,"sub-");
ids(bids) = "sub-" + ids(bids);
assert(numel(unique(ids))==numel(ids),'Duplicate BIDS participant IDs after normalization.');
[preFound,pre] = ismember("ses-t0_"+ids,scanIds);
[postFound,post] = ismember("ses-t1_"+ids,scanIds);
assert(all(preFound) && all(postFound), ...
    'Some active-arm visit IDs are missing from the roi_dc export.');
baseline = double(C.roi_dc(pre,parcels,:));
week2 = double(C.roi_dc(post,parcels,:));
end
