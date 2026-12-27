function summary = sfc_run(participants, atlas, seeds, outDir, opts)
% Cross-sectional sensory, whole-cortex and craving-seed SFC analyses.
if nargin<5, opts=struct(); end
if ~isfield(opts,'CravingPermutations'), opts.CravingPermutations=5000; end
if ~isfield(opts,'RandomSeed'), opts.RandomSeed=0; end
validateattributes(opts.CravingPermutations,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(opts.RandomSeed,{'numeric'},{'scalar','integer','nonnegative'});
if ~isfolder(outDir), mkdir(outDir); end
N = height(participants);
R = height(atlas);
assert(isequal(double(atlas.ROI(:)),(1:R)'), 'Atlas must follow FC row order.');
group = double(participants.Group);
cud = group==1;
assert(all(ismember(group,[0 1])) && nnz(cud)>=2 && nnz(~cud)>=2, ...
    'Group must be coded 0 for HC and 1 for CUD.');
covariates = double(participants{:,{'Age','Sex','MeanFD'}});
assert(all(isfinite(covariates(:))) && all(isfinite(participants.CCQN(cud))), ...
    'Complete covariates and CUD craving scores are required.');
X = [ones(N,1) group covariates];
alpha = .05;

seedNames = ["L_Visual";"L_Auditory";"L_Somatosensory"; ...
    "R_Visual";"R_Auditory";"R_Somatosensory"];
[found,order] = ismember(seedNames,string(seeds.Name));
assert(height(seeds)==6 && all(found),'The six canonical seed rows are required.');
seeds = seeds(order,:);
seedIds = double(seeds.ROI);
assert(numel(unique(seedIds))==6 && all(ismember(seedIds,atlas.ROI)), ...
    'Sensory seed parcels must be six distinct valid atlas IDs.');
writetable(seeds,fullfile(outDir,'Canonical seeds.csv'));

% CCQ-N selection uses weighted degree before graph thresholding.
weighted = zeros(nnz(cud),R);
rawDegreeFound = true(nnz(cud),1);
caseRows = find(cud);
for j = 1:numel(caseRows)
    [~,weighted(j,:),rawDegreeFound(j)] = sudmex.load_connectivity(participants.FCFile(caseRows(j)),R);
end
if any(~rawDegreeFound) && ~ismember('StoredDegreePrecision',participants.Properties.VariableNames)
    warning('sudmex:sfc:RoundedDegree', ...
        'DC0 was absent for %d CUD scans. Craving screening uses the stored Fisher-z values.', ...
        nnz(~rawDegreeFound));
end
[screening,selected] = screen_seeds(weighted, participants.CCQN(cud), covariates(cud,:), atlas);
writetable(screening,fullfile(outDir,'CCQN seed screening.csv'));
if isempty(selected)
    warning('sudmex:sfc:NoCravingSeeds','No parcel passed the uncorrected CCQ-N screen.');
end

six = zeros(N,R,10,8);
whole = zeros(N,R,5,'single');
restricted = whole;
for i = 1:N
    Z = sudmex.load_connectivity(participants.FCFile(i),R);
    [six(i,:,:,:),whole(i,:,:),restricted(i,:,:)] = subject_values(Z,seedIds,selected,R);
end
if isfield(opts,'SaveSubjectLevel') && opts.SaveSubjectLevel
    ids = string(participants.ID);
    save(fullfile(outDir,'subject_stepwise_degree.mat'),'ids','seedIds','selected', ...
        'six','whole','restricted','-v7.3');
end

adjusted = model_array(six(:,:,:,1:6),X);
senseRows = sensory_table(adjusted,atlas,seedNames);
writetable(senseRows,fullfile(outDir,'Six seed adjusted contrasts.csv'));
writetable(senseRows(senseRows.JointBHq<alpha,:),fullfile(outDir,'Figure3_joint_BH_hits.csv'));

[targetIds,jointCounts,firstAny,firstAll] = targets(adjusted,atlas,outDir,alpha);
wholeModel = model_array(whole,X);
wholeRows = regional_table(wholeModel,atlas,alpha);
wholeRows.q_all_steps = wholeModel.joint(:);
writetable(wholeRows,fullfile(outDir,'SFC.csv'));

restrictedModel = [];
restrictedRows = wholeRows([],:);
restrictedRows.q_all_steps = [];
if ~isempty(selected)
    restrictedModel = model_array(restricted,X);
    restrictedRows = regional_table(restrictedModel,atlas,alpha);
    writetable(restrictedRows,fullfile(outDir,'Figure4b_CCQN_adjusted.csv'));
end
write_regional_summaries(wholeModel,restrictedModel,wholeRows,restrictedRows, ...
    adjusted,atlas,targetIds,seedNames,outDir,alpha);

sensoryWelch = welch_stats(six,cud);
write_welch(sensoryWelch,welch_stats(whole,cud),restricted,cud,atlas, ...
    isempty(selected),seedNames,adjusted,jointCounts,targetIds,outDir,alpha);
network = sudmex.sfc_networks(participants,atlas,whole,restricted,~isempty(selected),outDir,opts);

summary = struct('targetIds',targetIds,'cravingSeedIds',selected,'firstAnyStep',firstAny, ...
    'firstAllSeedStep',firstAll,'sensoryJointHits',nnz(adjusted.joint<alpha), ...
    'wholeJointHits',nnz(wholeModel.joint<alpha),'network',network);
end

function [S,W,C] = subject_values(Z,seedIds,selected,R)
[s,w,c] = sudmex.sfc_subject(Z,seedIds,selected);
S = reshape(s,1,R,10,8);
W = reshape(w,1,R,5);
C = reshape(c,1,R,5);
end

function [T, selected] = screen_seeds(degree, score, covariates, atlas)
n = numel(score);
base = [ones(n,1) covariates];
assert(rank(base)==size(base,2) && n>size(base,2)+1,'CCQ-N screen lacks residual degrees of freedom.');
a = score-base*(base\score);
b = degree-base*(base\degree);
assert(norm(a)>0,'CCQ-N has no variation after adjustment.');
r = (a.'*b)./(norm(a)*sqrt(sum(b.^2,1)));
finite = isfinite(r);
r(finite) = min(max(r(finite),-1),1);
df = n-size(base,2)-1;
t = r.*sqrt(df./(1-r.^2));
p = 2*tcdf(-abs(t),df);
selected = find(p<.05);
R = height(atlas);
T = table(atlas.ROI,string(atlas.Label),r.',p.',sudmex.bh(p.'),p.'<.05,repmat(n,R,1), ...
    repmat("p",R,1),repmat(.05,R,1),repmat("Age,Sex,meanFD",R,1), ...
    string(atlas.Network),hemisphere(atlas.Label),repmat("Cortex",R,1), ...
    'VariableNames',{'ROI','ROI_Name','r','p','q','Selected','N','Rule','Cutoff', ...
    'Covariates','Network','Hemisphere','Tissue'});
end

function S = model_array(Y,X)
dims = [size(Y,2) size(Y,3) size(Y,4)];
c = zeros(size(X,2),1);
c(2)=1;
M = sudmex.ols(reshape(double(Y),size(Y,1),[]),X,c);
fields = {'beta','se','t','p','lower','upper'};
for j = 1:numel(fields)
    name = fields{j};
    S.(name) = reshape(M.(name),dims);
end
S.df = M.df;
S.within = nan(dims);
for step = 1:dims(2)
    for seed = 1:dims(3)
        S.within(:,step,seed) = sudmex.bh(S.p(:,step,seed));
    end
end
S.joint = sudmex.bh(S.p);
end

function T = sensory_table(M,atlas,seeds)
[roi,step,seed] = ndgrid(1:height(atlas),1:size(M.p,2),1:numel(seeds));
roi = roi(:);
T = table(seeds(seed(:)),step(:),roi,string(atlas.Label(roi)), ...
    M.beta(:),M.se(:),M.t(:),M.p(:),M.within(:),M.joint(:), ...
    'VariableNames',{'Seed','Step','ROI','Parcel','Beta','SE','t','RawP','BHq','JointBHq'});
end

function T = regional_table(M,atlas,alpha)
[roi,step] = ndgrid(1:height(atlas),1:size(M.p,2));
roi = roi(:);
label = string(atlas.Label(roi));
T = table(step(:),roi,label,M.beta(:),M.se(:),M.t(:),M.p(:),M.within(:), ...
    string(atlas.Network(roi)),hemisphere(label),repmat("Cortex",numel(roi),1), ...
    M.p(:)<alpha,M.within(:)<alpha,'VariableNames',{'Step','ROI','ROI_Name', ...
    'Adjusted_beta_B_minus_A','SE','t','p','q','Network','Hemisphere','Tissue', ...
    'Significant_Uncorrected','Significant_FDR'});
end

function code = hemisphere(label)
label = string(label);
code = repmat("",numel(label),1);
code(contains(label,"_LH_")) = "L";
code(contains(label,"_RH_")) = "R";
end

function [ids,negativeByStep,firstAny,firstAll] = targets(M,atlas,outDir,alpha)
hit = M.joint<alpha;
negative = hit & M.t<0;
negativeByStep = sum(negative,3);
[r,step] = ndgrid(1:height(atlas),1:size(hit,2));
writetable(table(step(:),r(:),negativeByStep(:), ...
    'VariableNames',{'Step','ROI','SignificantSeeds'}),fullfile(outDir,'Figure3_seed_counts.csv'));

number = sum(hit,[2 3]);
negativeCount = sum(negative,[2 3]);
positiveCount = sum(hit & M.t>0,[2 3]);
distinctSeeds = reshape(sum(any(hit,2),3),[],1);
[~,order] = sortrows([-number atlas.ROI],[1 2]);
at = order(number(order)>0);
recurrence = table(string(atlas.Label(at)),number(at),distinctSeeds(at),positiveCount(at), ...
    negativeCount(at),'VariableNames',{'Parcel','Tests','Seeds','Positive','Negative'});
writetable(recurrence,fullfile(outDir,'Six seed recurrence.csv'));
[~,order] = sortrows([-negativeCount atlas.ROI],[1 2]);
order = order(negativeCount(order)>0);
ids = order(1:min(3,numel(order)));
firstAny = nan(numel(ids),1);
firstAll = firstAny;
for i = 1:numel(ids)
    firstAny(i) = first_match(negativeByStep(ids(i),:)>0);
    firstAll(i) = first_match(negativeByStep(ids(i),:)==size(hit,3));
end
parcel = string(atlas.Label(ids));
T = table(parcel,negativeCount(ids),100*negativeCount(ids)/(size(hit,2)*size(hit,3)), ...
    negativeByStep(ids,3),firstAll,'VariableNames',{'Parcel','SignificantOf60', ...
    'Percent','SeedsAtStep3','FirstStepAllSix'});
writetable(T,fullfile(outDir,'Table2A.csv'));
writetable(table(parcel,firstAny,firstAll,'VariableNames', ...
    {'Parcel','FirstStepAnySeed','FirstStepAllSeeds'}),fullfile(outDir,'Table2A_first_steps.csv'));
end

function x = first_match(mask)
idx = find(mask,1);
x = NaN;
if ~isempty(idx), x=idx; end
end

function write_regional_summaries(whole,restricted,wholeRows,restrictedRows,sensory, ...
    atlas,ids,seedNames,outDir,alpha)
models = {whole,restricted};
panels = ["a";"b"];
lines = cell(0,8);
for j = 1:2
    M = models{j};
    if isempty(M), continue; end
    for k = 1:numel(ids)
        i = ids(k);
        hits = find(M.within(i,:)<alpha & M.t(i,:)<0);
        if isempty(hits), hits=NaN; end
        lines(end+1,:) = {panels(j),string(atlas.Label(i)),hits(1),hits(end), ...
            M.beta(i,5),M.lower(i,5),M.upper(i,5),M.within(i,5)}; %#ok<AGROW>
    end
end
writetable(cell2table(lines,'VariableNames',{'Panel','Parcel','FirstSignificantStep', ...
    'LastSignificantStep','Beta5','Lower95','Upper95','BHq5'}),fullfile(outDir,'Table2B.csv'));

hitRows = cell(2,1);
allRows = {wholeRows,restrictedRows};
keep = {'Step','ROI','ROI_Name','Adjusted_beta_B_minus_A','SE','t','p','q'};
for j = 1:2
    T = allRows{j};
    T = T(T.q<alpha,keep);
    T = addvars(T,repmat(panels(j),height(T),1),'Before',1,'NewVariableNames','Panel');
    T.Displayed = ismember(T.Step,[1 3 5]);
    hitRows{j} = T;
end
writetable(vertcat(hitRows{:}),fullfile(outDir,'Figure4_hits.csv'));

compareNames = ["CCQ-N";seedNames];
lines = cell(0,8);
for step = 1:5
    a = whole.t(:,step);
    aHits = whole.within(:,step)<alpha;
    for s = 1:numel(compareNames)
        if s==1
            if isempty(restricted), continue; end
            b = restricted.t(:,step);
            bHits = restricted.within(:,step)<alpha;
        else
            b = sensory.t(:,step,s-1);
            bHits = sensory.within(:,step,s-1)<alpha;
        end
        agreement = aHits & bHits & sign(a)==sign(b);
        nUnion = nnz(aHits|bHits);
        ratio = NaN;
        if nUnion>0, ratio=nnz(agreement)/nUnion; end
        r = corr(a,b,'Type','Spearman','Rows','complete');
        lines(end+1,:) = {compareNames(s),step,r,nnz(aHits),nnz(bHits), ...
            nnz(aHits&bHits),nnz(agreement),ratio}; %#ok<AGROW>
    end
end
writetable(cell2table(lines,'VariableNames',{'Definition','Step','SpatialSpearman', ...
    'WholeBrainHits','OtherHits','Shared','SharedSameSign','SignedOverlapOverUnion'}), ...
    fullfile(outDir,'Spatial correspondence.csv'));
end

function W = welch_stats(Y,cud)
dims = [size(Y,2) size(Y,3) size(Y,4)];
nA = nnz(~cud);
nB = nnz(cud);
a = reshape(double(Y(~cud,:,:,:)),nA,[]);
b = reshape(double(Y(cud,:,:,:)),nB,[]);
sa = var(a,0,1)/nA;
sb = var(b,0,1)/nB;
se = sqrt(sa+sb);
df = (sa+sb).^2./(sa.^2/(nA-1)+sb.^2/(nB-1));
meanA = mean(a,1);
meanB = mean(b,1);
delta = meanB-meanA;
t = delta./se;
p = 2*tcdf(-abs(t),df);
margin = tinv(.975,df).*se;
W = struct('nA',nA,'nB',nB,'meanA',reshape(meanA,dims),'meanB',reshape(meanB,dims), ...
    'delta',reshape(delta,dims),'lower',reshape(delta-margin,dims), ...
    'upper',reshape(delta+margin,dims),'t',reshape(t,dims),'df',reshape(df,dims), ...
    'p',reshape(p,dims));
W.within = nan(dims);
for j = 1:dims(2)
    for k = 1:dims(3)
        W.within(:,j,k) = sudmex.bh(W.p(:,j,k));
    end
end
W.joint = sudmex.bh(W.p);
end

function write_welch(W,whole,restricted,cud,noRestricted,seedNames,M,counts,ids,outDir,alpha)
seedLabels = [seedNames;"L_Combined";"R_Combined"];
n = size(W.p,1);
[roi,step,seed] = ndgrid(1:n,1:size(W.p,2),1:numel(seedLabels));
nRows = numel(roi);
status = repmat("valid",nRows,1);
status(~isfinite(W.p(:))) = "undefined";
T = table(seedLabels(seed(:)),step(:),roi(:),zeros(nRows,1),ones(nRows,1), ...
    repmat(W.nA,nRows,1),repmat(W.nB,nRows,1),W.meanA(:),W.meanB(:),W.delta(:), ...
    W.lower(:),W.upper(:),W.t(:),W.df(:),W.p(:),W.within(:),status,W.joint(:), ...
    W.within(:)<alpha,W.joint(:)<alpha, ...
    'VariableNames',{'Seed','Step','ROI','GroupA','GroupB','N_A','N_B','MeanZ_A','MeanZ_B', ...
    'DeltaZ_B_minus_A','CI95_Lower','CI95_Upper','t','DF','p','q_SeedStep','Status', ...
    'q_Global','Significant_SeedStep','Significant_Global'});
writetable(T,fullfile(outDir,'Welch_original.csv'));
labels = string(atlas.Label);
labels = repmat(labels,size(whole.p,2),1);
writetable(welch_regional(whole,labels),fullfile(outDir,'Whole_cortex_Welch.csv'));
if ~noRestricted
    writetable(welch_regional(welch_stats(restricted,cud),labels),fullfile(outDir,'CCQN_Welch.csv'));
end
steps = (1:size(W.p,2))';
stats = @(a) reshape(sum(a,[1 3]),[],1);
T = table(steps,stats(W.within(:,:,1:6)<alpha),stats(W.joint(:,:,1:6)<alpha), ...
    stats(M.within<alpha),stats(M.joint<alpha), ...
    'VariableNames',{'Step','Welch_SeedStep','Welch_Global','Adjusted_SeedStep','Adjusted_Joint'});
for j = 1:numel(ids)
    T.(char(labels(ids(j)))) = counts(ids(j),:)';
end
writetable(T,fullfile(outDir,'Six_seed_counts.csv'));
end

function T = welch_regional(M,labels)
[roi,step] = ndgrid(1:size(M.p,1),1:size(M.p,2));
n = numel(roi);
T = table(repmat("ROI",n,1),roi(:),labels,step(:),repmat(M.nA,n,1),repmat(M.nB,n,1), ...
    M.meanA(:),M.meanB(:),M.t(:),M.df(:),M.p(:),M.within(:), ...
    repmat("Unadjusted Welch",n,1),roi(:),'VariableNames',{'Family','Index','Feature', ...
    'Step','N_A','N_B','MeanA','MeanB','t','DF','p','q','Test','ROI'});
end
