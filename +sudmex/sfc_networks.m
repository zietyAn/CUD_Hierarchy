function summary = sfc_networks(meta, atlas, whole, restricted, useCraving, outDir, opts)
% Network averages, Group-by-Step tests and exploratory CCQ-N associations.
network = string(atlas.Network);
names = unique(network,'stable');
N = height(meta);
K = size(whole,3);
Q = numel(names);
cud = meta.Group==1;
A = zeros(N,Q,K);
C = A;
for j = 1:Q
    parcels = network==names(j);
    A(:,j,:) = mean(double(whole(:,parcels,:)),2);
    if useCraving
        C(:,j,:) = mean(double(restricted(:,parcels,:)),2);
    end
end

[interaction,stepStats,curves] = network_models(A,meta,names,"All parcels");
summary = interaction;
if useCraving
    [ci,cs] = network_models(C,meta,names,"CCQ-N");
    interaction = [interaction;ci];
    stepStats = [stepStats;cs];
    results = behavior_models(C(cud,:,:),meta(cud,:),names,opts);
    writetable(results,fullfile(outDir,'Clinical associations.csv'));
end
writetable(interaction,fullfile(outDir,'Network interactions.csv'));
writetable(stepStats,fullfile(outDir,'Network step contrasts.csv'));
writetable(curves,fullfile(outDir,'Supplementary_Figure5_network_curves.csv'));

if any(names=="Default")
    dm = stepStats(stepStats.Definition=="All parcels" & stepStats.Network=="Default",:);
    observed = curves(curves.Network=="Default",:);
    T = table(dm.Step,observed.Mean(observed.Group==0),observed.Mean(observed.Group==1), ...
        dm.Beta_B_minus_A,dm.CI95_Low,dm.CI95_High, ...
        'VariableNames',{'Step','HC','CUD','Beta_B_minus_A','CI95_Low','CI95_High'});
    writetable(T,fullfile(outDir,'Figure4cd_DMN.csv'));
end
end

function [interactions,steps,curves] = network_models(values,meta,names,definition)
N = height(meta);
K = size(values,3);
Q = numel(names);
g = double(meta.Group);
cud = g==1;
X = [ones(N,1) g double(meta{:,{'Age','Sex','MeanFD'}})];
[step,which] = ndgrid(1:K,1:Q);
M = sudmex.ols(reshape(permute(values,[1 3 2]),N,[]),X,[0;1;0;0;0]);
q = sudmex.bh(M.p(:));
steps = table(repmat(definition,Q*K,1),names(which(:)),step(:), ...
    repmat(nnz(~cud),Q*K,1),repmat(nnz(cud),Q*K,1),M.beta(:),M.se(:),M.t(:), ...
    repmat(M.df,Q*K,1),M.p(:),M.lower(:),M.upper(:),q,M.p(:)<.05,q<.05, ...
    'VariableNames',{'Definition','Network','Step','N_A','N_B','Beta_B_minus_A', ...
    'SE','t','DF','p','CI95_Low','CI95_High','q_FDR_all_network_step', ...
    'Significant_Uncorrected','Significant_FDR'});

% Keep the original model specification used for the archived network table.
long = table(categorical(repelem(string(meta.ID),K)), ...
    categorical(repelem(g,K),[0 1],{'HC','CUD'}),categorical(repmat((1:K)',N,1)), ...
    repelem(meta.Age,K),repelem(meta.Sex,K),repelem(meta.MeanFD,K), ...
    'VariableNames',{'ID','Group','Step','Age','Sex','meanFD'});
formula = 'Y ~ Group*Step + Age + Sex + meanFD + (1|ID)';
F = nan(Q,1);
p = F; df1 = F; df2 = F;
status = repmat("OK",Q,1);
for j = 1:Q
    long.Y = reshape(permute(values(:,j,:),[3 1 2]),[],1);
    try
        fit = fitlme(long,formula,'FitMethod','REML');
        terms = string(fit.CoefficientNames);
        tested = contains(terms,'Group_') & contains(terms,'Step_') & contains(terms,':');
        assert(nnz(tested)==K-1,'Group-by-step coefficients were incomplete.');
        H = eye(numel(terms));
        [p(j),F(j),df1(j),df2(j)] = coefTest(fit,H(tested,:));
    catch problem
        status(j) = string(problem.message);
        warning('sudmex:sfc:MixedModel','%s / %s: %s', ...
            char(definition),char(names(j)),problem.message);
    end
end
q = sudmex.bh(p);
interactions = table(repmat(definition,Q,1),names,repmat(N,Q,1),F,df1,df2,p, ...
    repmat(string(formula),Q,1),status,q,p<.05,q<.05, ...
    'VariableNames',{'Definition','Network','N_subjects','F_interaction','DF1','DF2', ...
    'p_interaction','Formula','Status','q_interaction_FDR','Significant_Uncorrected', ...
    'Significant_FDR'});

[step,group,which] = ndgrid(1:K,0:1,1:Q);
means = nan(K,2,Q);
sd = means;
for h = 0:1
    mask = g==h;
    means(:,h+1,:) = permute(mean(values(mask,:,:),1),[3 1 2]);
    sd(:,h+1,:) = permute(std(values(mask,:,:),0,1),[3 1 2]);
end
nGroup = [nnz(~cud);nnz(cud)];
curves = table(names(which(:)),group(:),step(:),nGroup(group(:)+1),means(:),sd(:), ...
    sd(:),repmat("SD",numel(group),1),'VariableNames', ...
    {'Network','Group','Step','N','Mean','SD','ErrorHalfWidth','ErrorType'});
end

function T = behavior_models(values,meta,names,opts)
N = height(meta);
K = size(values,3);
Q = numel(names);
covariates = meta{:,{'Age','Sex','MeanFD'}};
X0 = [ones(N,1) covariates];
X = [X0(:,1) meta.CCQN covariates];
Y = reshape(permute(values,[1 3 2]),N,[]);
M = sudmex.ols(Y,X,[0;1;0;0;0]);
stream = RandStream('mt19937ar','Seed',opts.RandomSeed);
% Freedman-Lane: fit nuisance-only, permute residuals, then refit full model.
fitted = X0*(X0\Y);
residual = Y-fitted;
[Qx,Rx] = qr(X,0);
betaTransform = Rx\Qx.';
xrow = betaTransform(2,:);
v = sum(xrow.^2);
p = nan(size(M.p));
for j = 1:size(Y,2)
    if ~isfinite(M.t(j)), continue; end
    moreExtreme = 0;
    for k = 1:opts.CravingPermutations
        order = randperm(stream,N);
        yy = fitted(:,j)+residual(order,j);
        beta = xrow*yy;
        e = yy-Qx*(Qx.'*yy);
        t = beta/sqrt(v*sum(e.^2)/M.df);
        moreExtreme = moreExtreme + (abs(t)>=abs(M.t(j)));
    end
    if opts.CravingPermutations>0
        p(j) = (moreExtreme+1)/(opts.CravingPermutations+1);
    end
end
[step,network] = ndgrid(1:K,1:Q);
rows = Q*K;
T = table(repmat("CCQ-N",rows,1),names(network(:)),step(:),repmat("CCQN",rows,1), ...
    repmat(N,rows,1),M.beta(:),M.se(:),M.t(:),repmat(M.df,rows,1),M.p(:),p(:), ...
    M.lower(:),M.upper(:),sudmex.bh(M.p(:)),sudmex.bh(p(:)), ...
    'VariableNames',{'Definition','Network','Step','Clinical','N','Beta','SE','t','DF', ...
    'p_parametric','p_permutation','CI95_Low','CI95_High','q_FDR_all_tests','q_perm_FDR_all_tests'});
end
