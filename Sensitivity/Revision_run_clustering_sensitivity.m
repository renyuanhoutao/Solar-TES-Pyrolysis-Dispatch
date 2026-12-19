function Revision_run_clustering_sensitivity(mode)
% Repeat clustering with perturbed parameters and record iterations and initializations.
if nargin < 1
    mode = "baseline";
end
mode = string(mode);
assert(isscalar(mode) && any(mode == ["baseline","sensitivity"]), 'Use baseline or sensitivity.');
p=paper_paths();here=fullfile(p.sens,'cluster');standalone=p.td;historical=p.td;
if mode == "baseline"
    out = fullfile(here, 'Baseline');
else
    out = fullfile(here, 'Sensitivity');
end
assert(~isfolder(out), 'This output directory exists. Preserve it and select a new runner location.');
mkdir(out);
[DailyMat, varShort, seasonMask, seasonNames] = read_revision_weather(p.weather);
metricNames = ["MeanNRMSE_Mu","MeanNRMSE_Var","JointCovErrRel","CorrErrRel","WeightEntropy"];
archivedScores = readtable(fullfile(standalone, 'TD_metrics_ALL.csv'));
minMetric = min(archivedScores{:,3:7},[],1);
maxMetric = max(archivedScores{:,3:7},[],1);
methods = ["K-means", "ISODATA", "K-I-ISODATA", "SW-MVK-ISODATA"];
opts = struct('embedDim',8,'maxOuterIter',10,'weightPower',1,'weightSmooth',0.10, ...
    'useCouplingView',true,'bandwidthScale',1,'fixedViewWeights',false);
opts.isodata = struct('maxIter',15,'minClusterSize',5,'splitStdFactor',1.2,'mergeDistFactor',0.6);
if mode == "baseline"
    archivedMetrics = readtable(fullfile(standalone, 'TD_metrics_Krep2.csv'));
    archives = ["TD_K_MEANS_Krep2.mat", ...
        "TD_ISODATA_Krep2.mat", "TD_K_I_ISODATA_Krep2.mat", ...
        "TD_SW_MVK_ISODATA_Krep2.mat"];
    expectedMetric = archivedMetrics{:,3:7};
    rng(42);
    replay_one_rep(DailyMat, varShort, seasonMask, seasonNames, methods, opts);
    baseline = cell(1,4);
    baselineRows = table();
    baselineDays = table();
    for m = 1:numel(methods)
        beforeMethod{m} = rng; %#ok<AGROW>
        baseline{m} = run_trial(DailyMat, varShort, seasonMask, seasonNames, methods(m), opts, minMetric, maxMetric);
        if m == numel(methods)
            A = load(fullfile(historical,archives(m)), 'TD');
        else
            A = load(fullfile(standalone,archives(m)), 'TD');
        end
        R = compare_days(baseline{m}.TD,A.TD);
        maxArchiveWeightDelta = NaN;
        if m == numel(methods)
            delta = zeros(4,1);
            for s = 1:4
                delta(s) = max(abs(baseline{m}.TD.season(s).extra.viewWeights-A.TD.season(s).extra.viewWeights));
            end
            maxArchiveWeightDelta = max(delta);
        end
        row = metric_row(baseline{m}, metricNames);
        row.ArchiveSource = archives(m);
        row.MatchingDOYs = R.MatchDays;
        row.MatchingDOYWeights = R.MatchWeights;
        row.MaxAbsoluteMetricError = max(abs(baseline{m}.Metric-expectedMetric(m,:)));
        row.ArchiveViewWeightMaxError = maxArchiveWeightDelta;
        row.Reproduced = R.MatchDays==8 && R.MatchWeights==8 && row.MaxAbsoluteMetricError < 1e-10;
        baselineRows = [baselineRows; row]; %#ok<AGROW>
        baselineDays = [baselineDays; rep_rows(baseline{m}.TD, methods(m), "Historical baseline", 42, "Baseline", 1, 10)]; %#ok<AGROW>
        baselineDays = [baselineDays; rep_rows(A.TD, methods(m), "Archived reference", 42, "Baseline", 1, 10)]; %#ok<AGROW>
        fprintf('%s: %d dates, %d weights, max metric error %.3g, weights %.3g\n', methods(m), R.MatchDays, R.MatchWeights, row.MaxAbsoluteMetricError, maxArchiveWeightDelta);
    end
    writetable(baselineRows, fullfile(out,'Revision_Clustering_Baseline.csv'));
    writetable(baselineDays, fullfile(out,'Revision_Clustering_BaselineRepresentativeDays.csv'));
    scoreAnchors = array2table([minMetric;maxMetric], 'VariableNames',cellstr(metricNames), 'RowNames',{'Min','Max'});
    writetable(scoreAnchors,fullfile(out,'Revision_Clustering_ScoreAnchors.csv'),'WriteRowNames',true);
    save(fullfile(out,'Revision_Clustering_Baseline.mat'),'baseline','beforeMethod','baselineRows','expectedMetric','opts','archives','methods','scoreAnchors','varShort','seasonNames');
    assert(baselineRows.Reproduced(4) && baselineRows.ArchiveViewWeightMaxError(4)<1e-10, ...
        'Selected SW-MVK-ISODATA historical baseline differs. Inspect the recorded audit before proceeding.');
    return;
end
gate = fullfile(here,'Baseline','Revision_Clustering_Baseline.mat');
B = load(gate,'baseline','beforeMethod','baselineRows','opts','methods','archives');
assert(B.baselineRows.Reproduced(4) && B.baselineRows.ArchiveViewWeightMaxError(4)<1e-10, ...
    'Selected historical SW-MVK-ISODATA baseline failed validation.');
assert(isequal(B.opts,opts) && isequal(B.methods,methods), 'Baseline configuration differs.');

seedList = 42:51;
seedRows = table();
repRows = table();
resultsBySeed = cell(numel(seedList), 4);
for j = 1:numel(seedList)
    seed = seedList(j);
    rng(seed);
    replay_one_rep(DailyMat, varShort, seasonMask, seasonNames, methods, opts);
    for m = 1:numel(methods)
        trial = run_trial(DailyMat, varShort, seasonMask, seasonNames, methods(m), opts, minMetric, maxMetric);
        resultsBySeed{j,m} = trial;
        row = metric_row(trial, metricNames);
        row.Seed = seed;
        row = attach_comparison(row,trial,B.baseline{m}, seasonMask);
        seedRows = [seedRows; row]; %#ok<AGROW>
        repRows = [repRows; rep_rows(trial.TD, methods(m), "Seed", seed, "Baseline",1,10)]; %#ok<AGROW>
    end
    fprintf('Completed seed %d of %d.\n',seed,seedList(end));
end

perturbations = {
    'bandwidthScale',   [0.5 0.75 1 1.5 2]
    'embedDim',         [4 6 8 10 12]
    'weightPower',      [0.5 0.75 1 1.25 1.5]
    'weightSmooth',     [0 0.05 0.10 0.20 0.30]
    'splitStdFactor',   opts.isodata.splitStdFactor .* [0.8 0.9 1 1.1 1.2]
    'mergeDistFactor',  opts.isodata.mergeDistFactor .* [0.8 0.9 1 1.1 1.2]
    'fixedViewWeights', [0 1]
    'mergeFirst',        1
    };
parameterRows = table();
resultsByParameter = cell(size(perturbations,1),1);
for factor = 1:size(perturbations,1)
    factorName = perturbations{factor,1};
    levels = perturbations{factor,2};
    caseResults = cell(numel(levels),1);
    for k = 1:numel(levels)
        changed = opts;
        if isfield(changed, factorName)
            changed.(factorName) = cast(levels(k), 'like', opts.(factorName));
        else
            changed.isodata.(factorName) = levels(k);
        end
        baseLevel = isequal(changed,opts);
        try
            if baseLevel
                trial = B.baseline{4};
            else
                rng(B.beforeMethod{4});
                trial = run_trial(DailyMat, varShort, seasonMask, seasonNames, methods(4), changed, minMetric, maxMetric);
            end
            row = metric_row(trial, metricNames);
            row = attach_comparison(row,trial,B.baseline{4},seasonMask);
            row.Status = "OK";
            row.Error = "";
            repRows = [repRows; rep_rows(trial.TD,methods(4),"Parameter",42,string(factorName),levels(k),10)]; %#ok<AGROW>
            caseResults{k} = trial;
        catch err
            row = metric_row(B.baseline{4}, metricNames);
            for n=1:numel(metricNames)
                row.(metricNames(n))=NaN;
            end
            row.Score=NaN;
            row.RuntimeSeconds=NaN;
            row.MatchDays=NaN;
            row.MatchWeights=NaN;
            row.WeightReassignment=NaN;
            row.AnnualARI=NaN;
            row.Status="ERROR";
            row.Error = string(err.message);
            caseResults{k} = [];
        end
        row.Parameter=string(factorName);
        row.Level=levels(k);
        row.IsBaseline=baseLevel;
        parameterRows = [parameterRows; row]; %#ok<AGROW>
    end
    resultsByParameter{factor} = caseResults;
    fprintf('Completed sensitivity of %s.\n',factorName);
end

[weightRows, iterationRows, labelRows, iterationRepRows] = trace_tables(B.baseline{4}, DailyMat, varShort, seasonMask, seasonNames);
repRows = [repRows;iterationRepRows];
seedSummary = summarize_seeds(seedRows,methods,[metricNames,"Score","RuntimeSeconds","MatchDays","MatchWeights","WeightReassignment","AnnualARI"]);
writetable(seedRows, fullfile(out,'Revision_Clustering_Seeds.csv'));
writetable(seedSummary, fullfile(out,'Revision_Clustering_SeedSummary.csv'));
writetable(parameterRows, fullfile(out,'Revision_Clustering_Parameters.csv'));
writetable(repRows, fullfile(out,'Revision_Clustering_RepresentativeDays.csv'));
writetable(weightRows, fullfile(out,'Revision_Clustering_Weights.csv'));
writetable(iterationRows, fullfile(out,'Revision_Clustering_IterationMetrics.csv'));
writetable(labelRows, fullfile(out,'Revision_Clustering_IterationLabels.csv'));
save(fullfile(out,'Revision_Clustering_Sensitivity.mat'), 'seedRows','seedSummary','parameterRows','repRows','weightRows','iterationRows','labelRows', ...
    'resultsBySeed','resultsByParameter','seedList','perturbations','opts','minMetric','maxMetric','-v7.3');
end

function [DailyMat, varShort, seasonMask, seasonNames] = read_revision_weather(dataFile)
% The hourly preprocessing reproduces the original scripts.
varShort = {'DNI','GHI','DHI','T2M','WS10M'};
srcCols = {'ALLSKY_SFC_SW_DNI','ALLSKY_SFC_SW_DWN','ALLSKY_SFC_SW_DIFF','T2M','WS10M'};
Traw = readtable(dataFile);
assert(all(ismember([{'YEAR','MO','DY','HR'},srcCols],Traw.Properties.VariableNames)), 'Missing required hourly fields.');
dt = datetime(Traw.YEAR,Traw.MO,Traw.DY,Traw.HR,0,0);
isLeapDay = (month(dt)==2) & (day(dt)==29);
Traw = Traw(~isLeapDay,:);
dt = dt(~isLeapDay);
assert(height(Traw)==8760 && all(year(dt)==2022), 'Unexpected weather record.');
doy = day(dt,'dayofyear');
hr = hour(dt);
nDay = 365;
H = 24;
DailyMat = struct;
for v=1:numel(varShort)
    data = Traw.(srcCols{v});
    sumMat = zeros(nDay,H);
    cntMat = zeros(nDay,H);
    for k=1:numel(data)
        d = doy(k); h = hr(k)+1;
        if d>=1 && d<=nDay
            sumMat(d,h) = sumMat(d,h) + data(k);
            cntMat(d,h) = cntMat(d,h) + 1;
        end
    end
    mat = sumMat ./ max(cntMat,1);
    mat(cntMat==0) = NaN;
    mat = fillmissing(mat,'linear',2,'EndValues','nearest');
    DailyMat.(varShort{v}) = mat;
end
m = month(datetime(2021,1,1)+days((1:nDay)-1));
seasonNames={'Spring','Summer','Autumn','Winter'};
seasonMask={(m>=3&m<=5),(m>=6&m<=8),(m>=9&m<=11),(m==12|m<=2)};
end

function replay_one_rep(DailyMat,varShort,seasonMask,seasonNames,methods,opts)
% Replay the standalone archive's four Krep=1 runs before its Krep=2 runs.
for m=1:numel(methods)
    buildTD_seasonal(DailyMat,varShort,seasonMask,seasonNames,1,char(methods(m)),opts);
end
end

function trial = run_trial(DailyMat,varShort,seasonMask,seasonNames,method,opts,minMetric,maxMetric)
stopwatch=tic;
[TD,E] = buildTD_seasonal(DailyMat,varShort,seasonMask,seasonNames,2,char(method),opts);
secondsElapsed = toc(stopwatch);
M=eval_one_TD_overall_seasonal(DailyMat,varShort,seasonMask,seasonNames,TD);
x=M{1,:};
range=maxMetric-minMetric;
desirability=ones(1,5);
active=range>=eps;
desirability(active)=(x(active)-minMetric(active))./range(active);
desirability(1:4)=1-desirability(1:4);
desirability(~active)=1;
trial=struct('Method',method,'TD',TD,'E',E,'Metric',x,'Score',mean(desirability),'RuntimeSeconds',secondsElapsed);
end

function row = metric_row(trial,names)
row=array2table(trial.Metric,'VariableNames',cellstr(names));
row.Method=trial.Method;
row.Score=trial.Score;
row.RuntimeSeconds=trial.RuntimeSeconds;
row=movevars(row,'Method','Before',1);
end

function row = attach_comparison(row,trial,reference,seasonMask)
R=compare_days(trial.TD,reference.TD);
row.MatchDays=R.MatchDays;
row.MatchWeights=R.MatchWeights;
row.WeightReassignment=R.WeightReassignment;
seasonDays=cellfun(@nnz,seasonMask);
indices=zeros(1,4);
for s=1:4
    indices(s)=ari(trial.E.season(s).idxC,reference.E.season(s).idxC);
end
row.AnnualARI=sum(seasonDays.*indices)/sum(seasonDays);
end

function result = compare_days(T,A)
matchDays=0;
matchWeights=0;
variation=0;
for s=1:4
    newDays=double(T.season(s).repDayDOY);
    oldDays=double(A.season(s).repDayDOY);
    newWeights=double(T.season(s).weightDays);
    oldWeights=double(A.season(s).weightDays);
    [same,loc]=ismember(newDays,oldDays);
    matchDays=matchDays+nnz(same);
    matchWeights=matchWeights+nnz(newWeights(same)==oldWeights(loc(same)));
    alignedNew=zeros(365,1);alignedOld=zeros(365,1);
    alignedNew(newDays)=newWeights;alignedOld(oldDays)=oldWeights;
    variation=variation+sum(abs(alignedNew-alignedOld))/2;
end
result=struct('MatchDays',matchDays,'MatchWeights',matchWeights,'WeightReassignment',variation);
end

function value = ari(a,b)
[~,~,a]=unique(a(:));
[~,~,b]=unique(b(:));
C=accumarray([a,b],1);
choose2=@(n) n.*(n-1)/2;
allPairs=choose2(numel(a));
observed=sum(choose2(C),'all');
rowPairs=sum(choose2(sum(C,2)));
colPairs=sum(choose2(sum(C,1)));
expPairs=rowPairs*colPairs/allPairs;
den=(rowPairs+colPairs)/2-expPairs;
if abs(den)<1e-12
    value=double(abs(observed-expPairs)<1e-12);
else
    value=(observed-expPairs)/den;
end
end

function rows = rep_rows(TD,method,test,seed,param,level,iter)
rows=table();
for s=1:4
    rep=double(TD.season(s).repDayDOY(:));
    weight=double(TD.season(s).weightDays(:));
    date=datetime(2022,1,1)+days(rep-1);
    date.Format='yyyy-MM-dd';
    n=numel(rep);
    R=table(repmat(test,n,1),repmat(method,n,1),repmat(seed,n,1),repmat(param,n,1),repmat(level,n,1), ...
        repmat(iter,n,1),repmat(string(TD.season(s).name),n,1),(1:n)',rep,date,weight, ...
        'VariableNames',{'Test','Method','Seed','Parameter','Level','Iteration','Season','Representative','DOY','Date','WeightDays'});
    rows=[rows; R]; %#ok<AGROW>
end
end

function [weights, M, L, repRows] = trace_tables(trial,DailyMat,varShort,seasonMask,seasonNames)
weights=table();
M=table();
L=table();
repRows=table();
names=[string(varShort),"Coupling"];
for s=1:4
    trace=trial.TD.season(s).extra.trace;
    W=trace.weights';
    n=size(W,1);
    delta=[NaN;sum(abs(diff(W,1,1)),2)];
    WT=array2table(W,'VariableNames',cellstr(names));
    WT.Season=repmat(string(seasonNames{s}),n,1);
    WT.UpdatedAfterRound=(0:n-1)';
    WT.L1Change=delta;
    weights=[weights;movevars(WT,{'Season','UpdatedAfterRound'},'Before',1)]; %#ok<AGROW>
    d=find(seasonMask{s});
    [joint,~]=build_views(DailyMat,varShort,d,'SW-MVK-ISODATA',struct('useCouplingView',true));
    for it=1:n-1
        label=trace.labels{it};
        [reps, counts]=pick_reps_by_medoids(label,joint,d,2);
        prob=counts(:)/sum(counts);
        [m,v,c,r]=metrics_core(DailyMat,varShort,d,reps,prob);
        if it==1
            prev=NaN;
        else
            prev=ari(label,trace.labels{it-1});
        end
        mt=table(string(seasonNames{s}),it,it-1,prev,m,v,c,r,weight_entropy(counts), ...
            'VariableNames',{'Season','Round','UsesWeightsAfterRound','ARIvsPrevious','MeanNRMSE_Mu','MeanNRMSE_Var','JointCovErrRel','CorrErrRel','WeightEntropy'});
        M=[M;mt]; %#ok<AGROW>
        lt=table(repmat(string(seasonNames{s}),numel(d),1),repmat(it,numel(d),1),d(:),label(:), ...
            'VariableNames',{'Season','Round','DOY','ClusterLabel'});
        L=[L;lt]; %#ok<AGROW>
        rt=table(repmat("Weight trace",2,1),repmat("SW-MVK-ISODATA",2,1),repmat(42,2,1),repmat("Baseline",2,1), ...
            ones(2,1),repmat(it,2,1),repmat(string(seasonNames{s}),2,1),(1:2)', ...
            reps(:),datetime(2022,1,1)+days(reps(:)-1),counts(:), ...
            'VariableNames',{'Test','Method','Seed','Parameter','Level','Iteration','Season','Representative','DOY','Date','WeightDays'});
        rt.Date.Format='yyyy-MM-dd';
        repRows=[repRows;rt]; %#ok<AGROW>
    end
end
end

function S = summarize_seeds(T,methods,names)
S=table();
for method=methods
    rows=T.Method==method;
    for m=names
        x=T{rows,m};
        summary=table(method,m,numel(x),mean(x),std(x),min(x),max(x), ...
            'VariableNames',{'Method','Quantity','Runs','Mean','StandardDeviation','Minimum','Maximum'});
        S=[S;summary]; %#ok<AGROW>
    end
end
end


% The seasonal builder, metrics and core operators below are extracted from the original.
function [TD, embPack] = buildTD_seasonal(DailyMat, varShort, seasonMask, seasonNames, Krep, method, opts)
nSeason = numel(seasonNames);

TD = struct;
TD.meta = struct('Group','Seasonal','method',method,'Krep',Krep,'varNames',{varShort});
TD.season = repmat(struct('name','','K',[],'repDayDOY',[],'weightDays',[],'ts',[],'extra',[]), nSeason, 1);

embPack = struct;
embPack.season = repmat(struct('Z2',[],'idxC',[]), nSeason, 1);

for s=1:nSeason
    idxDays = find(seasonMask{s});
    Ns = numel(idxDays);
    Kuse = min(Krep, Ns);

    [Xjoint, Views] = build_views(DailyMat, varShort, idxDays, method, opts);

    [idxC, extra, Z2] = run_method_cluster(method, Xjoint, Views, Kuse, Ns, opts);

    embPack.season(s).Z2 = Z2;
    embPack.season(s).idxC= idxC;

    [repDOY, weightDays] = pick_reps_by_medoids(idxC, Xjoint, idxDays, Kuse);

    TD.season(s).name = seasonNames{s};
    TD.season(s).K = Kuse;
    TD.season(s).repDayDOY = repDOY(:).';
    TD.season(s).weightDays = weightDays(:).';
    TD.season(s).extra = extra;

    for r=1:Kuse
        d0 = repDOY(r);
        for vv=1:numel(varShort)
            TD.season(s).ts(r).(varShort{vv}) = DailyMat.(varShort{vv})(d0,:);
        end
    end
end
end
function out = eval_one_TD_overall_seasonal(DailyMat, varShort, seasonMask, seasonNames, TD)
NV = numel(varShort);
nSeason = numel(seasonNames);

wSeason = zeros(nSeason,1);
A = zeros(nSeason,1); B = zeros(nSeason,1); C = zeros(nSeason,1); D = zeros(nSeason,1); E = zeros(nSeason,1);

for s=1:nSeason
    idxDays = find(seasonMask{s});
    Ns = numel(idxDays);
    wSeason(s) = Ns;

    repDOY = TD.season(s).repDayDOY(:);
    wDays  = TD.season(s).weightDays(:);
    p = wDays / sum(wDays);

    [meanNRMSE_mu, meanNRMSE_var, jointCovErrRel, corrErrRel] = metrics_core(DailyMat, varShort, idxDays, repDOY, p);

    A(s)=meanNRMSE_mu;
    B(s)=meanNRMSE_var;
    C(s)=jointCovErrRel;
    D(s)=corrErrRel;
    E(s)=weight_entropy(wDays);
end

w = wSeason/sum(wSeason);
out = table( ...
    sum(w.*A), sum(w.*B), sum(w.*C), sum(w.*D), sum(w.*E), ...
    'VariableNames', {'Overall_MeanNRMSE_Mu','Overall_MeanNRMSE_Var','Overall_JointCovErrRel','Overall_CorrErrRel','Overall_WeightEntropy'});
end
function [MeanNRMSE_Mu, MeanNRMSE_Var, JointCovErrRel, CorrErrRel] = metrics_core(DailyMat, varShort, idxDays, repDOY, p)
NV = numel(varShort);

nrmseMu = zeros(NV,1);
nrmseVar= zeros(NV,1);

Yorig=[]; Yrep=[];
for v=1:NV
    Xorig = DailyMat.(varShort{v})(idxDays,:);
    Xrep  = DailyMat.(varShort{v})(repDOY,:);

    mu_orig = mean(Xorig,1);
    mu_hat  = (p.'*Xrep);

    rmseMu = sqrt(mean((mu_hat-mu_orig).^2));
    nrmseMu(v)= rmseMu/(max(mu_orig)-min(mu_orig)+1e-9);

    var_orig = var(Xorig,0,1);
    var_hat  = zeros(1,24);
    for k=1:numel(p)
        var_hat = var_hat + p(k)*(Xrep(k,:)-mu_hat).^2;
    end
    rmseVar = sqrt(mean((var_hat-var_orig).^2));
    nrmseVar(v)= rmseVar/(max(var_orig)-min(var_orig)+1e-9);

    Yorig=[Yorig, Xorig]; %#ok<AGROW>
    Yrep =[Yrep , Xrep ]; %#ok<AGROW>
end

MeanNRMSE_Mu = mean(nrmseMu);
MeanNRMSE_Var= mean(nrmseVar);

Cov_orig = cov(Yorig,1);
muY_hat  = (p.'*Yrep);
Cov_hat  = zeros(size(Cov_orig));
for k=1:numel(p)
    d = (Yrep(k,:)-muY_hat);
    Cov_hat = Cov_hat + p(k)*(d.'*d);
end
JointCovErrRel = norm(Cov_hat-Cov_orig,'fro')/(norm(Cov_orig,'fro')+1e-9);

% corr on daily sums (与你现在指标保持一致；后续你可换成“日内耦合保持”更公平)
Eorig=zeros(size(Yorig,1),NV);
Erep =zeros(size(Yrep,1), NV);
for v=1:NV
    Xorig = DailyMat.(varShort{v})(idxDays,:);
    Xrep  = DailyMat.(varShort{v})(repDOY,:);
    Eorig(:,v)=sum(Xorig,2);
    Erep(:,v)=sum(Xrep,2);
end
Rorig=corr(Eorig,'Rows','pairwise');
Rhat =corr_weighted(Erep,p);
CorrErrRel = norm(Rhat-Rorig,'fro')/(norm(Rorig,'fro')+1e-9);
end

function R = corr_weighted(X,w)
mu = (w.'*X);
Xc = X-mu;
Cov=zeros(size(X,2));
for k=1:numel(w)
    Cov=Cov+w(k)*(Xc(k,:).'*Xc(k,:));
end
sd = sqrt(diag(Cov))+1e-12;
R = Cov./(sd*sd.');
end

function H = weight_entropy(wDays)
p = wDays(:)/sum(wDays);
H = -sum(p.*log(p+1e-12));
end
function [Xjoint, Views] = build_views(DailyMat, varShort, idxDays, method, opts)
Views = cell(numel(varShort),1);
Xjoint = [];
for vv=1:numel(varShort)
    Z = DailyMat.(varShort{vv})(idxDays,:);
    Z = fillmissing(Z,'linear',2,'EndValues','nearest');
    Z = zscore_all(Z);
    Views{vv} = Z;
    Xjoint = [Xjoint, Z]; %#ok<AGROW>
end

if strcmpi(method,'SW-MVK-ISODATA') && isfield(opts,'useCouplingView') && opts.useCouplingView
    Coupling = buildCouplingView(DailyMat, varShort, idxDays);
    Coupling = zscore_all(Coupling);
    Views{end+1} = Coupling;
end
end

function [idxC, extra, Z2] = run_method_cluster(method, Xjoint, Views, Kuse, Ns, opts)
extra = struct;
methodU = upper(method);

if strcmpi(methodU,'K-MEANS') || strcmpi(methodU,'KMEANS')
    [idxC,C] = kmeans(Xjoint, Kuse, 'Replicates', 50, 'MaxIter', 2000, 'Display','off');
    extra.centroids = C;
    Z2 = pca_embed(Xjoint,2);

elseif strcmpi(methodU,'ISODATA')
    Xp = pca_embed(Xjoint, min(opts.embedDim, Ns-1));
    [idxC,C] = isodata_lite(Xp, Kuse, opts.isodata);
    extra.centroids = C;
    Z2 = Xp(:,1:2);

elseif strcmpi(methodU,'K-I-ISODATA')
    Kmat = rbf_kernel(Xjoint);
    Emb  = kpca_embed(Kmat, min(opts.embedDim, Ns-1));
    [idxC,C] = isodata_lite(Emb, Kuse, opts.isodata);
    extra.centroids = C; extra.embed = Emb;
    Z2 = Emb(:,1:min(2,size(Emb,2)));

elseif strcmpi(methodU,'SW-MVK-ISODATA')
    [idxC,wv,Emb,C,trace] = sw_mvk_isodata(Views, Kuse, opts);
    extra.centroids = C; extra.embed = Emb; extra.viewWeights = wv; extra.trace = trace;
    Z2 = Emb(:,1:min(2,size(Emb,2)));
else
    error('Unknown method: %s', method);
end
end

function [repDOY, weightDays] = pick_reps_by_medoids(idxC, Xjoint, idxDays, Kuse)
counts = accumarray(idxC,1,[max(idxC),1]);
[~, order] = sort(counts,'descend');

repIIs = nan(1,Kuse);
weightDays = nan(1,Kuse);

for r=1:Kuse
    kk = order(r);
    members = find(idxC==kk);
    weightDays(r)=numel(members);

    mu = mean(Xjoint(members,:),1);
    dist = sum((Xjoint(members,:)-mu).^2,2);
    [~, iiLocal] = min(dist);
    repIIs(r)=members(iiLocal);
end

repDOY = idxDays(repIIs);
end

function Xz = zscore_all(X)
mu=mean(X,'all','omitnan');
sd=std(X,0,'all','omitnan');
if ~isfinite(sd) || sd<=0, sd=1; end
Xz=(X-mu)./sd;
end

function Coupling = buildCouplingView(DailyMat, varShort, idxDays)
NV=numel(varShort);
F=NV*(NV-1)/2;
Coupling=zeros(numel(idxDays),F);

for i=1:numel(idxDays)
    d=idxDays(i);
    M=zeros(24,NV);
    for v=1:NV
        x=DailyMat.(varShort{v})(d,:);
        x=fillmissing(x,'linear','EndValues','nearest');
        M(:,v)=x(:);
    end
    R=corrcoef(M,'Rows','pairwise');
    feat=[];
    for a=1:NV
        for b=a+1:NV
            feat(end+1)=R(a,b); %#ok<AGROW>
        end
    end
    Coupling(i,:)=feat;
end
end

function Z = pca_embed(X, dim)
Xc = X - mean(X,1);
[~,~,V] = svd(Xc,'econ');
score = Xc*V;
dim = min(dim, size(score,2));
Z = score(:,1:dim);
end

function K = rbf_kernel(X, scale)
if nargin<2, scale=1; end
n=size(X,1);
D2=pdist2(X,X,'squaredeuclidean');
D2=max(D2,0);
d=sqrt(D2(triu(true(n),1)));
sig=median(d(isfinite(d)));
if isempty(sig) || sig<=0, sig=1; end
sig=sig*scale;
K=exp(-D2/(2*sig^2));
end

function Z = kpca_embed(K, dim)
n=size(K,1);
H=eye(n)-ones(n)/n;
Kc=H*K*H;

dim=min(dim,n-1);
try
    [V,D]=eigs((Kc+Kc')/2,dim,'largestreal');
catch
    [Vfull,Dfull]=eig((Kc+Kc')/2);
    [dSorted,idx]=sort(diag(Dfull),'descend');
    V=Vfull(:,idx(1:dim));
    D=diag(dSorted(1:dim));
end

lam=real(diag(D)); lam(lam<1e-12)=1e-12;
Z=real(V .* sqrt(lam)');
end

function [idx,C] = isodata_lite(X, Ktarget, p)
n=size(X,1);
K=min(Ktarget,n);
[idx,C]=kmeans(X,K,'Replicates',20,'MaxIter',500,'Display','off');

for it=1:p.maxIter
    K=size(C,1);
    counts=accumarray(idx,1,[K,1]);
    stds=zeros(K,1);
    for k=1:K
        mem=(idx==k);
        if sum(mem)<=1, stds(k)=0;
        else
            Xk=X(mem,:);
            stds(k)=sqrt(mean(var(Xk,0,1),2));
        end
    end

    medStd=median(stds(stds>0));
    if isempty(medStd) || ~isfinite(medStd), medStd=0; end
    splitStd=p.splitStdFactor*max(medStd,1e-6);

    splitList=find(stds>splitStd & counts>=max(p.minClusterSize,2));
    didChange=false;

    for ii=1:numel(splitList)
        k=splitList(ii);
        memIdx=find(idx==k);
        if numel(memIdx)<2*p.minClusterSize, continue; end
        Xk=X(memIdx,:);
        [subIdx,subC]=kmeans(Xk,2,'Replicates',10,'MaxIter',300,'Display','off');

        C(k,:)=subC(1,:);
        C(end+1,:)=subC(2,:); %#ok<AGROW>
        newLabel=size(C,1);
        idx(memIdx(subIdx==2))=newLabel;
        didChange=true;
        if size(C,1)>=n, break; end
    end

    C=recompute_centroids(X,idx,size(C,1));

    % merge
    while true
        K=size(C,1);
        if K<=1, break; end
        counts=accumarray(idx,1,[K,1]);
        small=find(counts<p.minClusterSize);

        Cdist=pdist2(C,C); Cdist(1:K+1:end)=inf;
        [minVal,lin]=min(Cdist(:));
        if isempty(minVal) || ~isfinite(minVal), break; end

        medCD=median(Cdist(isfinite(Cdist)));
        if isempty(medCD) || ~isfinite(medCD), medCD=0; end
        mergeDist=p.mergeDistFactor*max(medCD,1e-6);

        if ~isempty(small)
            kSmall=small(1);
            [~,kNear]=min(Cdist(kSmall,:));
            a=min(kSmall,kNear); b=max(kSmall,kNear);
        elseif minVal<mergeDist
            [a,b]=ind2sub([K,K],lin);
            if a>b, t=a; a=b; b=t; end
        else
            break;
        end

        idx(idx==b)=a;
        idx(idx>b)=idx(idx>b)-1;
        C(b,:)=[];
        C=recompute_centroids(X,idx,size(C,1));
        didChange=true;
    end

    % enforce exactly Ktarget
    if size(C,1)>Ktarget
        while size(C,1)>Ktarget
            K=size(C,1);
            Cdist=pdist2(C,C); Cdist(1:K+1:end)=inf;
            [~,lin]=min(Cdist(:));
            [a,b]=ind2sub([K,K],lin);
            if a>b, t=a; a=b; b=t; end
            idx(idx==b)=a; idx(idx>b)=idx(idx>b)-1;
            C(b,:)=[]; C=recompute_centroids(X,idx,size(C,1));
        end
    elseif size(C,1)<Ktarget
        while size(C,1)<Ktarget
            K=size(C,1);
            stds=zeros(K,1);
            for k=1:K
                mem=(idx==k);
                if sum(mem)<=1, stds(k)=0;
                else
                    Xk=X(mem,:);
                    stds(k)=sqrt(mean(var(Xk,0,1),2));
                end
            end
            [~,k]=max(stds);
            memIdx=find(idx==k);
            if numel(memIdx)<2, break; end
            Xk=X(memIdx,:);
            [subIdx,subC]=kmeans(Xk,2,'Replicates',10,'MaxIter',300,'Display','off');
            C(k,:)=subC(1,:);
            C(end+1,:)=subC(2,:); %#ok<AGROW>
            newLabel=size(C,1);
            idx(memIdx(subIdx==2))=newLabel;
            C=recompute_centroids(X,idx,size(C,1));
            didChange=true;
        end
    end

    C=recompute_centroids(X,idx,size(C,1));
    idx=assign_to_centroids(X,C);

    if ~didChange, break; end
end

[~,~,idx]=unique(idx);
C=recompute_centroids(X,idx,max(idx));
end

function C = recompute_centroids(X,idx,K)
d=size(X,2);
C=zeros(K,d);
for k=1:K
    mem=(idx==k);
    if any(mem), C(k,:)=mean(X(mem,:),1);
    else, C(k,:)=X(randi(size(X,1)),:);
    end
end
end

function idx=assign_to_centroids(X,C)
D=pdist2(X,C,'squaredeuclidean');
[~,idx]=min(D,[],2);
end

function [idxC, wv, Emb, C, trace] = sw_mvk_isodata(Views, Ktarget, opts)
V=numel(Views); n=size(Views{1},1);
Kv=cell(V,1);
for v=1:V, Kv{v}=rbf_kernel(Views{v},opts.bandwidthScale); end
wv=ones(V,1)/V;
trace.weights=nan(V,opts.maxOuterIter+1);
trace.weights(:,1)=wv;
trace.labels=cell(1,opts.maxOuterIter);

for it=1:opts.maxOuterIter
    Kf=zeros(n,n);
    for v=1:V, Kf=Kf+wv(v)*Kv{v}; end

    dim=min(opts.embedDim,n-1);
    Emb=kpca_embed(Kf,dim);

    if isfield(opts.isodata,'mergeFirst') && opts.isodata.mergeFirst
        [idxC,C]=Revision_isodata_merge_first(Emb,Ktarget,opts.isodata);
    else
        [idxC,C]=isodata_lite(Emb,Ktarget,opts.isodata);
    end

    Sv=zeros(V,1);
    for v=1:V
        Xv=Views{v};
        K=max(idxC);
        for k=1:K
            mem=(idxC==k);
            if sum(mem)<=1, continue; end
            mu=mean(Xv(mem,:),1);
            Sv(v)=Sv(v)+sum(sum((Xv(mem,:)-mu).^2,2),1);
        end
    end

    wnew=1./(Sv+1e-9);
    wnew=wnew.^opts.weightPower;
    wnew=wnew/sum(wnew);

    wv=(1-opts.weightSmooth)*wnew + opts.weightSmooth*(ones(V,1)/V);
    wv=wv/sum(wv);
    if opts.fixedViewWeights
        wv=ones(V,1)/V;
    end
    trace.weights(:,it+1)=wv;
    trace.labels{it}=idxC;
end
end
