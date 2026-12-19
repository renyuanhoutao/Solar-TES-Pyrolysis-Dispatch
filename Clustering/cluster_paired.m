function cluster_paired
% The paired experiment makes a separate seasonal pass before each yearly budget.
% Keeping both passes preserves the RNG stream for the annual-pool samples.
p=paper_paths(); dataFile=p.weather; outSeasonal=p.paired; outYearly=p.td;
KrepList = [1 2 3];                         % 每季代表日数量（Seasonal）
methods  = {'K-means','ISODATA','K-I-ISODATA','SW-MVK-ISODATA'};

rngSeed  = 42;
varShort = {'DNI','GHI','DHI','T2M','WS10M'};
srcCols  = {'ALLSKY_SFC_SW_DNI','ALLSKY_SFC_SW_DWN','ALLSKY_SFC_SW_DIFF','T2M','WS10M'};
varLabel = {'DNI (W/m^2)','GHI (W/m^2)','DHI (W/m^2)','Temperature (°C)','Wind speed (m/s)'};

opts = struct;
opts.embedDim = 8;
opts.maxOuterIter = 10;
opts.weightPower  = 1.0;
opts.weightSmooth = 0.10;
opts.useCouplingView = true;

opts.isodata = struct;
opts.isodata.maxIter = 15;
opts.isodata.minClusterSize = 5;
opts.isodata.splitStdFactor = 1.20;
opts.isodata.mergeDistFactor= 0.60;

rng(rngSeed);
%% =============== 1) 读数据，生成 DailyMat (365x24) ===============
Traw = readtable(dataFile);
reqCols = {'YEAR','MO','DY','HR','ALLSKY_SFC_SW_DNI','ALLSKY_SFC_SW_DWN','ALLSKY_SFC_SW_DIFF','T2M','WS10M'};
assert(all(ismember(reqCols, Traw.Properties.VariableNames)), '缺列，请检查列名。');

dt = datetime(Traw.YEAR,Traw.MO,Traw.DY,Traw.HR,0,0);
isLeapDay = (month(dt)==2) & (day(dt)==29);
Traw = Traw(~isLeapDay,:); dt = dt(~isLeapDay);

fprintf('总行数(去掉闰日后)：%d\n', height(Traw));

doy = day(dt,'dayofyear'); % 1..365
hr  = hour(dt);            % 0..23
nDay = 365; H = 24;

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
fprintf('已生成 %d 个变量的 365×24 典型年矩阵。\n', numel(varShort));

%% =============== 2) season mask ===============
refDates = datetime(2022,1,1) + days((1:nDay)-1);
m = month(refDates);
isSpring = (m>=3 & m<=5);
isSummer = (m>=6 & m<=8);
isAutumn = (m>=9 & m<=11);
isWinter = (m==12 | m<=2);

seasonNames = {'Spring','Summer','Autumn','Winter'};
seasonMask  = {isSpring,isSummer,isAutumn,isWinter};

hours = 0:23;

%% =============== 3) 主循环：对每个 Krep 同时跑 Seasonal & Yearly ===============
ALL_SUM = [];

for KK=1:numel(KrepList)
    Krep = KrepList(KK);
    Ktotal = 4*Krep;   % Year-round 簇数与 Seasonal 总代表日数对齐

    fprintf('\n================= Krep=%d | Year Ktotal=%d =================\n', Krep, Ktotal);

    % -------- A) Seasonal group --------
    [TDs_map, EMBs_map] = run_group_seasonal(DailyMat, varShort, seasonMask, seasonNames, Krep, methods, opts, outSeasonal);

    tblS = eval_methods_table_seasonal(DailyMat, varShort, seasonMask, seasonNames, TDs_map, methods, Krep);
    outCSV_S = fullfile(outSeasonal, sprintf('metrics_Seasonal_Krep%d.csv', Krep));
    writetable(tblS, outCSV_S);

    tblS.Group = repmat("Seasonal", height(tblS), 1);
    ALL_SUM = [ALL_SUM; tblS]; %#ok<AGROW>

    % plots: seasonal
    fprintf('[Seasonal] metrics -> %s\n', outCSV_S);

    % -------- B) Yearly group --------
    [TDy_map, EMBy_map, coverTbl] = run_group_yearly(DailyMat, varShort, seasonMask, seasonNames, Ktotal, methods, opts, outYearly);

    tblY = eval_methods_table_yearly(DailyMat, varShort, TDy_map, methods, Ktotal);
    outCSV_Y = fullfile(outYearly, sprintf('metrics_Yearly_Ktotal%d.csv', Ktotal));
    writetable(tblY, outCSV_Y);

    tblY.Group = repmat("Yearly", height(tblY), 1);
    ALL_SUM = [ALL_SUM; tblY]; %#ok<AGROW>

    fprintf('[Yearly] metrics -> %s\n', outCSV_Y);
end

% 总汇总
outALL = fullfile(p.out,'metrics_SEASONAL_vs_YEARLY_ALL.csv');
writetable(ALL_SUM, outALL);
fprintf('\n[Saved] ALL summary -> %s\n', outALL);
end
function [TD_map, EMB_map] = run_group_seasonal(DailyMat, varShort, seasonMask, seasonNames, Krep, methods, opts, outDir)
TD_map = struct;
EMB_map = struct;
for mm=1:numel(methods)
    method = methods{mm};
    key = sanitizeName(method);
    [TD, embPack] = buildTD_seasonal(DailyMat, varShort, seasonMask, seasonNames, Krep, method, opts);
    TD_map.(key) = TD;
    EMB_map.(key) = embPack;

    fn = fullfile(outDir, sprintf('TD_%s_Seasonal_Krep%d.mat', key, Krep));
    save(fn,'TD');
end

end

function [TD_map, EMB_map, coverTbl] = run_group_yearly(DailyMat, varShort, seasonMask, seasonNames, Ktotal, methods, opts, outDir)
TD_map = struct;
EMB_map = struct;
coverRows = [];

for mm=1:numel(methods)
    method = methods{mm};
    key = sanitizeName(method);

    [TD, embYear] = buildTD_yearly(DailyMat, varShort, Ktotal, method, opts);

    TD_map.(key) = TD;
    EMB_map.(key) = embYear;

    fn = fullfile(outDir, sprintf('TD_%s_Yearly_Ktotal%d.mat', key, Ktotal));
    save(fn,'TD');

    % seasonal coverage of rep days (for bias diagnosis)
    repDOY = TD.year.repDayDOY(:);
    c = zeros(1,4);
    for s=1:4
        c(s) = sum(seasonMask{s}(repDOY));
    end
    coverRows = [coverRows; table(string(method), Ktotal, c(1),c(2),c(3),c(4), ...
        'VariableNames', {'Method','Ktotal','RepInSpring','RepInSummer','RepInAutumn','RepInWinter'})]; %#ok<AGROW>
end

coverTbl = coverRows;


end

%% ======================== TD builders ========================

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

function [TD, embYear] = buildTD_yearly(DailyMat, varShort, Ktotal, method, opts)
idxDays = (1:365).';
Ns = numel(idxDays);
Kuse = min(Ktotal, Ns);

[Xjoint, Views] = build_views(DailyMat, varShort, idxDays, method, opts);
[idxC, extra, Z2] = run_method_cluster(method, Xjoint, Views, Kuse, Ns, opts);

[repDOY, weightDays] = pick_reps_by_medoids(idxC, Xjoint, idxDays, Kuse);

TD = struct;
TD.meta = struct('Group','Yearly','method',method,'Ktotal',Kuse,'varNames',{varShort});
TD.year = struct;
TD.year.K = Kuse;
TD.year.repDayDOY = repDOY(:).';
TD.year.weightDays = weightDays(:).';
TD.year.extra = extra;
TD.year.idxC  = idxC; % 存全年每一天的簇标签（用于更细的分析）

% 存代表日曲线
for r=1:Kuse
    d0 = repDOY(r);
    for vv=1:numel(varShort)
        TD.year.ts(r).(varShort{vv}) = DailyMat.(varShort{vv})(d0,:);
    end
end

embYear = struct('Z2',Z2,'idxC',idxC);
end

%% ======================== metrics ========================

function tbl = eval_methods_table_seasonal(DailyMat, varShort, seasonMask, seasonNames, TD_map, methods, Krep)
rows = [];
for mm=1:numel(methods)
    method = methods{mm};
    key = sanitizeName(method);
    TD = TD_map.(key);

    out = eval_one_TD_overall_seasonal(DailyMat, varShort, seasonMask, seasonNames, TD);
    out.Method = string(method);
    out.K = Krep;
    rows = [rows; out]; %#ok<AGROW>
end
tbl = movevars(rows, {'Method','K'}, 'Before', 1);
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

function tbl = eval_methods_table_yearly(DailyMat, varShort, TD_map, methods, Ktotal)
rows = [];
idxDays = (1:365).';
for mm=1:numel(methods)
    method = methods{mm};
    key = sanitizeName(method);
    TD = TD_map.(key);

    repDOY = TD.year.repDayDOY(:);
    wDays  = TD.year.weightDays(:);
    p = wDays/sum(wDays);

    [meanNRMSE_mu, meanNRMSE_var, jointCovErrRel, corrErrRel] = metrics_core(DailyMat, varShort, idxDays, repDOY, p);

    out = table(meanNRMSE_mu, meanNRMSE_var, jointCovErrRel, corrErrRel, weight_entropy(wDays), ...
        'VariableNames', {'Overall_MeanNRMSE_Mu','Overall_MeanNRMSE_Var','Overall_JointCovErrRel','Overall_CorrErrRel','Overall_WeightEntropy'});
    out.Method = string(method);
    out.K = Ktotal;
    rows = [rows; out]; %#ok<AGROW>
end
tbl = movevars(rows, {'Method','K'}, 'Before', 1);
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

%% ======================== plots ========================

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
    [idxC,wv,Emb,C] = sw_mvk_isodata(Views, Kuse, opts);
    extra.centroids = C; extra.embed = Emb; extra.viewWeights = wv;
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

function K = rbf_kernel(X)
n=size(X,1);
D2=pdist2(X,X,'squaredeuclidean');
D2=max(D2,0);
d=sqrt(D2(triu(true(n),1)));
sig=median(d(isfinite(d)));
if isempty(sig) || sig<=0, sig=1; end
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

function [idxC, wv, Emb, C] = sw_mvk_isodata(Views, Ktarget, opts)
V=numel(Views); n=size(Views{1},1);
Kv=cell(V,1);
for v=1:V, Kv{v}=rbf_kernel(Views{v}); end
wv=ones(V,1)/V;

for it=1:opts.maxOuterIter
    Kf=zeros(n,n);
    for v=1:V, Kf=Kf+wv(v)*Kv{v}; end

    dim=min(opts.embedDim,n-1);
    Emb=kpca_embed(Kf,dim);

    [idxC,C]=isodata_lite(Emb,Ktarget,opts.isodata);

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
end
end

function mkDirs(d)
if ~exist(d,'dir'), mkdir(d); end
end

function key = sanitizeName(method)
key = upper(regexprep(method,'[^A-Za-z0-9]+','_'));
end
