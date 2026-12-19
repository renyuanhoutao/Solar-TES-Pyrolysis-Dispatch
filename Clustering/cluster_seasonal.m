function cluster_seasonal
% Primary seasonal experiment. Preserve the complete sequence of RNG calls.
p=paper_paths(); outDir=p.td; dataFile=p.weather;
KrepList = [1 2 3];                         % 你要比较哪些 Krep
methods  = {'K-means','ISODATA','K-I-ISODATA','SW-MVK-ISODATA'}; % 四方法

rngSeed   = 42;
varShort = {'DNI','GHI','DHI','T2M','WS10M'};
srcCols  = {'ALLSKY_SFC_SW_DNI', ...
            'ALLSKY_SFC_SW_DWN', ...
            'ALLSKY_SFC_SW_DIFF', ...
            'T2M', ...
            'WS10M'};
opts = struct;
opts.embedDim      = 8;      % KPCA嵌入维度（<= Ns-1）
opts.maxOuterIter  = 10;     % SW权重迭代
opts.weightPower   = 1.0;    % 权重更新幂
opts.weightSmooth  = 0.10;   % 权重平滑防塌缩
opts.useCouplingView = true; % SW中是否加入耦合视角（结构保持）

opts.isodata = struct;
opts.isodata.maxIter = 15;
opts.isodata.minClusterSize = 5;
opts.isodata.splitStdFactor = 1.20;
opts.isodata.mergeDistFactor= 0.60;

%% ================= 输出目录 =================
rng(rngSeed);
Traw = readtable(dataFile);

reqCols = {'YEAR','MO','DY','HR', ...
           'ALLSKY_SFC_SW_DNI', ...
           'ALLSKY_SFC_SW_DWN', ...
           'ALLSKY_SFC_SW_DIFF', ...
           'T2M', ...
           'WS10M'};

if ~all(ismember(reqCols, Traw.Properties.VariableNames))
    error('文件缺少必要列，请检查列名是否一致。');
end

dt = datetime(Traw.YEAR, Traw.MO, Traw.DY, Traw.HR, 0, 0);
isLeapDay = (month(dt)==2) & (day(dt)==29);

Traw = Traw(~isLeapDay,:);
dt   = dt(~isLeapDay);

fprintf('总行数(去掉闰日后)：%d\n', height(Traw));

doy = day(dt,'dayofyear'); % 1..365
hr  = hour(dt);            % 0..23
nDay = 365; H = 24;

DailyMat = struct;
for v = 1:numel(varShort)
    data = Traw.(srcCols{v});
    sumMat = zeros(nDay,H);
    cntMat = zeros(nDay,H);

    for k = 1:numel(data)
        d = doy(k);
        h = hr(k)+1;
        if d>=1 && d<=nDay
            sumMat(d,h)=sumMat(d,h)+data(k);
            cntMat(d,h)=cntMat(d,h)+1;
        end
    end

    mat = sumMat ./ max(cntMat,1);
    mat(cntMat==0)=NaN;
    mat = fillmissing(mat,'linear',2,'EndValues','nearest');
    DailyMat.(varShort{v}) = mat;
end
fprintf('已生成 %d 个变量的 365×24 典型年矩阵。\n', numel(varShort));

%% ================= 2) 季节mask =================
refDates = datetime(2022,1,1) + days((1:nDay)-1);
m = month(refDates);

isSpring = (m>=3 & m<=5);
isSummer = (m>=6 & m<=8);
isAutumn = (m>=9 & m<=11);
isWinter = (m==12 | m<=2);

seasonNames = {'Spring','Summer','Autumn','Winter'};
seasonMask  = {isSpring,isSummer,isAutumn,isWinter};
nSeason     = numel(seasonNames);

%% ================= 3) 主循环：每个Krep，跑四方法，出图出表 =================
hours = 0:23;
SummaryAll = [];

for KK = 1:numel(KrepList)
    Krep = KrepList(KK);

    fprintf('\n================= RUN Krep = %d =================\n', Krep);

    % 保存每方法的 TD
    TD_map = struct;

    % 保存每方法每季的嵌入和簇标签（用于散点图）
    EMB_map = struct;
    for mm=1:numel(methods)
        method = methods{mm};
        methodKey = sanitizeName(method);

        [TD, embPack] = buildTD_joint_bySeason_4Methods(DailyMat, varShort, seasonMask, seasonNames, Krep, method, opts);

        TD_map.(methodKey)  = TD;
        EMB_map.(methodKey) = embPack;

        outMat = fullfile(outDir, sprintf('TD_%s_Krep%d.mat',methodKey,Krep));
        save(outMat,'TD');
        fprintf('[Saved] %s -> %s\n', method, outMat);

        % 打印代表日
        for s=1:nSeason
            fprintf('  %-14s | %-6s | repDOY=%s | weightDays=%s\n', ...
                method, seasonNames{s}, mat2str(TD.season(s).repDayDOY), mat2str(TD.season(s).weightDays));
        end
    end

    % ---------- (A) 评估指标表：四方法对比 ----------
    tbl = eval_methods_table(DailyMat, varShort, seasonMask, seasonNames, TD_map, methods, Krep);
    outCSV = fullfile(outDir, sprintf('TD_metrics_Krep%d.csv', Krep));
    writetable(tbl, outCSV);
    fprintf('[Saved] metrics table -> %s\n', outCSV);

    SummaryAll = [SummaryAll; tbl]; %#ok<AGROW>
end

% 总汇总表（跨Krep）
outCSV_all = fullfile(outDir,'TD_metrics_ALL.csv');
writetable(SummaryAll, outCSV_all);
fprintf('\n[Saved] ALL summary -> %s\n', outCSV_all);
end
function [TD, embPack] = buildTD_joint_bySeason_4Methods(DailyMat, varShort, seasonMask, seasonNames, Krep, method, opts)
nSeason = numel(seasonNames);

TD = struct;
TD.meta = struct;
TD.meta.method = method;
TD.meta.Krep   = Krep;
TD.meta.varNames = varShort;
TD.meta.note = 'Representative days are medoids (closest to cluster mean); weights are cluster sizes (days).';
TD.season = repmat(struct('name','','K',[],'repDayDOY',[],'weightDays',[],'ts',[],'extra',[]), nSeason, 1);

embPack = struct;
embPack.season = repmat(struct('Z2',[],'idxC',[]), nSeason, 1);

for s=1:nSeason
    idxDays = find(seasonMask{s});
    Ns = numel(idxDays);
    Kuse = min(Krep, Ns);

    % views & joint feature
    Views = cell(numel(varShort),1);
    Xjoint = [];
    for vv=1:numel(varShort)
        Z = DailyMat.(varShort{vv})(idxDays,:);
        Z = fillmissing(Z,'linear',2,'EndValues','nearest');
        Z = zscore_all(Z);
        Views{vv} = Z;
        Xjoint = [Xjoint, Z]; %#ok<AGROW>
    end

    % coupling view for SW (optional)
    if strcmpi(method,'SW-MVK-ISODATA') && isfield(opts,'useCouplingView') && opts.useCouplingView
        Coupling = buildCouplingView(DailyMat, varShort, idxDays);
        Coupling = zscore_all(Coupling);
        Views{end+1} = Coupling;
    end

    % run clustering
    extra = struct;
    methodU = upper(method);

    if strcmpi(methodU,'K-MEANS') || strcmpi(methodU,'KMEANS') || strcmpi(methodU,'K-MEANS ')
        [idxC, C] = kmeans(Xjoint, Kuse, 'Replicates', 50, 'MaxIter', 2000, 'Display','off');
        extra.centroids = C;
        Z2 = pca2d(Xjoint);

    elseif strcmpi(methodU,'ISODATA')
        % ISODATA on PCA embedding of raw features
        Xp = pca_embed(Xjoint, min(opts.embedDim, Ns-1));
        [idxC, C] = isodata_lite(Xp, Kuse, opts.isodata);
        extra.centroids = C;
        Z2 = Xp(:,1:2);

    elseif strcmpi(methodU,'K-I-ISODATA')
        Kmat = rbf_kernel(Xjoint);
        Emb  = kpca_embed(Kmat, min(opts.embedDim, Ns-1));
        [idxC, C] = isodata_lite(Emb, Kuse, opts.isodata);
        extra.centroids = C;
        extra.embed = Emb;
        Z2 = Emb(:,1:min(2,size(Emb,2)));

    elseif strcmpi(methodU,'SW-MVK-ISODATA')
        [idxC, wv, Emb, C] = sw_mvk_isodata(Views, Kuse, opts);
        extra.viewWeights = wv;
        extra.centroids = C;
        extra.embed = Emb;
        Z2 = Emb(:,1:min(2,size(Emb,2)));

    else
        error('Unknown method: %s', method);
    end

    embPack.season(s).Z2 = Z2;
    embPack.season(s).idxC = idxC;

    % sort clusters by size desc, pick medoids
    counts = accumarray(idxC,1,[max(idxC),1]);
    [~, order] = sort(counts,'descend');

    repIIs = nan(1,Kuse);
    weightDays = nan(1,Kuse);

    for r=1:Kuse
        kk = order(r);
        members = find(idxC==kk);
        weightDays(r) = numel(members);

        mu = mean(Xjoint(members,:),1);
        dist = sum((Xjoint(members,:) - mu).^2, 2);
        [~, iiLocal] = min(dist);
        repIIs(r) = members(iiLocal);
    end

    repDOY = idxDays(repIIs);

    TD.season(s).name = seasonNames{s};
    TD.season(s).K = Kuse;
    TD.season(s).repDayDOY = repDOY(:).';
    TD.season(s).weightDays = weightDays(:).';
    TD.season(s).extra = extra;
    TD.season(s).idxC = idxC(:);

    % store 24h curves for each rep day
    for r=1:Kuse
        d0 = repDOY(r);
        for vv=1:numel(varShort)
            TD.season(s).ts(r).(varShort{vv}) = DailyMat.(varShort{vv})(d0,:);
        end
    end
end
end

function tbl = eval_methods_table(DailyMat, varShort, seasonMask, seasonNames, TD_map, methods, Krep)
rows = [];
for mm=1:numel(methods)
    method = methods{mm};
    key = sanitizeName(method);
    TD = TD_map.(key);

    [tblOverall] = eval_one_TD_overall(DailyMat, varShort, seasonMask, seasonNames, TD);

    row = tblOverall;
    row.Method = string(method);
    row.Krep   = Krep;
    rows = [rows; row]; %#ok<AGROW>
end

tbl = movevars(rows, {'Method','Krep'}, 'Before', 1);
end

function tblOverall = eval_one_TD_overall(DailyMat, varShort, seasonMask, seasonNames, TD)
NV = numel(varShort);
nSeason = numel(seasonNames);

wSeason = zeros(nSeason,1);
MeanNRMSE_Mu = zeros(nSeason,1);
MeanNRMSE_Var= zeros(nSeason,1);
JointCovErrRel= zeros(nSeason,1);
CorrErrRel    = zeros(nSeason,1);
WeightEntropy = zeros(nSeason,1);

for s=1:nSeason
    idxDays = find(seasonMask{s});
    Ns = numel(idxDays);
    wSeason(s)=Ns;

    repDOY = TD.season(s).repDayDOY(:);
    wDays  = TD.season(s).weightDays(:);
    p = wDays / sum(wDays);

    nrmseMu = zeros(NV,1);
    nrmseVar= zeros(NV,1);

    Yorig=[]; Yrep=[];
    for v=1:NV
        Xorig = DailyMat.(varShort{v})(idxDays,:);
        Xrep  = DailyMat.(varShort{v})(repDOY,:);

        mu_orig = mean(Xorig,1);
        mu_hat  = (p.'*Xrep);

        rmseMu  = sqrt(mean((mu_hat-mu_orig).^2));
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

    MeanNRMSE_Mu(s)=mean(nrmseMu);
    MeanNRMSE_Var(s)=mean(nrmseVar);

    % joint covariance
    Cov_orig = cov(Yorig,1);
    muY_hat  = (p.'*Yrep);
    Cov_hat  = zeros(size(Cov_orig));
    for k=1:numel(p)
        d = (Yrep(k,:)-muY_hat);
        Cov_hat = Cov_hat + p(k)*(d.'*d);
    end
    JointCovErrRel(s)= norm(Cov_hat-Cov_orig,'fro')/(norm(Cov_orig,'fro')+1e-9);

    % corr structure using daily sums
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
    CorrErrRel(s)= norm(Rhat-Rorig,'fro')/(norm(Rorig,'fro')+1e-9);

    WeightEntropy(s)= weight_entropy(wDays);
end

w = wSeason/sum(wSeason);
tblOverall = table( ...
    sum(w.*MeanNRMSE_Mu), ...
    sum(w.*MeanNRMSE_Var), ...
    sum(w.*JointCovErrRel), ...
    sum(w.*CorrErrRel), ...
    sum(w.*WeightEntropy), ...
    'VariableNames', {'Overall_MeanNRMSE_Mu','Overall_MeanNRMSE_Var','Overall_JointCovErrRel','Overall_CorrErrRel','Overall_WeightEntropy'});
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

function Z2 = pca2d(X)
Z = pca_embed(X,2);
Z2 = Z(:,1:2);
end

function Z = pca_embed(X, dim)
Xc = X - mean(X,1);
[~,~,V] = svd(Xc,'econ');
score = Xc*V;
dim = min(dim, size(score,2));
Z = score(:,1:dim);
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

lam=real(diag(D));
lam(lam<1e-12)=1e-12;
Z=real(V .* sqrt(lam)'); % n x dim
end

function [idx, C] = isodata_lite(X, Ktarget, p)
n=size(X,1);
K=min(Ktarget,n);
[idx,C]=kmeans(X,K,'Replicates',20,'MaxIter',500,'Display','off');

for it=1:p.maxIter
    K=size(C,1);
    counts=accumarray(idx,1,[K,1]);
    stds=zeros(K,1);
    for k=1:K
        mem=(idx==k);
        if sum(mem)<=1
            stds(k)=0;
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

    K=size(C,1);
    if K<=1, break; end
    Cdist=pdist2(C,C);
    Cdist(1:K+1:end)=inf;
    medCD=median(Cdist(isfinite(Cdist)));
    if isempty(medCD) || ~isfinite(medCD), medCD=0; end
    mergeDist=p.mergeDistFactor*max(medCD,1e-6);

    while true
        K=size(C,1);
        if K<=1, break; end
        counts=accumarray(idx,1,[K,1]);
        small=find(counts<p.minClusterSize);

        Cdist=pdist2(C,C);
        Cdist(1:K+1:end)=inf;
        [minVal,lin]=min(Cdist(:));
        if isempty(minVal) || ~isfinite(minVal), break; end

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
            Cdist=pdist2(C,C);
            Cdist(1:K+1:end)=inf;
            [~,lin]=min(Cdist(:));
            [a,b]=ind2sub([K,K],lin);
            if a>b, t=a; a=b; b=t; end
            idx(idx==b)=a;
            idx(idx>b)=idx(idx>b)-1;
            C(b,:)=[];
            C=recompute_centroids(X,idx,size(C,1));
        end
    elseif size(C,1)<Ktarget
        while size(C,1)<Ktarget
            K=size(C,1);
            stds=zeros(K,1);
            for k=1:K
                mem=(idx==k);
                if sum(mem)<=1, stds(k)=0; else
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

    if ~didChange
        break;
    end
end

[~,~,idx]=unique(idx);
C=recompute_centroids(X,idx,max(idx));
end

function C = recompute_centroids(X,idx,K)
d=size(X,2);
C=zeros(K,d);
for k=1:K
    mem=(idx==k);
    if any(mem)
        C(k,:)=mean(X(mem,:),1);
    else
        C(k,:)=X(randi(size(X,1)),:);
    end
end
end

function idx=assign_to_centroids(X,C)
D=pdist2(X,C,'squaredeuclidean');
[~,idx]=min(D,[],2);
end

function [idxC, wv, Emb, C] = sw_mvk_isodata(Views, Ktarget, opts)
V=numel(Views);
n=size(Views{1},1);

Kv=cell(V,1);
for v=1:V
    Kv{v}=rbf_kernel(Views{v});
end
wv=ones(V,1)/V;

Emb=[]; C=[];
for it=1:opts.maxOuterIter
    Kf=zeros(n,n);
    for v=1:V
        Kf=Kf+wv(v)*Kv{v};
    end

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

function key = sanitizeName(method)
key = upper(regexprep(method,'[^A-Za-z0-9]+','_'));
end
