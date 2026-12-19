function compare_demand_views_busuan2
% Paired input-feature sensitivity for 2022 at two representative days per season.
cfg=paper_paths(); here=cfg.out;
root=cfg.root;
B=load(fullfile(cfg.sens,'cluster','Baseline','Revision_Clustering_Baseline.mat'),'opts','varShort','seasonNames','beforeMethod','baseline');
X=readtable(fullfile(cfg.val,'hourly_inputs.csv'));
assert(height(X)==8760 && isequal(X.DOY,repelem((1:365)',24)) && isequal(X.WeatherHour,repmat((0:23)',365,1)));
v0=B.varShort; v1=[v0 {'Electricity','Heat','Cooling','Gas'}];
M=struct;
for k=1:numel(v1)
    M.(v1{k})=reshape(X.(v1{k}),24,365)';
    assert(all(isfinite(M.(v1{k})),'all'));
end
seasons=arrayfun(@(x) X.SeasonID(1:24:end)==x,1:4,'UniformOutput',false);
mapping=zeros(365,2);
for arm=1:2
    rng(B.beforeMethod{4});
    if arm==1, vv=v0; else, vv=v1; end
    [S,E]=buildTD_seasonal(M,vv,seasons,B.seasonNames,2,'SW-MVK-ISODATA',B.opts);
    for s=1:4
        a=S.season(s); y=E.season(s).idxC; d=find(seasons{s});
        assert(numel(unique(y))==2 && all(isfinite(a.extra.viewWeights)));
        for j=1:2
            ix=(y==y(d==a.repDayDOY(j)));
            assert(nnz(ix)==a.weightDays(j));
            mapping(d(ix),arm)=a.repDayDOY(j);
        end
        fprintf('arm %d season %d DOY %d %d weights %d %d\n',arm,s,a.repDayDOY,a.weightDays);
        if arm==1
            ref=B.baseline{4}.TD.season(s);
            assert(isequal(sortrows([ref.repDayDOY(:),ref.weightDays(:)]),sortrows([a.repDayDOY(:),a.weightDays(:)])), 'Base assignment error');
        end
    end
end
assert(all(mapping>0,'all'));
refmap=load(fullfile(cfg.val,'dispatch_validation_tables_fixed.mat'),'assignedMedoidDOY','summary');
idx=find(refmap.summary.ScenarioType=="Seasonal" & refmap.summary.Method=="SW-MVK-ISODATA" & refmap.summary.AnnualRepCount==8);
assert(isscalar(idx) && isequal(mapping(:,1),refmap.assignedMedoidDOY(:,idx)));
writematrix([(1:365)' mapping],fullfile(cfg.val,'demand_mapping_busuan2.csv'));
end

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
