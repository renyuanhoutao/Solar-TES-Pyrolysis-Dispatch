function [summary,assignments] = holdout_SW_MVK_busuan()
% Within-year blocked holdout using training-set KPCA and pre-update kernel weights.
cfg=paper_paths(); home=cfg.out; root=cfg.root;
out=cfg.val;
ref=cfg.daily;
assert(isfolder(out) && isfile(ref));
weather=readmatrix(cfg.weather,'Range','A2:I8761');
d=datetime(2022,1,1)+days((0:364)');
assert(isequal(weather(:,1:4),[repelem([year(d),month(d),day(d)],24,1),repmat((0:23)',365,1)]));
assert(all(isfinite(weather),'all'));
names={'DNI','GHI','DHI','T2M','WS10M'};
for v=1:5, W.(names{v})=reshape(weather(:,4+v),24,365)'; end
opt=struct('embedDim',8,'maxOuterIter',10,'weightPower',1.0,'weightSmooth',.10,'useCouplingView',true);
opt.isodata=struct('maxIter',15,'minClusterSize',5,'splitStdFactor',1.2,'mergeDistFactor',.6);
season=1+floor(mod(month(d)-3,12)/3);
test=ismember(month(d),[1 4 7 10]) & day(d)>=15 & day(d)<=28;
assert(nnz(test)==56);
rng(42,'twister');
rep=zeros(365,1); trainingCount=rep; maxProjResidual=0;
for s=1:4
    tr=find(season==s & ~test); te=find(season==s & test);
    assert(numel(te)==14 && isempty(intersect(tr,te)));
    [joint,views]=build_views(W,names,tr,'SW-MVK-ISODATA',opt);
    [labels,~,Z,cent,wUsed]=sw_mvk_isodata(views,2,opt);
    [med,w]=pick_reps_by_medoids(labels,joint,tr,2);
    assert(numel(unique(labels))==2 && all(~test(med)));
    K=zeros(numel(tr)); Ko=zeros(numel(te),numel(tr));
    for v=1:6
        if v<=5
            a=W.(names{v})(tr,:); b=W.(names{v})(te,:);
        else
            a=buildCouplingView(W,names,tr);
            b=buildCouplingView(W,names,te);
        end
        assert(all(isfinite(a),'all') && all(isfinite(b),'all'));
        X=views{v}; Y=(b-mean(a,'all'))/std(a,0,'all');
        D2=max(0,pdist2(X,X,'squaredeuclidean'));
        h=median(sqrt(D2(triu(true(size(D2)),1))));
        if ~isfinite(h) || h<=0, h=1; end
        K=K+wUsed(v)*exp(-D2/(2*h^2));
        Ko=Ko+wUsed(v)*exp(-max(0,pdist2(Y,X,'squaredeuclidean'))/(2*h^2));
    end
    % Score matrix Z=U sqrt(Lambda). Apply U/sqrt(Lambda) to centered
    % holdout-vs-training kernels, using training means only.
    lam=sum(Z.^2,1); assert(min(lam)>1e-10);
    P=Z./lam;
    center=@(A) A-mean(A,2)-mean(K,1)+mean(K,'all');
    residual=max(abs(center(K)*P-Z),[],'all');
    assert(residual<1e-7);
    maxProjResidual=max(residual,maxProjResidual);
    L=assign_to_centroids(center(Ko)*P,cent);
    for j=1:2
        id=labels(tr==med(j)); members=te(L==id);
        rep(members)=med(j); trainingCount(members)=w(j);
    end
    fprintf('S%d: train %d, medoids %d / %d; holdout counts %d / %d.\n', ...
        s,numel(tr),med(1),med(2),nnz(rep(te)==med(1)),nnz(rep(te)==med(2)));
end
assert(all(rep(test)>0) && ~any(test(rep(test))) && all(season(test)==season(rep(test))));
% Access corrected daily outcomes for evaluation only, after freezing all assignments.
R=readtable(ref,'TextType','string','VariableNamingRule','preserve');
vars={'OperatingCost_CNY','NetOperatingCO2_t','CombinedCurtailment_kWhEq',...
    'GridPurchases_kWh','NaturalGasPurchases_kWh','PyrolysisHeat_kWhth'};
cases=["A";"B";"C";"D"];
Y=nan(365,6,4); valid=false(365,4);
for c=1:4
    sub=sortrows(R(R.Case==cases(c),:),'DOY');
    assert(isequal(sub.DOY,(1:365)'));
    Y(:,:,c)=sub{:,vars}; valid(:,c)=all(isfinite(sub{:,vars}),2) & sub.Status=="OPTIMAL";
end
t=find(test); shared=all(valid(t,:),2)&all(valid(rep(t),:),2);
assignments=table(d(t),t,season(t),rep(t),d(rep(t)),trainingCount(t),shared,...
    'VariableNames',{'Date','DOY','Season','TrainMedoidDOY','TrainMedoidDate','TrainingClusterSize','SharedABCD'});
u=t(shared); assert(~isempty(u));
actual=squeeze(sum(Y(u,:,:),1))'; projected=squeeze(sum(Y(rep(u),:,:),1))';
assert(all(isfinite([actual projected]),'all') && actual(1,6)==0 && projected(1,6)==0);
err=abs(projected-actual)./max(abs(actual),1e-9)*100;
summary=table([cases;"MeanABCD"],repmat(numel(t),5,1),repmat(numel(u),5,1),...
    'VariableNames',{'Case','HoldoutDates','PairedDates'});
for k=1:6
    summary.(['Reference_' vars{k}])=[actual(:,k);NaN];
    summary.(['Reconstruction_' vars{k}])=[projected(:,k);NaN];
    summary.(['ErrorPct_' vars{k}])=[err(:,k);mean(err(:,k))];
end
disp([err;mean(err,1)]);
fprintf('Shared %d dates. Max train projection residual %.3g.\n',numel(u),maxProjResidual);
writetable(summary,fullfile(out,'holdout_SW_MVK_errors_busuan.csv'));
writetable(assignments,fullfile(out,'holdout_SW_MVK_days_busuan.csv'));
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

function [idxC, wv, Emb, C, wUsed] = sw_mvk_isodata(Views, Ktarget, opts)
V=numel(Views); n=size(Views{1},1);
Kv=cell(V,1);
for v=1:V, Kv{v}=rbf_kernel(Views{v}); end
wv=ones(V,1)/V;

for it=1:opts.maxOuterIter
    wUsed=wv; % weights that generated this embedding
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
