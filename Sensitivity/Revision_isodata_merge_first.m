function [idx,C] = Revision_isodata_merge_first(X, Ktarget, p)
% One-operation-order comparator. The original merge block precedes its split block.
% Split dispersion is evaluated after the merge; quota enforcement and stopping rule are unchanged.
n=size(X,1);
K=min(Ktarget,n);
[idx,C]=kmeans(X,K,'Replicates',20,'MaxIter',500,'Display','off');

for it=1:p.maxIter
    didChange=false;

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
