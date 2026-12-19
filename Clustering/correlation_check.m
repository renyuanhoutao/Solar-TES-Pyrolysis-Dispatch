function correlation_check()
% Leave one observation out of each 24-hour Pearson pair. This is a diagnostic only.
p=paper_paths(); r=readmatrix(p.weather,'Range','E2:I8761');
w=reshape(r,24,365,5); sd=squeeze(std(w,0,1));
low=false(365,5);
for j=1:5
    [~,idx]=sort(sd(:,j),'ascend'); low(idx(1:18),j)=true;
end
[ii,jj]=find(triu(true(5),1)); flagged=low(:,ii) | low(:,jj);
delta=nan(365,10,24); ix=sub2ind([5,5],ii,jj);
for d=1:365
    x=squeeze(w(:,d,:)); base=corr(x,'Rows','pairwise');
    for h=1:24
        u=corr(x((1:24)~=h,:),'Rows','pairwise');
        delta(d,:,h)=abs(base(ix)-u(ix))';
    end
end
A=zeros(3,6); keep={true(size(flagged)),flagged,~flagged};
for i=1:3
    mask=keep{i}; changes=delta(repmat(mask,1,1,24));
    z=sort(changes(isfinite(changes)));k=1+0.95*(numel(z)-1);
    q=z(floor(k))+(k-floor(k))*(z(ceil(k))-z(floor(k)));
    A(i,:)=[nnz(mask),numel(changes),sum(~isfinite(changes)),median(z),q,max(z)];
end
t=[table(["All";"LowSD";"Others"],'VariableNames',{'Set'}),array2table(A,'VariableNames',...
{'Npairs','Ndeletions','Undefined','MedianAbsChange','P95AbsChange','MaxAbsChange'})];
writetable(t,fullfile(p.sens,'correlation_check_busuan2.csv'));
end
