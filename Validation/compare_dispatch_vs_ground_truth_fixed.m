function data = compare_dispatch_vs_ground_truth_fixed(doExport)
% Aggregate daily solutions on the dates shared by all 24 candidates. Errors are fractions.
if nargin<1, doExport=true; end

cfg=paper_paths();out=cfg.val;here=cfg.td;
readCSV=@(p)readtable(p,'TextType','string','VariableNamingRule','preserve');
kinds=["Seasonal";"Yearly"]; methods=["K-means","ISODATA","K-I-ISODATA","SW-MVK-ISODATA"];
n=repelem([4;8;12],8); type=repmat(kinds,12,1); meth=repmat(repelem(methods',2),3,1);
budget="Krep="+string(n/4);budget(type=="Yearly")="Ktotal="+string(n(type=="Yearly"));
T=table(type,meth,budget,n,'VariableNames',{'ScenarioType','Method','BudgetLabel','AnnualRepCount'});
[ok,m]=ismember(T.Method,methods);
assert(all(ok) && height(unique(T))==24 && height(T)==24);
[~,ix]=sortrows([T.AnnualRepCount,m,double(T.ScenarioType=="Yearly")]);
T=T(ix,:); m=m(ix);
keys=["K_MEANS","ISODATA","K_I_ISODATA","SW_MVK_ISODATA"];
metrics={'OperatingCost_CNY','NetOperatingCO2_t','CombinedCurtailment_kWhEq', ...
    'GridPurchases_kWh','NaturalGasPurchases_kWh','PyrolysisHeat_kWhth'};
cases=["A";"B";"C";"D"];
R=readCSV(cfg.daily);
assert(height(R)==1460 && height(unique(R(:,{'DOY','Case'})))==1460);
daily=nan(365,4,6); solved=false(365,4);
for c=1:4
    rc=sortrows(R(R.Case==cases(c),:),'DOY');
    assert(isequal(rc.DOY,(1:365)'));
    ok=rc.Status=="OPTIMAL" & all(isfinite(rc{:,metrics}),2);
    assert(max(abs(rc.CombinedCurtailment_kWhEq(ok)-rc.CSPdump_kWhth(ok) ...
        -rc.RenewableElectricCurt_kWh(ok)))<1e-6);
    assert(max(abs(rc.NetOperatingCO2_t(ok)-rc.GrossOperatingCO2_t(ok) ...
        +rc.BiocharDeductionCO2_t(ok)))<1e-7);
    daily(ok,c,:)=reshape(rc{ok,metrics},[],1,6);
    solved(:,c)=ok;
end

% Check the source daily matrices with the same variable and day order.
raw=readmatrix(cfg.weather,'Range','A2:I8761');
dates=datetime(2022,1,1)+days((0:364)');
assert(isequal(raw(:,1:4),[repelem([year(dates),month(dates),day(dates)],24,1), ...
    repmat((0:23)',365,1)]) && all(isfinite(raw),'all'));
weather=permute(reshape(raw(:,5:9),24,365,5),[2 1 3]);
season=1+floor(mod(month(dates)-3,12)/3);
tags={'DNI','GHI','DHI','T2M','WS10M'};
map=zeros(365,height(T)); src=strings(height(T),1);
rep=cell(height(T),1); occ=rep;
for i=1:height(T)
    k=T.AnnualRepCount(i);
    isYear=T.ScenarioType(i)=="Yearly";
    if isYear, suffix="Yearly_Ktotal"+k; else, suffix="Krep"+(k/4); end
    f=dir(fullfile(here,"TD_"+keys(m(i))+"_"+suffix+".mat"));
    assert(isscalar(f),'Expected one generated TD file per scheme.');
    src(i)=string(f.name);
    obj=load(fullfile(here,f.name),'TD'); td=obj.TD;
    if isYear, parts=td.year; else, parts=td.season; end
    for s=1:numel(parts)
        if isYear, idx=(1:365)'; else, idx=find(season==s); end
        part=parts(s);
        d=double(part.repDayDOY(:)); w=double(part.weightDays(:));
        assert(numel(d)==numel(unique(d)) && sum(w)==numel(idx) && all(ismember(d,idx)));
        X=zeros(numel(idx),120);
        for v=1:5
            Z=weather(idx,:,v);
            X(:,(v-1)*24+(1:24))=(Z-mean(Z,'all'))/std(Z,0,'all');
            for j=1:numel(d)
                z=part.ts(j).(tags{v});
                assert(max(abs(z(:)'-weather(d(j),:,v)))<1e-9, ...
                    'Representative weather differs from the daily reference.');
            end
        end
        labels=part.idxC(:);
        % Cluster IDs are not necessarily in descending weight order.
        [~,where]=ismember(d,idx);
        labelOfRep=labels(where);
        assert(numel(unique(labelOfRep))==numel(d));
        for j=1:numel(d)
            member=labels==labelOfRep(j);
            assert(nnz(member)==w(j),'Weight mismatch in %s',f.name);
            block=X(member,:); daysOfCluster=idx(member);
            [~,med]=min(sum((block-mean(block,1)).^2,2));
            assert(daysOfCluster(med)==d(j),'Medoid mismatch in %s',f.name);
            map(daysOfCluster,i)=d(j);
        end
        rep{i}=[rep{i};d]; occ{i}=[occ{i};w];
    end
    assert(numel(rep{i})==k && all(map(:,i)>0));
end
assert(sum(T.AnnualRepCount)==192);
refOK=all(solved,2);
pairOK=reshape(refOK(map(:)),size(map));
common=refOK & all(pairOK,2);
sw=find(T.Method=="SW-MVK-ISODATA" & T.ScenarioType=="Seasonal");
subset=refOK & all(pairOK(:,sw),2);
% Exact same dates enter the reference and all 24 reconstructions.
% The original nominal day budgets are retained even where a weight is zero.
reference=squeeze(sum(daily(common,:,:),1));
rebuild=zeros(4,6,height(T)); err=rebuild;
weights=cell(height(T),1); active=zeros(height(T),1);
for i=1:height(T)
    w=accumarray(map(common,i),1,[365,1]); d=rep{i}; used=w(d)>0;
    assert(sum(w(d))==nnz(common) && all(refOK(d(used))));
    active(i)=nnz(used);
    weights{i}=table(repmat(i,numel(d),1),d,occ{i},w(d),repmat(src(i),numel(d),1), ...
        'VariableNames',{'FigureRow','MedoidDOY','OriginalWeightDays','CommonWeightDays','SourceMAT'});
    val=squeeze(sum(daily(d(used),:,:).*w(d(used)),1));
    direct=squeeze(sum(daily(map(common,i),:,:),1));
    assert(max(abs(val-direct),[],'all')<1e-6 && all(isfinite(val),'all'));
    assert(reference(1,6)==0 && val(1,6)==0);
    rebuild(:,:,i)=val;
    err(:,:,i)=abs(val-reference)./max(abs(reference),1e-9);
end
vars={'CostErrorRel','CarbonErrorRel','CurtTotalAllErrorRel', ...
    'GridBuyErrorRel','NGBuyErrorRel','QpyroErrorRel'};
means=squeeze(mean(err,1))';
assert(all(isfinite(means),'all'));
summary=[T array2table(means,'VariableNames',strcat('Mean',vars))];
summary.CommonDateCount=repmat(nnz(common),height(T),1);
summary.PositiveWeightRepCount=active;
ci=repelem((1:height(T))',4);
byCase=T(ci,:); byCase.CaseName=repmat("Case "+cases,height(T),1);
byCase=[byCase array2table(reshape(permute(err,[1 3 2]),[],6),'VariableNames',vars)];
byCase.CommonDateCount=summary.CommonDateCount(ci);
weights=vertcat(weights{:});
data=struct('summary',summary,'byCase',byCase,'weights',weights,'metricOrder',{metrics}, ...
    'cases',cases,'dates',dates,'isCommon',common,'referenceAvailable',refOK, ...
    'medoidAvailable',pairOK,'assignedMedoidDOY',map,'reference',reference, ...
    'reconstructed',rebuild,'dateCountsBySeason',accumarray(season(common),1), ...
    'note',"Relative errors are fractions. Rows match Fig. 8. Case A pyrolysis is zero in both totals and its error is set to zero. Common-date totals are not full-year estimates.");
fprintf('Verified 24 schemes, %d original weights, %d common dates, %d zero weights.\n', ...
    height(weights),nnz(common),nnz(weights.CommonWeightDays==0));
if doExport
    writetable(summary,fullfile(out,'paper_dispatch_validation_all_methods_budget_summary_fixed.csv'));
    writetable(byCase,fullfile(out,'paper_dispatch_validation_full_case_table_fixed.csv'));
    writetable(weights,fullfile(out,'dispatch_validation_weights_fixed.csv'));
    save(fullfile(out,'dispatch_validation_tables_fixed.mat'),'-struct','data','-v7');
end
end
