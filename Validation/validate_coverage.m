function validate_coverage()
% Recreate the load, resource and demand-view checks using the calendar run.
p=paper_paths(); w=readmatrix(p.weather,'Range','A2:I8761');
loadA=load(fullfile(p.val,'chron_A_2022_daily_busuan.mat'),'hourly'); a=loadA.hourly;
v=load(fullfile(p.val,'dispatch_validation_tables_fixed.mat'));
i=find(v.summary.ScenarioType=="Seasonal" & v.summary.Method=="SW-MVK-ISODATA");
assert(isequal(v.summary.AnnualRepCount(i),[4;8;12]))
map=v.assignedMedoidDOY(:,i); rep=map(:,2); common=v.isCommon;
t=datetime(2022,1,1)+hours((0:8759)'); d=day(t,'dayofyear'); season=1+floor(mod(month(t)-3,12)/3);
X=table(d,hour(t),season,'VariableNames',{'DOY','WeatherHour','SeasonID'});
X=[X array2table([w(:,5:9),a.E_load,a.H_load,a.C_load,a.G_load],'VariableNames',...
    {'DNI','GHI','DHI','T2M','WS10M','Electricity','Heat','Cooling','Gas'})];
writetable(X,fullfile(p.val,'hourly_inputs.csv'));
compare_demand_views_busuan2;
arms=readmatrix(fullfile(p.val,'demand_mapping_busuan2.csv')); arms=arms(:,2:3);
assert(isequal(rep,arms(:,1)))
hold=reshape([a.E_load,a.H_load,a.C_load,a.G_load],[24,365,4]);
q=readtable(p.daily,'TextType','string');
data=nan(365,4,6);
for c=1:4
    z=sortrows(q(q.Case==string(char('A'+c-1)),:),'DOY');
    data(:,c,:)=reshape(z{:,5:10},365,1,6);
end
L=[]; E=[];
for arm=1:2
    g=arms(:,arm);
    for k=1:4
        raw=hold(:,:,k); pred=raw(:,g);
        L(end+1,:)=[arm,k,sum(raw,'all')/1000,sum(pred,'all')/1000,100*(sum(pred,'all')/sum(raw,'all')-1),...
          max(raw,[],'all'),max(pred,[],'all'),100*max(pred,[],'all')/max(raw,[],'all'),100*sum(abs(pred-raw),'all')/sum(raw,'all')]; %#ok<AGROW>
    end
    for take={common,v.referenceAvailable}
        mask=take{1}; obs=squeeze(sum(data(mask,:,:),1)); modl=squeeze(sum(data(g(mask),:,:),1));
        assert(all(isfinite(modl),'all'))
        errorpct=100*abs(modl./obs-1);
        assert(obs(1,6)==0 && modl(1,6)==0)
        for k=1:6
            E(end+1,:)=[arm,sum(mask),k,mean(errorpct(:,k),'omitnan'),100*(modl(4,k)/obs(4,k)-1)]; %#ok<AGROW>
        end
    end
end
T=array2table(L,'VariableNames',{'Arm','Load','Reference_MWh','Reconstruction_MWh','SignedPct','FullPeak_kW','RepresentativePeak_kW','PeakCapturedPct','WAPE'});
labels=["Electricity","Heating","Cooling","Gas"]; T.LoadName=reshape(labels(T.Load),[],1);
writetable(T,fullfile(p.val,'load_coverage.csv'));
T=array2table(E,'VariableNames',{'Arm','Days','Metric','MeanAbsoluteErrorPct','SignedDerrorPct'});
T.Name=reshape(string(v.metricOrder(T.Metric)),[],1);
writetable(T,fullfile(p.val,'load_dispatch.csv'));
cf=[mean(reshape(a.PV_avail,24,365))'/4200,mean(reshape(a.WT_avail,24,365))'/2800];
p20=quant(cf,.2); low=all(cf<=p20,2);
peak=max(hold(:,:,2),[],1)'; dni=sum(reshape(w(:,5),24,365),1)';
sets=[common, common & low, common & peak>=quant(peak,.95), common & dni<=quant(dni,.20)];
b=find(diff([false;low])==1); h=find(diff([low;false])==-1);
ev=table((1:numel(b))',v.dates(b),v.dates(h),h-b+1,'VariableNames',{'Episode','Start','End','DurationDays'});
ev.Start.Format='yyyy-MM-dd';ev.End.Format='yyyy-MM-dd';
ev.PV_CF_P20=repmat(p20(1),height(ev),1); ev.Wind_CF_P20=repmat(p20(2),height(ev),1);
ev.DOYAssigned=strings(height(ev),1);
for j=1:height(ev)
    ev.DOYAssigned(j)=join(string(rep(b(j):h(j)))'," ");
end
writetable(ev,fullfile(p.sens,'coverage_low_events_busuan.csv'))
rows=[]; names=["Common","LowWindPV","HeatP95","LowDNI"];
for j=1:4
    mask=sets(:,j); indices=[(1:365)' map]; obs=squeeze(sum(data(mask,:,:),1));
    for k=1:4
        actual=squeeze(sum(data(indices(mask,k),:,:),1));
        rows(end+1,:)=[j nnz(mask) 4*(k-1) 100*(1-actual(4,1:2)./actual(1,1:2)) actual(4,:) 100*(actual(4,:)./obs(4,:)-1)]; %#ok<AGROW>
    end
end
T=array2table(rows,'VariableNames',[{'Subset','Days','Budget','CostReductionPct','NetReductionPct'},v.metricOrder,strcat('SignedPct_',v.metricOrder)]);
T.Name=reshape(names(T.Subset),[],1);
writetable(T,fullfile(p.val,'subsets.csv'))
end

function q=quant(x,p)
x=sort(x,1); a=1+p*(size(x,1)-1);
q=x(floor(a),:)+(a-floor(a))*(x(ceil(a),:)-x(floor(a),:));
end
