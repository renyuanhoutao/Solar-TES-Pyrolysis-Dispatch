function t=screen_spells_busuan3()
% Recheck clustering screens, calendar order (no year-end wrap) and mean-error convention.
% No optimization, refitting or changes to Fig. 8.
cfg=paper_paths(); here=cfg.out;root=cfg.root;
V=fullfile(cfg.val);
E=cfg.sens;
out=fullfile(E,["budget_checks_busuan3.csv","spell_dates_busuan3.csv","spell_reconstruction_busuan3.csv"]);
assert(~any(isfile(out)));
s=load(fullfile(V,'dispatch_validation_tables_fixed.mat'),'assignedMedoidDOY','isCommon');
a=load(fullfile(cfg.val,'chron_A_2022_daily_busuan.mat'),'hourly');
score=readtable(fullfile(V,'paper_dispatch_validation_all_methods_budget_summary_fixed.csv'),'TextType','string');
val=readtable(fullfile(V,'paper_dispatch_validation_full_case_table_fixed.csv'),'TextType','string');
r=readtable(fullfile(E,'coverage_low_events_busuan.csv'),'TextType','string');
cf=[mean(reshape(a.hourly.PV_avail,24,365))'/4200,mean(reshape(a.hourly.WT_avail,24,365))'/2800];
th=sort(cf,1);p20=th(73,:)+.8*(th(74,:)-th(73,:)); % linear quantile; zero-based index 0.20*364
assert(max(abs(p20-[r.PV_CF_P20(1),r.Wind_CF_P20(1)]))<1e-8);
low=all(cf<=p20,2);[beg,last]=limits(low);
assert(isequal(beg,day(datetime(r.Start),'dayofyear')) && isequal(last,day(datetime(r.End),'dayofyear')));
assert(sum(s.isCommon)>0 && all(s.isCommon(low)) && height(score)==24);
for i=1:height(score)
 q=score(i,:);k=val.ScenarioType==q.ScenarioType & val.Method==q.Method & val.AnnualRepCount==q.AnnualRepCount;
 v=val(k,:);assert(height(v)==4 && all(v.CommonDateCount==nnz(s.isCommon)));
 err=100*v{:,["CostErrorRel","CarbonErrorRel","CurtTotalAllErrorRel","GridBuyErrorRel","NGBuyErrorRel","QpyroErrorRel"]};
 assert(max(abs(mean(err,1)-100*q{1,5:10}))<1e-7);
 noP=v.CaseName=="Case A";assert(sum(noP)==1 && err(noP,6)==0);
 alt=mean(err(~noP,6));g=s.assignedMedoidDOY(:,i);
 assert(all(g>0 & g<=365));pred=low(g);[b,e]=limits(pred);
 nr=numel(b);longest=max([0;e-b+1]);
 row=[mean(err(:,6)),alt,max(mean(err,1)),max([mean(err(:,1:5),1),alt]),sum(pred),sum(pred & low),sum(pred & ~low),sum(~pred & low),nr,longest];
 t0(i,:)=row;
 if q.ScenarioType=="Seasonal" && q.Method=="SW-MVK-ISODATA" && q.AnnualRepCount==8
  days=table((1:365)',cf(:,1),cf(:,2),low,g,pred,logical(s.isCommon(:)),'VariableNames',{'DOY','PV_CF','Wind_CF','OriginalLow','Representative','ReplayedLow','Fig8Common'});
 end
end
t=[score(:,1:4) array2table(t0,'VariableNames',{'PyroAD','PyroBD','MaxMeanFig8','MaxMeanAlt','LowDays','Hits','Extra','Omitted','Runs','Longest'})];
i=find(last-beg+1==4);assert(numel(i)==2);
data=readtable(cfg.daily,'TextType','string');
data=sortrows(data(data.Case=="D",:),'DOY');assert(isequal(data.DOY,(1:365)'));
v=data{:,5:10};[b,e]=limits(days.ReplayedLow);
stats=[];
for j=i'
 d=beg(j):last(j);g=days.Representative(d);
 assert(all(g==2) && all(data.Status(d)=="OPTIMAL") && all(data.Status(g)=="OPTIMAL"));
 id=find(b<=d(1) & e>=d(end));assert(isscalar(id));
 original=sum(v(d,:)); rec=sum(v(g,:));stats=[stats;d(1) d(end) b(id) e(id) original rec 100*(rec./original-1)];
end
f=["Cost","Net","Curt","Grid","Gas","Pyro"];
metrics=array2table(stats,'VariableNames',["FirstDay","LastDay","ReplayStart","ReplayEnd","Original"+f,"Replay"+f,"BiasPct"+f]);
assert(~any(isfile(out)));writetable(t,out(1));writetable(days,out(2));writetable(metrics,out(3));
disp(t(t.AnnualRepCount==8,:));disp(metrics)
end
function [b,e]=limits(pred)
ch=diff([0;double(pred(:));0]);b=find(ch==1);e=find(ch==-1)-1;
end
