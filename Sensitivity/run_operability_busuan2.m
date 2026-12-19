function [annual,daily] = run_operability_busuan2()
% Check minimum heat inputs, two-hour blocks and cascade duty limits.
cfg=paper_paths(); here=cfg.out;
root=cfg.out;
dst=cfg.sens;
out=fullfile(dst,["operability_daily_busuan2.csv","operability_annual_busuan2.csv", ...
    "operability_hourly_busuan2.csv","operability_busuan2.mat"]);
assert(~any(isfile(out)),'One or more output files already exist.');
td=cfg.ref;
archive=load(fullfile(dst,'pyro_ramp_busuan2.mat'),'dates','weights','runs','seasonal');
dates=archive.dates;weights=archive.weights;
f=load(td,'TD');
assert(isequal(dates,[f.TD.season.repDayDOY]) && isequal(weights,[f.TD.season.weightDays]) && sum(weights)==365);
deliv0=0; avg0=Inf; ideal=Inf;
for k=1:8
 b=archive.runs{k,1}; y=b.ts; a=b.params;
 avg0=min(avg0,mean(y.Q_pyro));
 eta=a.eta_ht2mt;
 deliv0=max(deliv0,max(eta*y.Q_HT2MT));
 % Daily closure implies total usable HT withdrawal <= eta_ch*eta_dis*input.
 % The hypothetical floor ceiling ignores cascade demand and within-day scheduling.
 ideal=min([ideal,a.Q_pyro_max_caseD/24,0.98*0.95*mean(min(y.CSP_toHT+y.CSP_dump,a.HT_ch_max))]);
end
winter=archive.runs{7,1}.params.Q_pyro_min_caseD/24;
names=["D";"RampC";"Ramp360";"FloorAvg";"FloorWinter";"UpperCheck";"Pair2h";"PairWinter";"DutyC";"Duty360"];
floors=[0 0 0 avg0 winter floor(ideal*100)/100 0 winter 0 0];
paired=ismember(names,["Pair2h" "PairWinter"]);
runs=cell(8,numel(names));rows={};hourly=table();
fprintf('Tests at %.8g, %.8g, %.8g kWth. Duty bound %.12g kWth.\n',avg0,winter,ideal,deliv0);
for k=1:8
 s=ceil(k/2); r=1+mod(k-1,2); doy=dates(k); w=weights(k);
 assert(f.TD.season(s).repDayDOY(r)==doy && f.TD.season(s).weightDays(r)==w)
 base=archive.runs{k,1}; opts=base.params;
 assert(abs(opts.eta_ht2mt-(0.985-0.015*(s==4)))<1e-9);
 for j=1:numel(names)
  rate=archive.seasonal(s);if j==10 || j==3,rate=360;elseif j==1,rate=Inf;end
  cap=Inf;if j>=9,cap=deliv0;end
  if j<=3
   x=archive.runs{k,j};
  else
   try
    evalc('x=IES_caseD_operation_busuan2(td,s,r,opts,rate,floors(j),paired(j),cap);');
   catch ex
    if ~contains(ex.message,'INFEASIBLE'),rethrow(ex);end
    rows(end+1,:)=[{names(j),doy,w,rate,floors(j),paired(j),cap,"NO_SOLUTION"} num2cell(nan(1,21))]; %#ok<AGROW>
    continue
   end
   assert(x.auditResidual<1e-4 && isequaln(opts,x.params) && isequaln(base.inputs,x.inputs))
  end
  assert(strcmp(x.status,'OPTIMAL'));
  runs{k,j}=x; y=x.ts; z=x.metrics; L=x.inputs;
  q=y.Q_pyro;dq=diff(q);eta=opts.eta_ht2mt;received=eta*y.Q_HT2MT;
  avail=y.CSP_toHT+y.CSP_dump;
  ht=diff(y.S_HT_cycle)-0.98*y.CSP_toHT+(q+y.Q_HT2MT)/0.95;
  mt=diff(y.S_MT_cycle)-0.98*y.RES_toMT-received+y.Q_cchp/0.95;
  res=max(abs([ht;mt;z.HT_terminal_gap;z.MT_terminal_gap;y.PV_used+y.WT_used+y.GridBuy-y.GridSell+y.CCHP_e-y.Elec_demand_total;...
   y.Heat_supply_total-L.P_h_load;y.Cool_supply_total-L.P_c_load;y.Gas_supply_total-L.P_g_load]));
  assert(max(received)<cap+1e-5 && min(q)>=floors(j)-1e-5 && max(abs(dq))<rate+1e-5 && res<1e-4);
  if paired(j),assert(max(abs(q(1:2:23)-q(2:2:24)))<1e-5);end
  if j>1,sg=x.solverGap;else,sg=NaN;end
  noSun=avail<1e-5; z0=q<1e-5;
  vals=[x.totalCost z.CO2_net z.CurtTotal+sum(y.CSP_dump) z.GridBuy z.NGBuy sum(q) sum(y.Q_cchp) z.Char_kg ...
        sum(y.Q_HT2MT) sum(received) sum(q(noSun)) nnz(noSun & ~z0) nnz(z0) min(q) max(q) max(dq) max(-dq) ...
        max(y.Q_HT2MT) max(received) res sg];
  rows(end+1,:)=[{names(j),doy,w,rate,floors(j),paired(j),cap,"OPTIMAL"} num2cell(vals)]; %#ok<AGROW>
  h=table(repmat(names(j),24,1),repmat(doy,24,1),repmat(w,24,1),(1:24)',avail,y.CSP_toHT,q,y.Q_HT2MT,received,y.S_HT,y.S_MT,y.Q_cchp,y.GridBuy,y.NGBuy,...
   'VariableNames',{'Test','DOY','Weight','Hour','CSPavailable','CSPcharge','Pyro','HTsent','MTreceived','HTend','MTend','CCHPHeat','GridBuy','GasBuy'});
  hourly=[hourly;h]; %#ok<AGROW>
 end
 fprintf('checked day %d\n',doy);
end
v={'Cost_CNY','NetCO2_t','CombinedCurt_kWhEq','GridBuy_kWh','NGBuy_kWh','PyroHeat_kWhth','CCHPheat_kWhth','Biochar_kg','HTsent_kWhth','MTreceived_kWhth','PyroNoSun_kWhth','NoSunCount','NearZeroCount','MinQ','MaxQ','MaxUp','MaxDown','PeakSent','PeakReceived','MaxResidual','MaxSolverGap'};
daily=cell2table(rows,'VariableNames',[{'Test','DOY','Weight','RampLimit','Floor','Paired','DutyCap','Status'} v]);
A=nan(numel(names),22);
for j=1:numel(names)
 t=daily(daily.Test==names(j),:);
 assert(height(t)==8 && sum(t.Weight)==365);
 A(j,1)=nnz(t.Status=="OPTIMAL");
 if A(j,1)==8
  A(j,2:end)=[t.Weight'*t{:,9:19} sum(t{:,20:21},1) min(t.MinQ) max(t{:,23:end},[],1)];
 end
end
annual=[table(names,'VariableNames',{'Test'}) array2table(A,'VariableNames',[{'Completed'} v])];
disp(annual(:,1:5))
assert(~any(isfile(out)))
save(out(4),'runs','daily','annual','hourly','deliv0','ideal','avg0','winter','-v7.3')
writetable(daily,out(1));writetable(annual,out(2));writetable(hourly,out(3));
end
