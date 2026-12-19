function T=run_resource_constraints_busuan()
% Vary capacity, process limits, renewable supply and loads on the same eight days.
cfg=paper_paths(); here=cfg.out;
folder=cfg.out;
dest=cfg.sens;
TD=cfg.ref;
assert(isfile(TD));
name=["base","storage","storage","throughput","throughput","specificHeat","specificHeat","PVwind","PVwind","loads","loads"];
scale=[1 .8 1.2 .8 .9 .9 1.1 .9 1.1 .95 1.05];
rows={}; m=0;
for s=1:4
 for r=1:2
  f=fullfile(cfg.base,sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d_fixed.mat',s,r));
  a=load(f,'RES'); b=a.RES; w=b.meta.weightDays;
  for j=1:numel(scale)
   k=scale(j); key=name(j); p=b.outD.params;
   p.saveResult=false;p.makeFig=false;p.verbose=false;
   p.q_pyro_base_profile_D=b.outB.ts.Q_pyro(:);
   x=b.outD; xa=b.outA;
   switch key
    case "storage"
     p.HT_cap=p.HT_cap*k; p.MT_cap=p.MT_cap*k;
    case "throughput"
     p.Q_pyro_max_caseD=k*p.Q_pyro_max_caseD;
    case "specificHeat"
     % Hold outputs per unit processed constant, change kWhth per unit.
     % Thermal operating limits stay in units of heat, not biomass mass.
     p.char_yield_kg=p.char_yield_kg/k; p.liq_yield_kg=p.liq_yield_kg/k;
     p.gas_yield_kWh=p.gas_yield_kWh/k;
    case "PVwind"
     p.PV_max=k*p.PV_max; p.WT_max=k*p.WT_max;
    case "loads"
     L=b.outD.inputs; p.load_interface_mode='manual_profile';
     p.manual_load_profile=struct('P_e',k*L.P_e_load,'P_h',k*L.P_h_load,'P_c',k*L.P_c_load,'P_g',k*L.P_g_load);
   end
   if key=="PVwind" || key=="loads"
    evalc('xa=IES_caseABC_singleTES_v22_fixed(TD,s,r,''A'',p);');
    evalc('xb=IES_caseABC_singleTES_v22_fixed(TD,s,r,''B'',p);');
    p.q_pyro_base_profile_D=xb.ts.Q_pyro(:);
   end
   if j~=1,evalc('x=IES_caseD_dualTES_v22_fixed(TD,s,r,p);');end
   if key=="loads"
    assert(max(abs(x.inputs.P_e_load-k*b.outD.inputs.P_e_load))<1e-6);
    assert(max(abs(xa.inputs.P_c_load-k*b.outA.inputs.P_c_load))<1e-6);
   end
   M=x.metrics; z=x.ts;
   gap=max(abs([z.PV_used+z.WT_used+z.GridBuy-z.GridSell+z.CCHP_e-z.Elec_demand_total; ...
      z.Heat_supply_total-x.inputs.P_h_load(:);z.Cool_supply_total-x.inputs.P_c_load(:); ...
      z.Gas_supply_total-x.inputs.P_g_load(:);M.HT_terminal_gap;M.MT_terminal_gap]));
   assert(strcmpi(x.status,'OPTIMAL') && strcmpi(xa.status,'OPTIMAL') && gap<1e-3);
   m=m+1;
   rows(m,:)={key,k,s,r,w,x.totalCost,M.CO2_net,M.CurtTotal+sum(z.CSP_dump), ...
    M.Qpyro,M.Qcchp,M.NGBuy,M.Char_kg,M.HTtoMT,xa.totalCost,xa.metrics.CO2_net, ...
    xa.metrics.CurtTotal+sum(xa.ts.CSP_dump),gap};
  end
  fprintf('Verified S%d R%d, %d rows.\n',s,r,m);
 end
end
T=cell2table(rows,'VariableNames',{'Factor','Multiplier','Season','Rep','Weight','Cost','NetCO2','Curt','Qpyro','Qcchp','NGBuy','CharKg','Cascade','A_Cost','A_NetCO2','A_Curt','MaxGap'});
annual=zeros(numel(scale),12);
for j=1:numel(scale)
 id=T.Factor==name(j) & T.Multiplier==scale(j);
 assert(nnz(id)==8 && sum(T.Weight(id))==365);
 annual(j,:)=[T.Weight(id)'*T{id,6:16} max(T.MaxGap(id))];
end
Z=[table(name',scale','VariableNames',{'Factor','Multiplier'}),array2table(annual,'VariableNames',T.Properties.VariableNames(6:17))];
baselineAnnual=readtable(fullfile(cfg.base,'annual.csv'),'TextType','string');
assert(abs(Z.Cost(1)-baselineAnnual.Cost_CNY(baselineAnnual.Case=="D"))<.1);
writetable(T,fullfile(dest,'resource_constraints_daily_busuan.csv'));
writetable(Z,fullfile(dest,'resource_constraints_annual_busuan.csv'));
disp(Z(:,1:6));
end
