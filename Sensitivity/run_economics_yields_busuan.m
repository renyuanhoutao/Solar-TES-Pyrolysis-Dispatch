function [summary, annual, audit] = run_economics_yields_busuan(writeOutputs)
% OAT economic and equivalent-product sensitivity, corrected 8-day model.
% The four cases are re-solved for each perturbation, B first before C/D.
% Daily reported fees have zero floor and scale with the specified carbon
% price, while the optimizer retains its linear carbon term. No changes to
% the underlying models, original schedules or archives.
if nargin<1, writeOutputs=true; end
cfg=paper_paths(); here=cfg.out;
root=cfg.root;
dest=cfg.sens;
td=cfg.ref;
names=["Economics_Yields_D_vs_A_busuan.csv","Economics_Yields_Annual_busuan.csv","Economics_Yields_DailyAudit_busuan.csv"];
if writeOutputs, assert(~any(isfile(fullfile(dest,names))),'Refusing to overwrite any existing results.'); end
source=readtable(fullfile(dest,'representative_days.csv'),'TextType','string');
source=source(source.Series=="Corrected",:);
assert(height(source)==32 && all(source.Status=="OPTIMAL"));
q=load(td,'TD');
base=struct('price_e_buy',0.62,'price_g_buy',0.32,'price_feedstock',1, ...
   'price_char',1.35,'price_liq',0.55,'price_co2_lin',60, ...
   'char_yield_kg',0.12,'liq_yield_kg',0.10,'gas_yield_kWh',0.22,'char_seq_tkg',0.0015);
params=string(fieldnames(base));
pnames=["baseline";repelem(params(1:9),2); "price_char";"price_char";"char_seq_tkg";"char_seq_tkg"];
mult=[1;repmat([0.8;1.2],9,1);0.5;0;0.5;0];
cases=["A","B","C","D"];
drows=cell(numel(mult)*32,1); n=0;
for i=1:numel(mult)
   p=pnames(i);
   options=struct('saveResult',false,'makeFig',false,'verbose',false);
   v=1;
   if i>1
       v=base.(p)*mult(i); options.(p)=v;
   end
   rate=1;
   if p=="price_co2_lin", rate=mult(i); end
   fprintf('Re-optimizing %s x %.2f (%d of %d)\n',p,mult(i),i,numel(mult));
   for s=1:4
       for r=1:2
           w=q.TD.season(s).weightDays(r);
           day=q.TD.season(s).repDayDOY(r);
           try
               evalc('z=run_season_4cases_v30_fixed(td,s,r,here,''econ_busuan'',options);');
           catch exc
               error('Solver failure for %s x %g, S%d R%d. %s',p,mult(i),s,r,exc.message);
           end
           assert(w==z.meta.weightDays);
           for c=1:4
               o=z.("out"+cases(c));
               assert(strcmp(o.status,'OPTIMAL'),'No optimal solution returned');
               f=o.params; m=o.metrics; h=o.ts;
               for j=1:numel(params)
                   param=params(j); check=base.(param);
                   if p==param, check=v; end
                   assert(abs(f.(param)-check)<1e-10);
               end
               if c==3, assert(isequal(f.q_pyro_base_profile,z.outB.ts.Q_pyro(:))); end
               if c==4, assert(isequal(f.q_pyro_base_profile_D,z.outB.ts.Q_pyro(:))); end
               er=h.PV_used+h.WT_used+h.CCHP_e+h.GridBuy-h.GridSell-h.Elec_demand_total;
               res=[max(abs(er)),max(abs(h.Heat_supply_total-o.inputs.P_h_load)), ...
                   max(abs(h.Cool_supply_total-o.inputs.P_c_load)), ...
                   max(abs(h.Gas_supply_total-o.inputs.P_g_load))];
               if c==4, gap=max(abs([m.HT_terminal_gap,m.MT_terminal_gap]));
               else, gap=abs(m.TES_terminal_gap); end
               assert(max([gap,res])<1e-4 && max(abs([m.NGSell m.GridSell]))<1e-5);
               net=m.CO2_net; gross=m.CO2_gross;
               assert(abs(gross-0.00072*m.GridBuy-0.000202*m.NGBuy)<1e-8);
               assert(abs(net-gross+f.char_seq_tkg*m.Char_kg)<1e-8);
               assert(abs(m.Gas_kWh-f.gas_yield_kWh*m.Qpyro)<1e-7);
               assert(abs(m.Char_kg-f.char_yield_kg*m.Qpyro)<1e-7);
               assert(abs(m.Liquid_kg-f.liq_yield_kg*m.Qpyro)<1e-7);
               standard=60*min(max(net,0),20)+90*min(max(net-20,0),20)+120*max(net-40,0);
               assert(abs(standard-m.CarbonFee)<1e-7);
               fee=rate*standard;
               reported=o.totalCost-standard+fee;
               curt=m.CurtTotal+sum(h.CSP_dump);
               check=f.price_e_buy*m.GridBuy+f.price_g_buy*m.NGBuy+0.05*curt+ ...
                   0.01*m.Qcchp+0.015*m.Qpyro+(f.price_feedstock-f.price_char)*m.Char_kg ...
                   -f.price_liq*m.Liquid_kg+fee;
               assert(abs(check-reported)<1e-5,'Operating cost does not reconcile');
               bonus=0;
               if s==4, bonus=(0.02+0.02*(c==4))*m.CCHP_e_total; end
               assert(abs(reported-fee+f.price_co2_lin*net-bonus-o.obj)<1e-4, ...
                   'Linear objective does not reconcile');
               if i==1
                   b=source(source.Season==s & source.Rep==r & source.Case==cases(c),:);
                   assert(height(b)==1 && b.WeightDays==w);
                   assert(max(abs([b.Cost_CNY-reported, b.NetCO2_t-net,b.CombinedCurt_kWhEq-curt, ...
                       b.GridBuy_kWh-m.GridBuy,b.NGBuy_kWh-m.NGBuy,b.PyroHeat_kWhth-m.Qpyro]))<1e-4, ...
                       'Re-solved baseline differs from corrected archive.');
               end
               row=struct('ScenarioID',i,'Parameter',p,'Factor',mult(i),'TestValue',v,'Case',cases(c), ...
                  'Season',s,'Rep',r,'DOY',day,'WeightDays',w,'Status',string(o.status), ...
                  'Cost_CNY',reported,'NetCO2_t',net,'GrossCO2_t',gross,'Credit_t',gross-net, ...
                  'Curtail_kWhEq',curt,'Grid_kWh',m.GridBuy,'GasBuy_kWh',m.NGBuy, ...
                  'Pyrolysis_kWhth',m.Qpyro,'CCHPHeat_kWhth',m.Qcchp,'Char_kg',m.Char_kg, ...
                  'Liquid_kg',m.Liquid_kg,'PyroGas_kWh',m.Gas_kWh,'CarbonFee_CNY',fee, ...
                  'Objective_CNY',o.obj,'WinterBonus_CNY',bonus,'FeedstockProxy_CNY',m.RawFeedCost, ...
                  'BiocharRevenue_CNY',m.CharRevenue,'LiquidRevenue_CNY',m.LiquidRevenue, ...
                  'MaxBalResidual_kW',max(res),'TerminalGap_kWhth',gap);
               n=n+1; drows{n}=row;
           end
       end
   end
end
audit=struct2table(vertcat(drows{:}));
idcols=audit.Properties.VariableNames(1:5);
outputs=audit.Properties.VariableNames(11:end-2);
A=cell(numel(mult),1); S=A;
for i=1:numel(mult)
    rows=audit(audit.ScenarioID==i,:);
    a=rows(1:4,idcols);
    for c=1:4
        data=rows(rows.Case==cases(c),:);
        assert(height(data)==8 && sum(data.WeightDays)==365);
        Y(c,:)=data.WeightDays'*data{:,outputs}; %#ok<AGROW>
    end
    a=[a,array2table(Y,'VariableNames',outputs)];
    assert(max(abs(a.GasBuy_kWh+a.PyroGas_kWh-a.GasBuy_kWh(1)))<1e-3);
    A{i}=a;
    u=a(4,1:4);
    u.CostA_CNY=a.Cost_CNY(1);
    u.CostD_CNY=a.Cost_CNY(4);
    u.NetA_t=a.NetCO2_t(1);
    u.NetD_t=a.NetCO2_t(4);
    u.CurtA_GWhEq=a.Curtail_kWhEq(1)/1e6;
    u.CurtD_GWhEq=a.Curtail_kWhEq(4)/1e6;
    u.CostSaving_pct=100*(1-u.CostD_CNY/u.CostA_CNY);
    u.NetReduction_pct=100*(1-u.NetD_t/u.NetA_t);
    u.CurtReduction_pct=100*(1-u.CurtD_GWhEq/u.CurtA_GWhEq);
    u.GrossReduction_pct=100*(1-a.GrossCO2_t(4)/a.GrossCO2_t(1));
    u.GasD_GWh=a.GasBuy_kWh(4)/1e6;
    u.GasSubstitutedD_GWh=a.PyroGas_kWh(4)/1e6;
    u.PyroD_GWhth=a.Pyrolysis_kWhth(4)/1e6;
    u.CharD_t=a.Char_kg(4)/1e3;
    u.LiquidD_t=a.Liquid_kg(4)/1e3;
    u.AnnualHeadroom_DvsC_CNY=a.Cost_CNY(3)-a.Cost_CNY(4);
    u.AnnualHeadroom_DvsA_CNY=a.Cost_CNY(1)-a.Cost_CNY(4);
    S{i}=u;
end
annual=vertcat(A{:}); summary=vertcat(S{:});
assert(height(audit)==736 && height(annual)==92 && height(summary)==23);
if writeOutputs
   writetable(summary,fullfile(dest,names(1)));
   writetable(annual,fullfile(dest,names(2)));
   writetable(audit,fullfile(dest,names(3)));
end
fprintf('All %d optimal cases checked. Max balance residual %.5g kW, max SOC gap %.5g kWhth.\n', ...
  height(audit),max(audit.MaxBalResidual_kW),max(audit.TerminalGap_kWhth));
end
