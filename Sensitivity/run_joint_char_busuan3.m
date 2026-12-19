function [summary,annual,audit] = run_joint_char_busuan3()
% Reoptimize all four cases under joint biochar price and credit changes.
cfg=paper_paths(); here=cfg.out;
root=cfg.root;
bdir=cfg.out;
dest=cfg.sens;
td=cfg.ref;
out=fullfile(dest,["joint_char_summary_busuan3.csv","joint_char_annual_busuan3.csv", ...
    "joint_char_daily_busuan3.csv","joint_char_runs_busuan3.mat"]);
assert(isfolder(dest) && ~any(isfile(out)),'Refusing to overwrite an existing result');
econ=cfg.sens;
source=readtable(fullfile(econ,'representative_days.csv'),'TextType','string');
source=source(source.Series=="Corrected",:);
assert(height(source)==32 && all(source.Status=="OPTIMAL"));
q=load(td,'TD');
base=struct('price_e_buy',0.62,'price_g_buy',0.32,'price_feedstock',1, ...
   'price_char',1.35,'price_liq',0.55,'price_co2_lin',60, ...
   'char_yield_kg',0.12,'liq_yield_kg',0.10,'gas_yield_kWh',0.22,'char_seq_tkg',0.0015);
params=string(fieldnames(base));

tags=["Baseline","NoCreditHalfPrice","NoCreditZeroPrice"];
prices=[1.35 .675 0];
credits=[0.0015 0 0]; % t CO2 / kg biochar
cases=["A","B","C","D"];
drows=cell(numel(tags)*32,1); n=0;
runs=cell(2,8);
for i=1:numel(tags)
   options=struct('saveResult',false,'makeFig',false,'verbose',false, ...
       'price_char',prices(i),'char_seq_tkg',credits(i));
   expected=base; expected.price_char=prices(i); expected.char_seq_tkg=credits(i);
   for s=1:4
       for r=1:2
           w=q.TD.season(s).weightDays(r);
           day=q.TD.season(s).repDayDOY(r);
           idx=2*(s-1)+r;
           f0=fullfile(cfg.base, ...
               sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d_fixed.mat',s,r));
           ref=load(f0,'RES');
           if i==1
               z=ref.RES;
           else
               fprintf('Reoptimizing %s, S%d R%d (day %d, weight %d)\n',tags(i),s,r,day,w);
               evalc('z=run_season_4cases_v30_fixed(td,s,r,here,''joint_char_busuan3'',options);');
               runs{i-1,idx}=z;
           end
           assert(z.meta.seasonID==s && z.meta.repID==r && w==z.meta.weightDays);
           for c=1:4
               o=z.("out"+cases(c));
               prev=ref.RES.("out"+cases(c));
               assert(strcmp(o.status,'OPTIMAL'),'No optimal solution returned');
               f=o.params; m=o.metrics; h=o.ts;
               assert(isequaln(o.inputs,prev.inputs),'Weather or load differs from archived input');
               for j=1:numel(params)
                   key=params(j); assert(abs(f.(key)-expected.(key))<1e-10);
               end
               % The two stress settings and B references are allowed to vary.
               ignored={'price_char','char_seq_tkg','saveResult','makeFig','verbose', ...
                    'q_pyro_base_profile','q_pyro_base_profile_D'};
               assert(isequaln(rmfield(f,ignored),rmfield(prev.params,ignored)), ...
                    'Unexpected difference in operating parameters');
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
               fee=standard;
               reported=o.totalCost;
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

               assert(abs(m.RawFeedCost-f.price_feedstock*m.Char_kg)<1e-7);
               assert(abs(m.CharRevenue-prices(i)*m.Char_kg)<1e-7);
               assert(abs(m.LiquidRevenue-f.price_liq*m.Liquid_kg)<1e-7);
               if i>1, assert(abs(net-gross)<1e-8 && abs(m.CO2_char_seq)<1e-8); end
               row=struct('ScenarioID',i,'Setting',tags(i),'CharPrice_CNYkg',prices(i), ...
                  'Credit_tPerT',1000*credits(i),'Case',cases(c), ...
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
A=cell(numel(tags),1); S=A;
for i=1:numel(tags)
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
    u.SavingDvsC_pct=100*(1-u.CostD_CNY/a.Cost_CNY(3));
    u.NetReductionDvsC_pct=100*(1-u.NetD_t/a.NetCO2_t(3));
    S{i}=u;
end
annual=vertcat(A{:}); summary=vertcat(S{:});

assert(height(audit)==96 && height(annual)==12 && height(summary)==3);
assert(max(abs(summary.CostA_CNY-summary.CostA_CNY(1)))<1e-3);
assert(max(abs(summary.NetA_t-summary.NetA_t(1)))<1e-5);
refAnnual=readtable(fullfile(econ,'Economics_Yields_Annual_busuan.csv'),'TextType','string');
refAnnual=refAnnual(refAnnual.ScenarioID==1,:);
assert(isequal(refAnnual.Case,annual.Case(1:4)));
assert(max(abs(refAnnual{:,outputs}-annual{1:4,outputs}),[],'all')<1e-3);
assert(~any(isfile(out)));
save(out(4),'runs','audit','annual','summary','-v7.3');
writetable(summary,out(1)); writetable(annual,out(2)); writetable(audit,out(3));
fprintf('Checked archived 32 plus reoptimized 64 case-days. Max balance residual %.5g kW, max terminal SOC gap %.5g kWhth.\n', ...
    max(audit.MaxBalResidual_kW),max(audit.TerminalGap_kWhth));
disp(summary)
end
