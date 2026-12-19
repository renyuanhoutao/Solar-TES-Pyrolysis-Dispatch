function annual=run_additional_checks_busuan2()
% Eight-day controlled comparisons and combined perturbations.
cfg=paper_paths(); here=cfg.out; bdir=cfg.out;
dst=cfg.sens;
out=fullfile(dst,["additional_daily_busuan2.csv","additional_annual_busuan2.csv","additional_busuan2.mat"]);
assert(~any(isfile(out)));
td=cfg.ref;
z=load(fullfile(dst,'matched_CD_busuan.mat'),'matched');
tags=["C","D","D_Cbounds","D_Cprofile","Dstar_Cprofile","A_mild","D_mild","A_strong","D_strong"];
runs=cell(8,numel(tags)); rows={};
for k=1:8
 s=ceil(k/2);r=1+mod(k-1,2);
 file=sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d_fixed.mat',s,r);
 arc=load(fullfile(cfg.base,file),'RES'); o=arc.RES;
 c=o.outC; d=o.outD; b=o.outB; w=o.meta.weightDays;
 R=c.params.Q_pyro_ramp_up_caseC;
 assert(R==c.params.Q_pyro_ramp_dn_caseC && isequal(c.params.q_pyro_base_profile,b.ts.Q_pyro,d.params.q_pyro_base_profile_D));
 for j=1:numel(tags)
  tag=tags(j); p=d.params; err=0; x=[];
  try
   if j==1,x=c;elseif j==2,x=d;
   elseif j<=5
    if j==5,p=z.matched{k}.params;end
    p.Q_pyro_min_caseD=c.params.Q_pyro_min_caseC;
    p.Q_pyro_max_caseD=c.params.Q_pyro_max_caseC;
    if j==3
     p.pyro_flex_up_caseD=c.params.pyro_flex_up_caseC;
     p.pyro_flex_dn_caseD=c.params.pyro_flex_dn_caseC;
     p.pyro_base_lb_frac_caseD=getopt(c.params,'pyro_base_lb_frac_caseC',0.60);
     p.pyro_base_ub_frac_caseD=getopt(c.params,'pyro_base_ub_frac_caseC',1.60);
    else
     % Equal upper and lower bounds force C's actual hourly throughput.
     p.q_pyro_base_profile_D=c.ts.Q_pyro;
     p.pyro_flex_dn_caseD=0;p.pyro_flex_up_caseD=0;
     p.pyro_base_lb_frac_caseD=1;p.pyro_base_ub_frac_caseD=1;
    end
    if j==5
     evalc('x=IES_caseD_matched_CD_busuan(td,s,r,p);');
    else
     evalc('x=IES_caseD_dualTES_v22_busuan2(td,s,r,p,R);');
     assert(x.auditResidual<1e-4);
    end
    assert(isequaln(x.inputs,d.inputs));
    if j>=4
     err=max(abs(x.ts.Q_pyro-c.ts.Q_pyro));
     assert(err<1e-4 && abs(c.metrics.Char_kg-x.metrics.Char_kg)<1e-4);
    end
    assert(max(abs(diff(x.ts.Q_pyro)))<=R+1e-5);
    assert(sum(x.ts.Q_pyro)<=p.Q_pyro_max_caseD+1e-5 && sum(x.ts.Q_pyro)>=p.Q_pyro_min_caseD-1e-5);
   else
    % Prespecified levels. Each stress scales available PV and wind via ratings.
    stress=0.5+0.5*(j>=8);
    L=d.inputs; m=1+.05*stress;
    p.load_interface_mode='manual_profile';
    p.manual_load_profile=struct('P_e',m*L.P_e_load,'P_h',m*L.P_h_load,'P_c',m*L.P_c_load,'P_g',m*L.P_g_load);
    p.PV_max=(1-.10*stress)*p.PV_max;p.WT_max=(1-.10*stress)*p.WT_max;
    p.price_e_buy=p.price_e_buy*(1+.2*stress);p.price_g_buy=p.price_g_buy*(1+.2*stress);
    p.price_char=p.price_char*(1-.2*stress);p.price_feedstock=p.price_feedstock*(1+.2*stress);
    p.Q_pyro_max_caseD=(1-.2*stress)*p.Q_pyro_max_caseD;
    if j==6 || j==8
     evalc('x=IES_caseABC_singleTES_v22_fixed(td,s,r,''A'',p);');
    else
     evalc('bNew=IES_caseABC_singleTES_v22_fixed(td,s,r,''B'',p);');
     assert(strcmp(bNew.status,'OPTIMAL'));p.q_pyro_base_profile_D=bNew.ts.Q_pyro;
     evalc('x=IES_caseD_dualTES_v22_fixed(td,s,r,p);');
    end
    for v={'P_e_load','P_h_load','P_c_load','P_g_load'}
     assert(max(abs(x.inputs.(v{1})-m*L.(v{1})))<1e-5)
    end
   end
   assert(strcmp(x.status,'OPTIMAL'));
   a=x.metrics;y=x.ts;
   resid=max(abs([y.PV_used+y.WT_used+y.GridBuy-y.GridSell+y.CCHP_e-y.Elec_demand_total; ...
    y.Heat_supply_total-x.inputs.P_h_load(:);y.Cool_supply_total-x.inputs.P_c_load(:);y.Gas_supply_total-x.inputs.P_g_load(:)]));
   assert(resid<1e-4);
   fields=[x.totalCost a.CO2_net a.CO2_gross a.CO2_char_seq a.CurtTotal+sum(y.CSP_dump) a.GridBuy a.NGBuy a.Qpyro a.Qcchp a.Char_kg a.CharRevenue+a.LiquidRevenue-a.RawFeedCost];
   st="OPTIMAL";runs{k,j}=x;
  catch ex
   if ~contains(ex.message,'INFEASIBLE'),rethrow(ex);end
   fields=nan(1,11);st="NO_SOLUTION";resid=NaN;err=NaN;
  end
  rows(end+1,:)=[{tag,s,r,w,st,resid,err} num2cell(fields)]; %#ok<AGROW>
 end
 fprintf('Season %d representative %d verified.\n',s,r)
end
daily=cell2table(rows,'VariableNames',{'Scenario','Season','Rep','Weight','Status','BalanceGap','ProfileGap','Cost_CNY','NetCO2_t','Gross_t','Deduction_t','CombinedCurt_kWhEq','GridBuy_kWh','NGBuy_kWh','PyroHeat_kWhth','CCHPHeat_kWhth','Biochar_kg','ProductMargin_CNY'});
A=nan(numel(tags),12);
for j=1:numel(tags)
 sel=daily(daily.Scenario==tags(j),:);
 assert(height(sel)==8 && sum(sel.Weight)==365)
 A(j,1)=nnz(sel.Status=="OPTIMAL");
 if A(j,1)==8,A(j,2:end)=sel.Weight'*sel{:,8:end};end
end
annual=[table(tags','VariableNames',{'Scenario'}),array2table(A,'VariableNames',[{'DaysOK'},daily.Properties.VariableNames(8:end)])];
disp(annual(:,1:4));
assert(~any(isfile(out)));
save(out(3),'runs','annual','daily','-v7.3');writetable(daily,out(1));writetable(annual,out(2));
end
function x=getopt(p,key,def)
if isfield(p,key),x=p.(key);else,x=def;end
end
