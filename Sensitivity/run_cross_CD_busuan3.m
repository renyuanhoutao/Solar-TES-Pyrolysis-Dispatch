function [annual,daily] = run_cross_CD_busuan3()
% Two storage packages crossed with two CCHP presets on dual-temperature D.
% The hourly pyrolysis sequence is imposed from corrected C everywhere.
% Only the two off-diagonals are new solves. No changes to archived data.
packagePaths=paper_paths(); here=packagePaths.out;
bd=packagePaths.out;
sd=packagePaths.sens;
out=fullfile(sd,["cross_CD_daily_busuan3.csv","cross_CD_annual_busuan3.csv",...
    "cross_CD_settings_busuan3.csv","cross_CD_results_busuan3.mat"]);
assert(~any(isfile(out)),'Refusing to replace existing evidence.');
td=packagePaths.ref;
z=load(fullfile(sd,'additional_busuan2.mat'),'runs','annual','daily');
T=load(td,'TD');
assert(isequal(string(z.annual.Scenario([1 4 5])),["C";"D_Cprofile";"Dstar_Cprofile"]));
tags=["Matched_C","Original_C","Matched_D","Original_D"];
% First label: D* or D storage. Last label: C or D CCHP.
isMatched=[true false true false];
useC=[true true false false];
runs=cell(8,4); rows={}; assumptions={};
refDays=load(td,'TD'); days=[refDays.TD.season.repDayDOY];
names={'Cost_CNY','NetCO2_t','Gross_t','Deduction_t','CombinedCurt_kWhEq','GridBuy_kWh',...
    'NGBuy_kWh','PyroHeat_kWhth','CCHPHeat_kWhth','Biochar_kg','ProductMargin_CNY',...
    'Sent_kWhth','SolarDump_kWhth','WindPVCurt_kWh','CCHPelec_kWh','CCHPcool_kWh','CCHPheatOut_kWh',...
    'DailyCarbonFee_CNY','LinearObjective_CNY','CCHPcredit_CNY'};
for k=1:8
    s=ceil(k/2);r=1+mod(k-1,2);doy=days(k);w=T.TD.season(s).weightDays(r);
    assert(T.TD.season(s).repDayDOY(r)==doy);
    A=load(fullfile(packagePaths.base,...
        sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d_fixed.mat',s,r)),'RES');
    c=A.RES.outC; d=A.RES.outD; b=A.RES.outB;
    assert(contains(A.RES.meta.balanceVersion,'counted once') && w==A.RES.meta.weightDays);
    assert(isequal(c.params.q_pyro_base_profile,b.ts.Q_pyro,d.params.q_pyro_base_profile_D));
    assert(isequal(c.ts.Q_pyro,z.runs{k,1}.ts.Q_pyro));
    m=z.runs{k,5}; o=z.runs{k,4};
    pc=presets(c.params,'C');pd=presets(d.params,'D');
    assert(isequal(pc,presets(m.params,'D')) && isequal(pd,presets(o.params,'D')));
    assert(c.params.Q_pyro_ramp_up_caseC==c.params.Q_pyro_ramp_dn_caseC);
    rate=c.params.Q_pyro_ramp_up_caseC;
    for j=1:4
        if isMatched(j), donor=m; else, donor=o; end
        p=donor.params;
        if useC(j), cfg=pc; else, cfg=pd; end
        assert(isequal(p.q_pyro_base_profile_D,c.ts.Q_pyro) && p.pyro_flex_up_caseD==0 && ...
            p.pyro_flex_dn_caseD==0 && p.pyro_base_lb_frac_caseD==1 && p.pyro_base_ub_frac_caseD==1);
        assert(p.Q_pyro_min_caseD==c.params.Q_pyro_min_caseC && p.Q_pyro_max_caseD==c.params.Q_pyro_max_caseC);
        same={'eta_e2TES','eta_ht2mt','COP_abs','COP_ec','Q_cchp_max','Q_pyro_max','eta_eh',...
            'price_e_buy','price_g_buy','C_pv_curt','C_wt_curt','C_csp_dump','price_co2_lin',...
            'price_char','price_liq','price_feedstock','char_yield_kg','liq_yield_kg','gas_yield_kWh',...
            'char_seq_tkg','EF_grid','EF_gas','mu_min','mu_max','Ramp_lambda','Ramp_mu'};
        for f=1:numel(same)
            v=same{f};assert(isequal(p.(v),c.params.(v)) && isequal(p.(v),d.params.(v)),v);
        end
        if isMatched(j)
            assert(abs(p.HT_cap+p.MT_cap-c.params.TES_cap)<1e-5);
        else
            assert(p.HT_cap==d.params.HT_cap && p.MT_cap==d.params.MT_cap);
        end
        origin="ARCHIVE";
        if j==2 || j==3
            p.phiCool_D=cfg(1);p.lambda_min_D=cfg(2);p.lambda_max_D=cfg(3);
            p.eta_base_D=cfg(4);p.C_cchp_e_credit_D=cfg(5);
            p.makeFig=false;p.saveResult=false;p.LogToConsole=0;
            origin="NEW";
        end
        assert(isequal(cfg,presets(p,'D')));
        assumptions(end+1,:)=[{tags(j),s,r,doy,w,isMatched(j),useC(j)},num2cell([...
            p.HT_cap p.MT_cap p.HT_init_frac p.MT_init_frac p.HT_ch_max p.MT_ch_max ...
            p.HT_dis_max p.MT_dis_max p.eta_ht2mt rate cfg])]; %#ok<AGROW>
        try
            if j==2
                evalc('x=IES_caseD_dualTES_v22_busuan2(td,s,r,p,rate);');
            elseif j==3
                evalc('x=IES_caseD_matched_CD_busuan(td,s,r,p);');
            else
                x=donor;
            end
            assert(strcmp(x.status,'OPTIMAL') && isequaln(x.params,p));
            assert(isequaln(x.inputs,d.inputs) && isequaln(c.inputs.W,x.inputs.W));
            for field=["P_e_load","P_h_load","P_c_load","P_g_load"]
                assert(isequaln(x.inputs.(field),c.inputs.(field)));
            end
            [res,prof,gap,vals]=verifyRun(x,c,d,cfg,isMatched(j),rate);
            assert(numel(vals)==numel(names));
            st="OPTIMAL";runs{k,j}=x;
        catch ex
            if ~contains(ex.message,'INFEASIBLE'),rethrow(ex);end
            st="INFEASIBLE";res=NaN;prof=NaN;gap=NaN;vals=nan(1,numel(names));
            fprintf('No solution, original restrictions retained: %s day %d\n',tags(j),doy);
        end
        rows(end+1,:)=[{tags(j),origin,s,r,doy,w,st,res,prof,gap},num2cell(vals)]; %#ok<AGROW>
    end
    fprintf('Season %d, rep %d, DOY %d checked.\n',s,r,doy);
end
daily=cell2table(rows,'VariableNames',[{'Scenario','Source','Season','Rep','DOY','Weight','Status','MaxResidual','ProfileErr','RelGap'}, names]);
settings=cell2table(assumptions,'VariableNames',{'Scenario','Season','Rep','DOY','Weight','MatchedStorage','CCHP_C',...
    'HTCap','MTCap','HTStartFrac','MTStartFrac','HTCharge','MTCharge','HTDis','MTDis','EfficiencyCascade','Ramp',...
    'CoolingShare','LambdaMin','LambdaMax','EtaBase','ElectricCredit'});
ar=nan(4,4+numel(names));
for j=1:4
    v=daily(daily.Scenario==tags(j),:);
    assert(height(v)==8 && sum(v.Weight)==365 && all(v.DOY'==days));
    ar(j,1)=nnz(v.Status=="OPTIMAL");
    if ar(j,1)==8
        ar(j,2:end)=[max(v.MaxResidual) max(v.ProfileErr) max(v.RelGap) v.Weight'*v{:,names}];
    end
end
annual=[table(tags','VariableNames',{'Scenario'}),array2table(ar,'VariableNames',[{'DaysOK','MaxResidual','ProfileErr','RelGap'},names])];
assert(max(abs(annual{[1 4],names(1:11)}-z.annual{[5 4],names(1:11)}),[],'all')<1e-4);
baseC=z.annual(1,:);
for j=find(annual.DaysOK==8)'
    for v=["Deduction_t","NGBuy_kWh","PyroHeat_kWhth","Biochar_kg","ProductMargin_CNY"]
        assert(abs(annual.(v)(j)-baseC.(v))<1e-4);
    end
end
disp(annual(:,1:7));disp(annual(:,10:14))
assert(~any(isfile(out)));
save(out(4),'runs','daily','annual','settings','baseC','-v7.3');
writetable(daily,out(1));writetable(annual,out(2));writetable(settings,out(3));
end

function v=presets(p,choice)
if choice=='C',s='_ABC';share=p.phiCool_C;else,s='_D';share=p.phiCool_D;end
v=[share getv(p,['lambda_min' s],p.lambda_min) getv(p,['lambda_max' s],p.lambda_max) ...
   getv(p,['eta_base' s],p.eta_base) getv(p,['C_cchp_e_credit' s],getv(p,'C_cchp_e_credit',0))];
end
function v=getv(p,f,def)
if isfield(p,f),v=p.(f);else,v=def;end
end

function [res,prof,gap,vals]=verifyRun(x,c,d,cfg,matched,rate)
p=x.params;y=x.ts;l=x.inputs;a=x.metrics;
py=y.Q_pyro;ch=y.Q_cchp;lam=y.CCHP_lambda;mu=y.CCHP_mu;
prof=max(abs(py-c.ts.Q_pyro));assert(prof<1e-5);
hs=p.HT_cap*p.HT_init_frac;ms=p.MT_cap*p.MT_init_frac;
pv=y.PV_dir+y.PV_toMT+y.PV_curt;
wt=y.WT_dir+y.WT_toMT+y.WT_curt;
solar=y.CSP_toHT+y.CSP_dump;et=p.eta_e2TES*(y.PV_toMT+y.WT_toMT);
old=d.ts;
assert(getv(p,'eta_ht_ch',.98)==.98 && getv(p,'eta_mt_ch',.98)==.98 && ...
    getv(p,'eta_ht_dis',.95)==.95 && getv(p,'eta_mt_dis',.95)==.95);
eq=[diff(y.S_HT_cycle)-.98*y.CSP_toHT+(py+y.Q_HT2MT)/.95; ...
    diff(y.S_MT_cycle)-.98*et-p.eta_ht2mt*y.Q_HT2MT+ch/.95;...
    y.S_HT_cycle([1,end])-hs; y.S_MT_cycle([1,end])-ms;...
    y.PV_dir+y.WT_dir+y.CCHP_e+y.GridBuy-y.GridSell-l.P_e_load-y.Q_heat_MT/p.eta_eh-y.Q_cool_ec/p.COP_ec;...
    y.PV_used+y.WT_used+y.GridBuy-y.GridSell+y.CCHP_e-y.Elec_demand_total;...
    y.CCHP_h+y.Q_heat_MT-l.P_h_load; y.CCHP_c+y.Q_cool_ec-l.P_c_load;...
    y.NGBuy-y.NGSell+p.gas_yield_kWh*py-l.P_g_load;...
    pv-old.PV_used-old.PV_curt;wt-old.WT_used-old.WT_curt;solar-old.CSP_toHT-old.CSP_dump;...
    y.CCHP_e-cfg(4)*lam.*ch; y.CCHP_c-p.COP_abs*mu.*ch;y.CCHP_h-(1-lam-mu).*ch;...
    y.Char_kg_h-p.char_yield_kg*py;y.Liquid_kg_h-p.liq_yield_kg*py;y.Gas_kWh_h-p.gas_yield_kWh*py];
ub=[-y.S_HT;-y.S_MT;y.S_HT-p.HT_cap;y.S_MT-p.MT_cap;...
    y.CSP_toHT-p.HT_ch_max;py+y.Q_HT2MT-p.HT_dis_max;et-p.MT_ch_max;ch-p.MT_dis_max;...
    abs(diff(py))-rate;sum(py)-p.Q_pyro_max_caseD;p.Q_pyro_min_caseD-sum(py);...
    cfg(1)*sum(l.P_c_load)-sum(y.CCHP_c);cfg(2)-lam;lam-cfg(3);lam+mu-1;...
    p.mu_min-mu;mu-p.mu_max;abs(diff(lam))-p.Ramp_lambda;abs(diff(mu))-p.Ramp_mu];
if matched
    ub=[ub;y.CSP_toHT+et-p.TES_ch_max;py+ch-p.TES_dis_max];
    gap=abs(x.solveInfo.objective-x.solveInfo.bound)/max(1e-10,abs(x.solveInfo.objective));
else
    gap=x.solverGap;
end
res=max([abs(eq);ub]);assert(isfinite(gap) && all(isfinite([eq;ub])) && res<1e-4);
carbon=p.EF_grid*sum(y.GridBuy)+p.EF_gas*sum(y.NGBuy);
ded=p.char_yield_kg*sum(py)*p.char_seq_tkg; net=carbon-ded;
fee=60*min(20,max(0,net))+90*min(20,max(0,net-20))+120*max(0,net-40);
margin=(p.char_yield_kg*(p.price_char-p.price_feedstock)+p.liq_yield_kg*p.price_liq)*sum(py);
op=p.price_e_buy*sum(y.GridBuy)-p.price_e_sell*sum(y.GridSell)+p.price_g_buy*sum(y.NGBuy)-p.price_g_sell*sum(y.NGSell)+...
    p.C_pv_curt*sum(y.PV_curt)+p.C_wt_curt*sum(y.WT_curt)+p.C_csp_dump*sum(y.CSP_dump)+...
    getv(p,'C_pyro_om',.015)*sum(py)+getv(p,'C_cchp_om',.01)*sum(ch)-margin;
credit=cfg(5)*sum(y.CCHP_e);
assert(max(abs([net-a.CO2_net;carbon-a.CO2_gross;ded-a.CO2_char_seq;op+fee-x.totalCost;...
    op+p.price_co2_lin*net-credit-x.obj; margin-a.CharRevenue-a.LiquidRevenue+a.RawFeedCost]))<1e-4);
vals=[x.totalCost a.CO2_net a.CO2_gross a.CO2_char_seq a.CurtTotal+sum(y.CSP_dump) a.GridBuy ...
    a.NGBuy a.Qpyro a.Qcchp a.Char_kg a.CharRevenue+a.LiquidRevenue-a.RawFeedCost ...
    sum(y.Q_HT2MT) sum(y.CSP_dump) a.CurtTotal sum(y.CCHP_e) sum(y.CCHP_c) sum(y.CCHP_h) fee x.obj credit];
end
