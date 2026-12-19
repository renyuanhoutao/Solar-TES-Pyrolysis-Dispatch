function [annual,daily,matched] = run_matched_CD_busuan(writeResults)
% Match the dual-temperature variant to selected Case C constraints.
if nargin==0, writeResults=true; end
cfg=paper_paths(); here=cfg.out;
orig=cfg.out;
outDir=cfg.sens;
tdFile=cfg.ref;
T=load(tdFile,'TD'); matched=cell(8,1); daily=table();
for k=1:8
    s=ceil(k/2); r=k-2*(s-1);
    name=sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d_fixed.mat',s,r);
    a=load(fullfile(cfg.base,name),'RES');
    p=a.RES; c=p.outC; d=p.outD; b=p.outB;
    assert(contains(p.meta.balanceVersion,'counted once'));
    w=p.meta.weightDays; doy=T.TD.season(s).repDayDOY(r);
    assert(w==T.TD.season(s).weightDays(r));
    assert(isequal(c.params.q_pyro_base_profile,b.ts.Q_pyro));
    opts=matchC(c.params);
    assert(abs(opts.HT_cap+opts.MT_cap-28000)<1e-9);
    fprintf('D* matching C: season %d rep %d DOY %d w=%d\n',s,r,doy,w);
    matched{k}=IES_caseD_matched_CD_busuan(tdFile,s,r,opts);
    m=matched{k};
    assert(isequal(c.inputs.W,m.inputs.W) && isequal(c.inputs.P_e_load,m.inputs.P_e_load) && ...
        isequal(c.inputs.P_h_load,m.inputs.P_h_load) && isequal(c.inputs.P_g_load,m.inputs.P_g_load) && ...
        isequal(c.inputs.P_c_load,m.inputs.P_c_load));
    assert(isequal(m.params.q_pyro_base_profile_D,b.ts.Q_pyro));
    trials={c,m,d}; names=["C","D_matched","D"];
    for h=1:3
        a=trials{h}; q=a.metrics; y=a.ts;
        assert(strcmp(a.status,'OPTIMAL'));
        if h<3, check=checkCommon(a,h,opts); else, check=NaN; end
        if h==1, transfer=0; else, transfer=sum(y.Q_HT2MT); end
        daily=[daily;table(s,r,doy,w,names(h),string(a.status),check,a.obj,a.totalCost,q.CO2_total, ...
            q.CO2_gross,q.CO2_char_seq,q.CurtTotal+sum(y.CSP_dump),q.GridBuy,q.NGBuy,q.Qpyro,q.Qcchp,...
            q.Char_kg,transfer,sum(y.CSP_dump),q.CurtTotal,q.PVtoTES+q.WTtoTES, ...
            'VariableNames',{'Season','Rep','DOY','WeightDays','Case','Status','CheckMax','Objective_CNY','Cost_CNY', ...
            'NetCO2_t','GrossCO2_t','BiocharCredit_t','CombinedCurt_kWhEq','GridBuy_kWh','NGBuy_kWh','PyroHeat_kWhth', ...
            'CCHPHeat_kWhth','Biochar_kg','HTtoMT_kWhth','CSPdump_kWhth','PVWTcurt_kWh','PowerToHeat_kWh'})]; %#ok<AGROW>
    end
end
annual=[table(names','VariableNames',{'Case'}) array2table(zeros(3,width(daily)-7),'VariableNames',daily.Properties.VariableNames(8:end))];
for h=1:3
    sub=daily(daily.Case==names(h),:);
    assert(height(sub)==8 && sum(sub.WeightDays)==365);
    annual{h,2:1+width(sub)-7}=sub.WeightDays'*sub{:,8:end};
end
annual.Properties.VariableNames(2:end)=daily.Properties.VariableNames(8:end);
raw=readtable(fullfile(outDir,'annual_metrics.csv'));
for j=1:5
    fields={'Cost_CNY','NetCO2_t','CombinedCurt_kWhEq','NGBuy_kWh','GridBuy_kWh'};
    id=strcmp(raw.Metric,fields{j});
    assert(nnz(id)==1 && max(abs([raw.Fixed_C(id);raw.Fixed_D(id)]-annual{[1,3],fields{j}}))<1e-5);
end
disp(annual)
if writeResults
    writetable(daily,fullfile(outDir,'matched_CD_daily_busuan.csv'));
    writetable(annual,fullfile(outDir,'matched_CD_annual_busuan.csv'));
    save(fullfile(outDir,'matched_CD_busuan.mat'),'annual','daily','matched','-v7.3');
end
end

function a=matchC(a)
% Match the original C total capacity and external throughput at the storage
% boundary. Preserve the season-dependent HT:MT ratio and transfer loss of D.
split=a.HT_cap/(a.HT_cap+a.MT_cap);
a.HT_cap=a.TES_cap*split; a.MT_cap=a.TES_cap-a.HT_cap;
a.HT_init_frac=a.TES_init_frac; a.MT_init_frac=a.TES_init_frac;
a.HT_ch_max=a.TES_ch_max; a.MT_ch_max=a.TES_ch_max;
a.HT_dis_max=a.TES_dis_max; a.MT_dis_max=a.TES_dis_max;
a.eta_ht_ch=pick(a,'eta_tes_ch',.98); a.eta_mt_ch=a.eta_ht_ch;
a.eta_ht_dis=pick(a,'eta_tes_dis',.95); a.eta_mt_dis=a.eta_ht_dis;
a.q_pyro_base_profile_D=a.q_pyro_base_profile;
a.Q_pyro_min_caseD=a.Q_pyro_min_caseC;
a.Q_pyro_max_caseD=a.Q_pyro_max_caseC;
a.pyro_flex_up_caseD=a.pyro_flex_up_caseC;
a.pyro_flex_dn_caseD=a.pyro_flex_dn_caseC;
a.pyro_base_lb_frac_caseD=pick(a,'pyro_base_lb_frac_caseC',.60);
a.pyro_base_ub_frac_caseD=pick(a,'pyro_base_ub_frac_caseC',1.60);
a.phiCool_D=a.phiCool_C;
a.lambda_min_D=pick(a,'lambda_min_ABC',a.lambda_min);
a.lambda_max_D=pick(a,'lambda_max_ABC',a.lambda_max);
a.eta_base_D=pick(a,'eta_base_ABC',a.eta_base);
a.C_cchp_e_credit_D=pick(a,'C_cchp_e_credit_ABC',a.C_cchp_e_credit);
a.makeFig=false; a.saveResult=false; a.LogToConsole=0;
end

function v=pick(a,k,def)
if isfield(a,k), v=a.(k); else, v=def; end
end

function worst=checkCommon(o,id,a)
x=o.ts; ip=o.inputs; b=a.q_pyro_base_profile;
py=x.Q_pyro; ch=x.Q_cchp;
lo=max([zeros(24,1) b-a.pyro_flex_dn_caseC b*a.pyro_base_lb_frac_caseD],[],2);
hi=min(a.Q_pyro_max,max(b+a.pyro_flex_up_caseC,b*a.pyro_base_ub_frac_caseD));
if id==1
    heat=x.Q_heat;
    inlet=x.CSP_toTES+a.eta_e2TES*(x.PV_toTES+x.WT_toTES);
    storage=[diff(x.S_tes_cycle)-a.eta_ht_ch*inlet+(py+ch)/a.eta_ht_dis;
        x.S_tes(end)-a.TES_cap*a.TES_init_frac];
else
    heat=x.Q_heat_MT;
    inlet=x.CSP_toHT+a.eta_e2TES*(x.PV_toMT+x.WT_toMT);
    storage=[diff(x.S_HT_cycle)-a.eta_ht_ch*x.CSP_toHT+(py+x.Q_HT2MT)/a.eta_ht_dis;
        diff(x.S_MT_cycle)-a.eta_mt_ch*a.eta_e2TES*(x.PV_toMT+x.WT_toMT)-a.eta_ht2mt*x.Q_HT2MT+ch/a.eta_mt_dis;
        x.S_HT(end)-a.HT_init_frac*a.HT_cap; x.S_MT(end)-a.MT_init_frac*a.MT_cap];
end
checks=[abs(storage); abs(x.PV_dir+x.WT_dir+x.CCHP_e+x.GridBuy-x.GridSell-heat/a.eta_eh-x.Q_cool_ec/a.COP_ec-ip.P_e_load);
    abs(x.CCHP_h+heat-ip.P_h_load); abs(x.CCHP_c+x.Q_cool_ec-ip.P_c_load);
    abs(x.NGBuy-x.NGSell+a.gas_yield_kWh*py-ip.P_g_load);
    inlet-a.TES_ch_max; py+ch-a.TES_dis_max; lo-py; py-hi; ...
    diff(py)-a.Q_pyro_ramp_up_caseC; -diff(py)-a.Q_pyro_ramp_dn_caseC; ...
    sum(py)-a.Q_pyro_max_caseC; a.Q_pyro_min_caseC-sum(py); ...
    a.phiCool_C*sum(ip.P_c_load)-sum(x.CCHP_c); ...
    abs(x.CCHP_e-a.eta_base_D*x.CCHP_lambda.*ch); ...
    abs(x.CCHP_c-a.COP_abs*x.CCHP_mu.*ch); ...
    abs(x.CCHP_h-(1-x.CCHP_mu-x.CCHP_lambda).*ch); ...
    a.lambda_min_D-x.CCHP_lambda; x.CCHP_lambda-a.lambda_max_D];
worst=max(checks);
assert(all(isfinite(checks)) && worst<1e-4,'Check violation %g',worst);
end
