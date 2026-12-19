function [hourly,checks] = chron_A_daily_busuan
% Recover Case A's hourly dispatch and allocation fractions on the real
% weather calendar. Compare all six indicators with the existing 365 days.
% This only writes new *_busuan files; no overwrite of the Fig. 8 archive.
cfg=paper_paths(); here=cfg.out;
root=cfg.root;
ref=readtable(cfg.daily,'TextType','string');
ref=sortrows(ref(ref.Case=="A",:),'DOY');
assert(height(ref)==365 && all(ref.Status=="OPTIMAL"));
outDir=cfg.val;
src=cfg.base;
r=readmatrix(cfg.weather,'Range','A2:I8761');
t=datetime(2022,1,1)+hours((0:8759)');
assert(isequal(r(:,1:4),[year(t),month(t),day(t),hour(t)]));
ss=1+floor(mod(month(t(1:24:end))-3,12)/3);
v={'DNI','GHI','DHI','T2M','WS10M'}; cases=cell(4,1);
for s=1:4
    a=load(fullfile(src,sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R1_fixed.mat',s)),'RES');
    assert(contains(a.RES.meta.balanceVersion,'counted once'));
    cases{s}=a.RES.outA.params;
    daysInS=find(ss==s);
    TD.season(s).name=a.RES.meta.seasonNameEn;
    TD.season(s).repDayDOY=daysInS;
    for j=1:numel(daysInS)
        for k=1:5
            TD.season(s).ts(j).(v{k})=r((daysInS(j)-1)*24+(1:24),4+k)';
        end
    end
end
f=cfg.calendar;
assert(isfile(f))
names={'PV_avail','WT_avail','CSP_avail','E_load','H_load','C_load','G_load','Lambda','Mu', ...
    'EtaBase','COPabs','COPec','Ecredit','LHeat','LCool','LCCHP','Q_chp','Grid','Eheat','EC','S','ThermalIn','Direct','P2H','CSPin','PVWTcurt','CSPdump'};
hourly=zeros(8760,numel(names)); checks=zeros(365,8);
for d=1:365
    s=ss(d); j=nnz(ss(1:d)==s); opts=cases{s};
    opts.makeFig=false; opts.saveResult=false;opts.LogToConsole=0;
    assert(opts.phiCool_A==0 && opts.Sell_max==0 && ~opts.allowGasSell && opts.TES_cap==28000 && ...
        opts.TES_init_frac==.28 && opts.TES_ch_max==3400 && opts.TES_dis_max==3300 && ...
        opts.eta_e2TES==.90 && opts.eta_eh==1 && opts.price_e_buy==.62 && opts.price_g_buy==.32);
    [~,o]=evalc('IES_caseABC_singleTES_v22_fixed(f,s,j,''A'',opts);');
    assert(strcmp(o.status,'OPTIMAL'));
    x=o.ts; i=o.inputs; a=o.metrics;
    check=[a.TotalCost,a.CO2_total,a.CurtTotal+sum(x.CSP_dump),a.GridBuy,a.NGBuy,a.Qpyro];
    errs=check-ref{d,5:10};
    checks(d,:)=[errs,o.obj,o.totalCost];
    h=(d-1)*24+(1:24);
    constants=[pick(opts,'eta_base_ABC',opts.eta_base),opts.COP_abs,opts.COP_ec,...
        pick(opts,'C_cchp_e_credit_ABC',opts.C_cchp_e_credit),opts.Q_heat_max,opts.Q_cool_ec_max,opts.Q_cchp_max];
    hourly(h,:)=[x.PV_dir+x.PV_toTES+x.PV_curt,x.WT_dir+x.WT_toTES+x.WT_curt,x.CSP_toTES+x.CSP_dump, ...
        i.P_e_load,i.P_h_load,i.P_c_load,i.P_g_load,x.CCHP_lambda,x.CCHP_mu,repmat(constants,24,1), ...
        x.Q_cchp,x.GridBuy,x.Q_heat,x.Q_cool_ec,x.S_tes,x.CSP_toTES+x.RES_toTES,x.PV_dir+x.WT_dir, ...
        x.PV_toTES+x.WT_toTES,x.CSP_toTES,x.PV_curt+x.WT_curt,x.CSP_dump];
    if d==1 || mod(d,25)==0 || d==365
        fprintf('DOY %3d | max difference from previous daily results %.8g\n',d,max(abs(checks(1:d,1:6)),[],'all'));
    end
end
hourly=array2table(hourly,'VariableNames',names);
checks=array2table(checks,'VariableNames',{'DeltaCost','DeltaCO2','DeltaCurt','DeltaGrid','DeltaNG','DeltaPyro','Objective','Cost'});
disp(max(abs(checks{:,1:6})));
save(fullfile(outDir,'chron_A_2022_daily_busuan.mat'),'hourly','checks','t','cases','-v7');
assert(max(abs(checks{:,1:6}),[],'all')<1e-4,'Check mismatches before linking days.');
end

function v=pick(a,k,def)
if isfield(a,k), v=a.(k); else, v=def; end
end
