function [annual,daily,hourly] = run_pyro_ramp_busuan2()
% Compare baseline D, the Case C seasonal ramp limits and a uniform 360 kW/h limit.
cfg=paper_paths(); here=cfg.out;
source=cfg.out;
dst=cfg.sens;
td=cfg.ref;
f=load(td,'TD'); tdData=f.TD;
names=["D_base";"D_Cramp";"D_360"];
dates=[tdData.season.repDayDOY]; weights=[tdData.season.weightDays];
seasonal=[260 300 300 220];
files=fullfile(dst,["pyro_ramp_annual_busuan2.csv","pyro_ramp_daily_busuan2.csv", ...
    "pyro_ramp_hourly_busuan2.csv","pyro_ramp_busuan2.mat","pyro_ramp_changes_busuan2.csv"]);
assert(~any(isfile(files)),'Output already exists. No overwrites.');
daily=table(); hourly=table(); runs=cell(8,3);
vars={'Objective_CNY','Cost_CNY','NetCO2_t','GrossCO2_t','BiocharCredit_t','CombinedCurt_kWhEq','GridBuy_kWh',...
    'NGBuy_kWh','PyroHeat_kWhth','CCHPHeat_kWhth','Biochar_kg','HTtoMT_kWhth','CSPdump_kWhth','PVWTcurt_kWh',...
    'PowerToHeat_kWh','Liquid_kg','Gas_kWh','CCHPelec_kWh','CCHPheatOut_kWh','CCHPcooling_kWh'};
for k=1:8
    s=ceil(k/2); r=k-2*(s-1); doy=tdData.season(s).repDayDOY(r); w=tdData.season(s).weightDays(r);
    assert(doy==dates(k) && w==weights(k));
    file=sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d_fixed.mat',s,r);
    arch=load(fullfile(cfg.base,file),'RES'); p=arch.RES;
    assert(contains(p.meta.balanceVersion,'counted once') && w==p.meta.weightDays);
    d=p.outD; c=p.outC; b=p.outB; q=d.params;
    assert(isequal(q.q_pyro_base_profile_D,b.ts.Q_pyro,c.params.q_pyro_base_profile));
    R=c.params.Q_pyro_ramp_up_caseC;
    assert(R==c.params.Q_pyro_ramp_dn_caseC && R==seasonal(s));
    limits=[NaN R 360];
    for j=1:3
        v=NaN; gap=NaN; seconds=NaN; bound=NaN;
        if j==1
            a=d;
        else
            evalc('a=IES_caseD_dualTES_v22_busuan2(td,s,r,q,limits(j));');
            assert(isequaln(a.params,d.params) && isequaln(a.inputs,d.inputs),'Driver or inputs changed');
            v=a.auditResidual; gap=a.solverGap; seconds=a.solverRuntime; bound=a.solverBound;
            assert(v<1e-4 && max(abs(diff(a.ts.Q_pyro)))<=limits(j)+1e-5,'Balance or ramp failure');
        end
        assert(strcmp(a.status,'OPTIMAL'),'Non-optimal solution: %s',a.status);
        runs{k,j}=a; y=a.ts; z=a.metrics;
        dy=diff(y.Q_pyro); dv=y.Q_pyro-d.ts.Q_pyro;
        unweighted=[a.obj a.totalCost z.CO2_total z.CO2_gross z.CO2_char_seq z.CurtTotal+sum(y.CSP_dump) z.GridBuy ...
          z.NGBuy z.Qpyro z.Qcchp z.Char_kg z.HTtoMT sum(y.CSP_dump) z.CurtTotal z.PVtoTES+z.WTtoTES z.Liquid_kg ...
          z.Gas_kWh z.CCHP_e_total z.CCHP_h_total z.CCHP_c_total];
        info=table(names(j),s,r,doy,w,limits(j),string(a.status),seconds,gap,bound,v,max(dy),max(-dy),sum(abs(dy)>R+1e-5),...
          sum(y.Q_pyro<1e-5),max(abs(dv)), 'VariableNames',{'Variant','Season','Rep','DOY','WeightDays','RampLimit','Status',...
          'Runtime_s','MIPGap','ObjectiveBound','MaxBalanceError','MaxUp','MaxDown','OverCramp','NearZeroHours','MaxPyroChange'});
        daily=[daily;[info array2table(unweighted,'VariableNames',vars)]]; %#ok<AGROW>
        h=table(repmat(names(j),24,1),repmat(s,24,1),repmat(r,24,1),repmat(doy,24,1),repmat(w,24,1),(1:24)',...
          b.ts.Q_pyro,c.ts.Q_pyro,y.Q_pyro,[NaN;dy],dv,'VariableNames',{'Variant','Season','Rep','DOY','WeightDays','Hour',...
          'BaselineB_kWth','HeatC_kWth','PyroHeat_kWth','PyroRamp_kWth_per_h','PyroDelta_kWth'});
        flds=fieldnames(y);
        for i=1:numel(flds)
            field=flds{i}; col=y.(field);
            if isnumeric(col) && numel(col)==24 && ~strcmpi(field,'hour'), h.(field)=col(:); end
        end
        hourly=[hourly;h]; %#ok<AGROW>
        fprintf('DOY %d, w=%d, %s %s: reported=%.8f, change=%+.7f, max |dq|=%.6g, balance=%.3g\n',...
           doy,w,names(j),a.status,a.totalCost,a.totalCost-d.totalCost,max(abs(dy)),v);
    end
end
sums=zeros(3,numel(vars)); counts=zeros(3,5);
for j=1:3
    t=daily(daily.Variant==names(j),:);
    assert(height(t)==8 && sum(t.WeightDays)==365);
    sums(j,:)=t.WeightDays'*t{:,vars};
    counts(j,:)=[365 max(t.MaxUp) max(t.MaxDown) sum(t.OverCramp) sum(t.NearZeroHours)];
end
annual=[table(names,'VariableNames',{'Variant'}) array2table(sums,'VariableNames',vars) ...
 array2table(counts,'VariableNames',{'WeightDays','MaxUp','MaxDown','OverCramp','NearZeroHours'})];
base=readtable(fullfile(dst,'annual_metrics.csv'));
fields={'Cost_CNY','NetCO2_t','CombinedCurt_kWhEq','GridBuy_kWh','NGBuy_kWh','PyroHeat_kWhth','Biochar_kg'};
changes=table();
for i=1:numel(fields)
    field=fields{i}; row=base(strcmp(base.Metric,field),:);
    val=annual.(field); assert(abs(val(1)-row.Fixed_D)<1e-5);
    changes=[changes;table(repmat(string(field),3,1),names,val,val-val(1),100*(val/val(1)-1),...
      100*(val/row.Fixed_C-1),'VariableNames',{'Metric','Variant','Annual','DeltaD','DeltaD_pct','DeltaC_pct'})]; %#ok<AGROW>
end
assert(~any(isfile(files)));
save(files(4),'annual','daily','hourly','changes','runs','td','dates','weights','seasonal','-v7.3');
writetable(annual,files(1));writetable(daily,files(2));writetable(hourly,files(3));writetable(changes,files(5));
disp(changes)
end
