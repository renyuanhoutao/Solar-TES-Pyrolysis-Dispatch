function annual=run_baseline()
% Tables 1 and 2. The occurrence weights here span the entire year.
p=paper_paths();
opts=struct('makeFig',false,'saveResult',false,'verbose',false);
A=zeros(4,21); letters='ABCD'; n=0;
for s=1:4
 for r=1:2
    tag=sprintf('dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d',s,r);
    evalc('RES=run_season_4cases_v30_fixed(p.ref,s,r,p.base,tag,opts);');
    RES.meta.balanceVersion='fixed - direct bus, power-to-heat counted once';
    w=RES.meta.weightDays; n=n+w;
    assert(isequal(RES.outC.params.q_pyro_base_profile(:),RES.outB.ts.Q_pyro(:)))
    assert(isequal(RES.outD.params.q_pyro_base_profile_D(:),RES.outB.ts.Q_pyro(:)))
    for c=1:4
        x=RES.(['out' letters(c)]);
        assert(strcmpi(x.status,'OPTIMAL'),'Check solver status for %s %s',tag,letters(c))
        [v,e]=day_metrics(x);
        assert(max(e)<1e-3 && all(isfinite(v)),'Physical balance check failed.')
        A(c,:)=A(c,:)+w*v;
    end
    save(fullfile(p.base,['ABCD_' tag '_fixed.mat']),'RES','-v7')
    fprintf('Season %d, representative %d, days %d.\n',s,r,w);
 end
end
assert(n==365);
annual=array2table(A,'VariableNames',{'Cost_CNY','NetCO2_t','Curtailment_kWhEq','Gas_kWh','Grid_kWh','Pyrolysis_kWhth','Char_kg',...
    'Gross_t','Deduction_t','ElectricCurtailment_kWh','CSPdump_kWhth','CCHPe_kWh','CCHPh_kWh','CCHPc_kWh','HeatCCHP_kWh',...
    'PowerToHeat_kWh','Cascade_kWhth','GasDisplaced_kWh','Heater_kWh','Cooling_kWh','Direct_kWh'});
annual=addvars(annual,letters','Before',1,'NewVariableNames','Case');
writetable(annual,fullfile(p.base,'annual.csv'));
disp(annual(:,1:8))
end
