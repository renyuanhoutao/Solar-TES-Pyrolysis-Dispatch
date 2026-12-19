function baseline_tables
% Derive inputs to the supplementary checks from this run only.
p=paper_paths();
labels={'Cost_CNY','NetCO2_t','CombinedCurt_kWhEq','NGBuy_kWh','GridBuy_kWh','PyroHeat_kWhth','Biochar_kg',...
'GrossCO2_t','BiocharDeductionCO2_t','RenewableElectricCurt_kWh','CSPDump_kWhth','CCHPElectric_kWh','CCHPHeatOut_kWhth',...
'CCHPCoolingOut_kWh','CCHPHeatIn_kWhth','P2H_kWh','CascadeSent_kWhth','PyroGas_kWh','Heater_kWh','Chiller_kWh','RenewablesDirect_kWh'};
letters='ABCD'; n=0; v=zeros(32,21); s0=zeros(32,3);
for s=1:4
 for r=1:2
    a=load(fullfile(p.base,sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d_fixed.mat',s,r)),'RES');
    for c=1:4
        x=a.RES.(['out' letters(c)]); assert(strcmp(x.status,'OPTIMAL'));
        n=n+1; s0(n,:)=[s r a.RES.meta.weightDays]; v(n,:)=day_metrics(x);
    end
 end
end
A=table(repmat("Corrected",32,1),repmat(letters',8,1),s0(:,1),s0(:,2),s0(:,3),repmat("OPTIMAL",32,1),...
    'VariableNames',{'Series','Case','Season','Rep','WeightDays','Status'});
writetable([A array2table(v,'VariableNames',labels)],fullfile(p.sens,'representative_days.csv'));
B=readtable(fullfile(p.base,'annual.csv'));
writetable([table(labels','VariableNames',{'Metric'}) array2table(B{:,2:end}','VariableNames',{'Fixed_A','Fixed_B','Fixed_C','Fixed_D'})],fullfile(p.sens,'annual_metrics.csv'));
end
