function account_breakdown()
% Tables S19, S25 and S26. Keep reported operating cost separate from the objective.
p=paper_paths(); e=readtable(fullfile(p.sens,'Economics_Yields_Annual_busuan.csv'),'TextType','string');
z=readtable(fullfile(p.sens,'joint_char_annual_busuan3.csv'),'TextType','string');
v=readtable(fullfile(p.sens,'annual_metrics.csv'),'TextType','string');
s=e(e.Parameter=="baseline",:);
assert(height(s)==4)
compare=[s(s.Case=="A",:);s(s.Case=="C",:);s(s.Case=="D",:)];
u=z(z.Setting=="NoCreditZeroPrice",:);
compare2=[u(u.Case=="A",:);u(u.Case=="D",:)];
a=charges(compare); b=charges(compare2);
m=a(1:2,:)-a(3,:); n=b(1,:)-b(2,:);
total=v(v.Metric=="Cost_CNY",:);
assert(max(abs(m(:,end)-[total.Fixed_A-total.Fixed_D;total.Fixed_C-total.Fixed_D]))<1e-4)
terms=["Grid";"Gas";"Curtailment";"Carbon";"Net feedstock and products";"Variable operating charges";"Total"];
T=table(terms,m(1,:)',m(2,:)',n','VariableNames',{'Term','A_minus_D','C_minus_D','A_minus_D_zero_value'});
writetable(T,fullfile(p.sens,'operating_accounts.csv'));
rows=table;
for id=unique(e.ScenarioID)'
    w=e(e.ScenarioID==id,:); x=w(w.Case=="D",:);
    for c=["A","C"]
        y=w(w.Case==c,:);
        rows=[rows;table(id,x.Parameter,x.Factor,c,y.Cost_CNY-x.Cost_CNY,y.NetCO2_t-x.NetCO2_t,y.GrossCO2_t-x.GrossCO2_t,...
         'VariableNames',{'Scenario','Parameter','Factor','Reference','CostHeadroomCNY','NetHeadroom_tCO2','GrossHeadroom_tCO2'})]; %#ok<AGROW>
    end
end
writetable(rows,fullfile(p.sens,'annual_headroom_busuan2.csv'));
end

function a=charges(t)
% Common rates from the baseline dispatch. Only the char terms change in the joint test.
a=[.62*t.Grid_kWh,.32*t.GasBuy_kWh,.05*t.Curtail_kWhEq,t.CarbonFee_CNY,...
  t.FeedstockProxy_CNY-t.BiocharRevenue_CNY-t.LiquidRevenue_CNY,...
  .01*t.CCHPHeat_kWhth+.015*t.Pyrolysis_kWhth,t.Cost_CNY];
assert(max(abs(sum(a(:,1:6),2)-a(:,7)))<1e-4,'Cost components do not reconcile.')
end
