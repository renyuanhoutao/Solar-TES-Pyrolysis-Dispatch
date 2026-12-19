function verify_study
% Independent consistency checks. No stored simulation results are required.
p=paper_paths();
a=readtable(fullfile(p.base,'annual.csv'),'TextType','string');
assert(isequal(a.Case,["A";"B";"C";"D"]));
assert(max(abs(a.NetCO2_t-a.Gross_t+a.Deduction_t))<1e-5)
assert(max(abs(a.Curtailment_kWhEq-a.ElectricCurtailment_kWh-a.CSPdump_kWhth))<1e-4)
assert(max(abs(a.Gross_t-a.Grid_kWh*.00072-a.Gas_kWh*.000202))<1e-4)
assert(max(abs(a.Char_kg*.0015-a.Deduction_t))<1e-5)
assert(max(abs(a.Pyrolysis_kWhth*.12-a.Char_kg))<1e-4)
assert(max(abs(a.Pyrolysis_kWhth*.22-a.GasDisplaced_kWh))<1e-4)
b=load(fullfile(p.val,'dispatch_validation_tables_fixed.mat'));
assert(height(b.summary)==24 && height(b.byCase)==96 && height(b.weights)==192);
q=readtable(p.daily,'TextType','string');
assert(height(q)==365*4)
m=b.assignedMedoidDOY; common=b.isCommon;
assert(isequal(common,b.referenceAvailable & all(b.medoidAvailable,2)))
assert(isequal(size(m),[365,24]) && all(isfinite(b.summary{:,5:10}),'all'))
for j=1:24
    v=b.weights(b.weights.FigureRow==j,:);
    assert(sum(v.OriginalWeightDays)==365 && sum(v.CommonWeightDays)==nnz(common))
    assert(all(ismember(m(:,j),v.MedoidDOY)))
end
k=find(b.summary.Method=="SW-MVK-ISODATA" & b.summary.ScenarioType=="Seasonal" & b.summary.AnnualRepCount==8);
assert(isscalar(k))
for c=1:4
    t=sortrows(q(q.Case==a.Case(c),:),'DOY');
    assert(all(t.Status(m(:,k))=="OPTIMAL"))
    val=sum(t{m(:,k),b.metricOrder},1);
    assert(max(abs(a{c,[2 3 4 6 5 7]}-val))<.02,'Eight-day and calendar runs disagree.')
end
assert(height(readtable(fullfile(p.sens,'technical_daily.csv')))==12*8*4)
assert(height(readtable(fullfile(p.sens,'Economics_Yields_Annual_busuan.csv')))==23*4)
assert(height(readtable(fullfile(p.val,'subsets.csv')))==16)
assert(height(readtable(fullfile(p.sens,'low_spells_summary_busuan3.csv')))==6)
fprintf('Reconciled %d candidates on %d shared dates. All annual balance checks passed.\n',height(b.summary),nnz(common))
end
