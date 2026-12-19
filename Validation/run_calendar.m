function daily=run_calendar()
% Independent solves for each calendar date. No inventory is carried between days.
p=paper_paths(); r=readmatrix(p.weather,'Range','A2:I8761');
t=datetime(2022,1,1)+hours((0:8759)');
assert(isequal(r(:,1:4),[year(t),month(t),day(t),hour(t)]));
ss=1+floor(mod(month(t(1:24:end))-3,12)/3);
v={'DNI','GHI','DHI','T2M','WS10M'}; params=cell(4,1);
for s=1:4

    a=load(fullfile(p.base,sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R1_fixed.mat',s)),'RES');
    params{s}=a.RES.outA.params;
    daysInS=find(ss==s);
    TD.season(s).name=a.RES.meta.seasonNameEn;
    TD.season(s).repDayDOY=daysInS;
    for j=1:numel(daysInS)
        for k=1:5
            TD.season(s).ts(j).(v{k})=r((daysInS(j)-1)*24+(1:24),4+k)';
        end
    end
end

file=p.calendar;
save(file,'TD','-v7');
letters='ABCD'; L=365*4; status=strings(L,1); values=nan(L,10);
doy=repelem((1:365)',4); tag=repmat(letters',365,1);
for d=1:365
    s=ss(d); j=find(TD.season(s).repDayDOY==d);
    q=params{s};q.makeFig=false;q.saveResult=false;q.LogToConsole=0;
    b=[];
    for c=1:4
        k=(d-1)*4+c; z=q;
        if c>=3 && isempty(b),status(k)="NO_BASE";continue;end
        if c==3,z.q_pyro_base_profile=b;end
        if c==4,z.q_pyro_base_profile_D=b;end
        try
            if c==4
                evalc('x=IES_caseD_dualTES_v22_fixed(file,s,j,z);');
            else
                evalc('x=IES_caseABC_singleTES_v22_fixed(file,s,j,letters(c),z);');
            end
        catch err
            if contains(err.message,'status = INFEASIBLE')
                status(k)="INFEASIBLE";continue;
            end
            rethrow(err)
        end
        status(k)=string(x.status);
        if status(k)~="OPTIMAL",continue;end
        if c==2,b=x.ts.Q_pyro;end
        [m,e]=day_metrics(x);assert(max(e)<1e-3,'Balance residual at day %d, %s',d,letters(c));
        values(k,:)=m([1 2 3 5 4 6 11 10 8 9]);
    end
    if mod(d,20)==0 || d==365
        fprintf('Calendar day %d / 365\n',d);
    end
end
daily=table(datetime(2022,1,1)+days(doy-1),doy,tag,status,'VariableNames',{'Date','DOY','Case','Status'});
daily=[daily array2table(values,'VariableNames',{'OperatingCost_CNY','NetOperatingCO2_t','CombinedCurtailment_kWhEq','GridPurchases_kWh',...
'NaturalGasPurchases_kWh','PyrolysisHeat_kWhth','CSPdump_kWhth','RenewableElectricCurt_kWh','GrossOperatingCO2_t','BiocharDeductionCO2_t'})];
writetable(daily,p.daily);
end
