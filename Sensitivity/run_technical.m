function [annual,seasonal,daily]=run_technical()
% Tables S20-S21 and Fig. 14. Re-solve all cases on the unchanged eight dates.
% Perturb the two reservoirs together. Use each season's cascade efficiency.
p=paper_paths(); x=load(p.ref,'TD'); orig=x.TD;
letters='ABCD';
factors=["charge","discharge","cascade","dni","ghi","wind"];
vars={'DNI','GHI','WS10M'};
levels=[1 1 1 10 10 10];
file=fullfile(p.sens,'weather_perturbation.mat');
rows=cell(384,1);n=0;
for i=1:numel(factors)
 for sign=[-1,1]
    td=p.ref; d=sign*levels(i);
    if i>3
        TD=orig;
        for s=1:4
            for r=1:2
                a=TD.season(s).ts(r);
                TD.season(s).ts(r).(vars{i-3})=a.(vars{i-3})*(1+d/100);
            end
        end
        save(file,'TD','-v7'); td=file;
    end
    for s=1:4
        for r=1:2
            b=load(fullfile(p.base,sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d_fixed.mat',s,r)),'RES');
            opts=struct('makeFig',false,'saveResult',false,'verbose',false);
            if i==1
                e=0.98+d/100;
                opts.eta_tes_ch=e; opts.eta_ht_ch=e; opts.eta_mt_ch=e;
            elseif i==2
                e=0.95+d/100;
                opts.eta_tes_dis=e;opts.eta_ht_dis=e; opts.eta_mt_dis=e;
            elseif i==3
                opts.eta_ht2mt=b.RES.outD.params.eta_ht2mt+d/100;
            end
            evalc('res=run_season_4cases_v30_fixed(td,s,r,p.sens,''technical'',opts);');
            w=b.RES.meta.weightDays;
            for c=1:4
                o=res.(['out' letters(c)]);assert(strcmp(o.status,'OPTIMAL'));
                [m,err]=day_metrics(o);assert(max(err)<1e-3);
                n=n+1;
                rows{n}=table(factors(i),d,s,r,string(letters(c)),w,m(1),m(2),m(3),m(5),m(4),m(6),m(15),m(7),m(8),m(9),m(17),...
                 'VariableNames',{'Factor','Level','Season','Rep','Case','WeightDays','Cost_CNY','NetCO2_t','CombinedCurt_kWhEq',...
                 'GridBuy_kWh','NGBuy_kWh','PyroHeat_kWhth','CCHPHeatIn_kWhth','Biochar_kg','GrossCO2_t','BiocharDeductionCO2_t','CascadeSent_kWhth'});
            end
        end
    end
    fprintf('%s %+d completed\n',factors(i),d);
 end
end
daily=vertcat(rows{:});
seasonal=collect(daily,{'Factor','Level','Season','Case'});
annual=collect(daily,{'Factor','Level','Case'});
assert(all(annual.WeightDays==365))
writetable(daily,fullfile(p.sens,'technical_daily.csv'));
writetable(annual,fullfile(p.sens,'technical_annual.csv'));
writetable(seasonal,fullfile(p.sens,'technical_seasonal.csv'));
end

function t=collect(daily,fields)
[g,t]=findgroups(daily(:,fields));
t.WeightDays=splitapply(@sum,daily.WeightDays,g);
v=splitapply(@(a)sum(a,1),daily{:,7:end}.*daily.WeightDays,g);
t=[t,array2table(v,'VariableNames',daily.Properties.VariableNames(7:end))];
end
