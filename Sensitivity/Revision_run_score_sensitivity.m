function Revision_run_score_sensitivity
p=paper_paths();outputDir=p.sens;
baseFile=fullfile(p.out,'metrics_SEASONAL_vs_YEARLY_augmented.csv');
source = readtable(baseFile, 'TextType', 'string');
metrics = ["Overall_MeanNRMSE_Mu","Overall_MeanNRMSE_Var", ...
    "Overall_JointCovErrRel","Overall_CorrErrRel","Overall_WeightEntropy"];
target = source.Method == "SW-MVK-ISODATA" & source.Group == "Seasonal";
assert(height(source)==24 && sum(target)==3 && all(isfinite(source{:,metrics}),'all'));
modes = ["Original", "MeanVariance", "CovarianceCorrelation", ...
    "PercentileRanks", "CommonEntropy"];
weights = [.2,.2,.2,.2,.2; .30,.25,.20,.15,.10; ...
    .15,.15,.25,.30,.15; .2,.2,.2,.2,.2; .2,.2,.2,.2,.2];
lambda = [0,.1,.2,.3,.45];
budget = [4,8,12];
allRows = table();
crossovers = table();
for poolName = ["Seasonal","Combined"]
    pool = source;
    if poolName=="Seasonal"
        pool = source(source.Group=="Seasonal",:);
    end
    for modeIdx = 1:numel(modes)
        x = pool{:,metrics};
        if modes(modeIdx)=="CommonEntropy"
            x(:,5) = pool.AnnualGlobalWeightEntropyNorm;
        end
        x(:,1:4) = -x(:,1:4);
        z = zeros(size(x));
        for v=1:size(x,2)
            if modes(modeIdx)=="PercentileRanks"
                z(:,v) = local_midrank(x(:,v));
            else
                lo=min(x(:,v)); hi=max(x(:,v));
                if hi-lo < eps
                    z(:,v) = 1;
                else
                    z(:,v) = (x(:,v)-lo)./(hi-lo);
                end
            end
        end
        rawScore = z*weights(modeIdx,:)';
        isSW = pool.Method=="SW-MVK-ISODATA" & pool.Group=="Seasonal";
        gap = rawScore(isSW & pool.AnnualRepBudget==12)-rawScore(isSW & pool.AnnualRepBudget==8);
        crossovers = [crossovers; table(poolName,modes(modeIdx),gap, ...
            'VariableNames',{'Pool','Scoring','Threshold12vs8'})]; %#ok<AGROW>
        for penalty=lambda
            n = height(pool);
            s = rawScore - penalty.*abs(pool.AnnualRepBudget./4 - 2);
            rank = nan(n,1);
            for dayBudget=budget
                sameBudget=pool.AnnualRepBudget==dayBudget;
                rank(sameBudget)=local_high_rank(s(sameBudget));
            end
            allRows = [allRows; table(repmat(poolName,n,1),repmat(modes(modeIdx),n,1), ...
                repmat(penalty,n,1),pool.Group,pool.Method,pool.AnnualRepBudget,rawScore,s, ...
                local_high_rank(s),rank, 'VariableNames',{'Pool','Scoring','Lambda', ...
                'Strategy','Method','BudgetDays','RawScore','PenalizedScore','RankPool','RankBudget'})]; %#ok<AGROW>
        end
    end
end
for name=["Seasonal","Combined"]
    check=crossovers.Pool==name & crossovers.Scoring=="Original";
    targetValue=.175;
    if name=="Seasonal", targetValue=.308; end
    assert(abs(crossovers.Threshold12vs8(check)-targetValue) < .001);
end
writetable(allRows,fullfile(outputDir,"Revision_Score_Ranks.csv"));
writetable(crossovers,fullfile(outputDir,"Revision_Score_Crossovers.csv"));
writetable(array2table(weights,'VariableNames',cellstr(metrics),'RowNames',cellstr(modes)), ...
    fullfile(outputDir,"Revision_Score_Metric_Weights.csv"),'WriteRowNames',true);
save(fullfile(outputDir,"Revision_Score_Ranks.mat"),'allRows','crossovers','weights','modes','metrics','lambda','baseFile');
end

function a = local_midrank(x)
a = zeros(size(x));
for i=1:numel(x)
    near = abs(x-x(i))<=1e-12;
    a(i)=(sum(x < x(i)-1e-12)+0.5*(sum(near)-1))/(numel(x)-1);
end
end

function r = local_high_rank(x)
r = zeros(size(x));
for i=1:numel(x)
    r(i)=1+sum(x > x(i)+1e-12);
end
end
