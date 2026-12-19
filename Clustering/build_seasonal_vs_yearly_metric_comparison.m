function [augTbl, pairTbl] = build_seasonal_vs_yearly_metric_comparison(resultsRoot)
p=paper_paths();
if nargin==0,resultsRoot=p.out;end
sourceCsv=fullfile(p.out,'metrics_SEASONAL_vs_YEARLY_ALL.csv');
seasonalDir=p.paired; yearlyDir=p.td;
baseTbl = readtable(sourceCsv);
baseTbl.Method = string(baseTbl.Method);
baseTbl.Group  = string(baseTbl.Group);

n = height(baseTbl);
annualRepBudget = zeros(n,1);
localWeightEntropyNorm = zeros(n,1);
annualGlobalWeightEntropy = zeros(n,1);
annualGlobalWeightEntropyNorm = zeros(n,1);
tdFile = strings(n,1);

for i = 1:n
    method = baseTbl.Method(i);
    group  = baseTbl.Group(i);
    K      = baseTbl.K(i);

    tdPath = resolveTDFile(method, group, K, seasonalDir, yearlyDir);
    weights = loadAnnualWeights(tdPath, group);
    budget = annualBudget(group, K);
    H = shannonEntropy(weights);

    annualRepBudget(i) = budget;
    localWeightEntropyNorm(i) = localEntropyNorm(K, baseTbl.Overall_WeightEntropy(i));
    annualGlobalWeightEntropy(i) = H;
    if budget <= 1
        annualGlobalWeightEntropyNorm(i) = 1;
    else
        annualGlobalWeightEntropyNorm(i) = H / log(budget);
    end
    [~, name, ext] = fileparts(tdPath);
    tdFile(i) = string([name ext]);
end

augTbl = baseTbl;
augTbl.AnnualRepBudget = annualRepBudget;
augTbl.LocalWeightEntropyNorm = localWeightEntropyNorm;
augTbl.AnnualGlobalWeightEntropy = annualGlobalWeightEntropy;
augTbl.AnnualGlobalWeightEntropyNorm = annualGlobalWeightEntropyNorm;
augTbl.TDFile = tdFile;

pairTbl = buildPairwiseSummary(augTbl);

augPath = fullfile(resultsRoot, 'metrics_SEASONAL_vs_YEARLY_augmented.csv');
pairPath = fullfile(resultsRoot, 'metrics_SEASONAL_vs_YEARLY_pairwise_summary.csv');
writetable(augTbl, augPath);
writetable(pairTbl, pairPath);

fprintf('[Saved] %s\n', augPath);
fprintf('[Saved] %s\n', pairPath);
end

function pairTbl = buildPairwiseSummary(augTbl)
methods = unique(augTbl.Method, 'stable');
budgets = unique(augTbl.AnnualRepBudget, 'stable');

rows = table();

for mm = 1:numel(methods)
    method = methods(mm);
    for bb = 1:numel(budgets)
        budget = budgets(bb);

        maskS = augTbl.Method == method & augTbl.Group == "Seasonal" & augTbl.AnnualRepBudget == budget;
        maskY = augTbl.Method == method & augTbl.Group == "Yearly"   & augTbl.AnnualRepBudget == budget;
        if ~any(maskS) || ~any(maskY)
            continue;
        end

        s = augTbl(find(maskS,1), :);
        y = augTbl(find(maskY,1), :);

        row = table();
        row.Method = method;
        row.AnnualRepBudget = budget;
        row.SeasonalKrep = s.K;
        row.YearlyKtotal = y.K;

        row.Seasonal_MeanNRMSE_Mu = s.Overall_MeanNRMSE_Mu;
        row.Yearly_MeanNRMSE_Mu = y.Overall_MeanNRMSE_Mu;
        row.Better_MeanNRMSE_Mu = betterIfLess(s.Overall_MeanNRMSE_Mu, y.Overall_MeanNRMSE_Mu);

        row.Seasonal_MeanNRMSE_Var = s.Overall_MeanNRMSE_Var;
        row.Yearly_MeanNRMSE_Var = y.Overall_MeanNRMSE_Var;
        row.Better_MeanNRMSE_Var = betterIfLess(s.Overall_MeanNRMSE_Var, y.Overall_MeanNRMSE_Var);

        row.Seasonal_JointCovErrRel = s.Overall_JointCovErrRel;
        row.Yearly_JointCovErrRel = y.Overall_JointCovErrRel;
        row.Better_JointCovErrRel = betterIfLess(s.Overall_JointCovErrRel, y.Overall_JointCovErrRel);

        row.Seasonal_CorrErrRel = s.Overall_CorrErrRel;
        row.Yearly_CorrErrRel = y.Overall_CorrErrRel;
        row.Better_CorrErrRel = betterIfLess(s.Overall_CorrErrRel, y.Overall_CorrErrRel);

        row.Seasonal_AnnualGlobalWeightEntropyNorm = s.AnnualGlobalWeightEntropyNorm;
        row.Yearly_AnnualGlobalWeightEntropyNorm = y.AnnualGlobalWeightEntropyNorm;
        row.Better_AnnualGlobalWeightEntropyNorm = betterIfGreater( ...
            s.AnnualGlobalWeightEntropyNorm, y.AnnualGlobalWeightEntropyNorm);

        rows = [rows; row]; %#ok<AGROW>
    end
end

pairTbl = rows;
end

function out = betterIfLess(a, b)
if a < b
    out = "Seasonal";
else
    out = "Yearly";
end
end

function out = betterIfGreater(a, b)
if a > b
    out = "Seasonal";
else
    out = "Yearly";
end
end

function budget = annualBudget(group, K)
if group == "Seasonal"
    budget = 4 * K;
else
    budget = K;
end
end

function value = localEntropyNorm(K, rawEntropy)
if K <= 1
    value = 1;
else
    value = rawEntropy / log(K);
end
end

function H = shannonEntropy(weights)
weights = double(weights(:));
weights = weights(weights > 0);
weights = weights / sum(weights);
H = -sum(weights .* log(weights));
end

function weights = loadAnnualWeights(tdPath, group)
S = load(tdPath, 'TD');
TD = S.TD;

if group == "Seasonal"
    weights = [];
    for s = 1:numel(TD.season)
        weights = [weights; double(TD.season(s).weightDays(:))]; %#ok<AGROW>
    end
else
    weights = double(TD.year.weightDays(:));
end
end

function tdPath = resolveTDFile(method, group, K, seasonalDir, yearlyDir)
token = methodToken(method);

if group == "Seasonal"
    pattern = sprintf('TD_%s_Seasonal_Krep%d.mat', token, K);
    folder = seasonalDir;
else
    pattern = sprintf('TD_%s_Yearly_Ktotal%d.mat', token, K);
    folder = yearlyDir;
end

files = dir(fullfile(folder, pattern));
if isempty(files)
    error('No TD file matched %s / %s / K=%d.', method, group, K);
end

[~, idx] = max([files.datenum]);
tdPath = fullfile(files(idx).folder, files(idx).name);
end

function token = methodToken(method)
switch char(method)
    case 'K-means'
        token = 'K_MEANS';
    case 'ISODATA'
        token = 'ISODATA';
    case 'K-I-ISODATA'
        token = 'K_I_ISODATA';
    case 'SW-MVK-ISODATA'
        token = 'SW_MVK_ISODATA';
    otherwise
        error('Unsupported method: %s', method);
end
end
