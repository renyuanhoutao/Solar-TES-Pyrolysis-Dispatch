function out = build_critical_lambda_threshold_table_v2(analysisMode, opts)
%BUILD_CRITICAL_LAMBDA_THRESHOLD_TABLE_V2 Export critical lambda coefficients.

if nargin < 2 || isempty(opts)
    opts = struct();
end

p=paper_paths();thisDir=p.out;
excelDir = getOpt(opts, 'excelDir', fullfile(thisDir, 'Sensitive_results'));
targetKrep = getOpt(opts, 'targetKrep', 2);
saveExcel = getOpt(opts, 'saveExcel', true);

if ~exist(excelDir, 'dir')
    mkdir(excelDir);
end

seasonalFiles = getOpt(opts, 'seasonalFiles', {
    fullfile(thisDir, 'paired_seasonal', 'metrics_Seasonal_Krep1.csv')
    fullfile(thisDir, 'paired_seasonal', 'metrics_Seasonal_Krep2.csv')
    fullfile(thisDir, 'paired_seasonal', 'metrics_Seasonal_Krep3.csv')
    });

yearlyFiles = getOpt(opts, 'yearlyFiles', {
    fullfile(thisDir, 'scenarios', 'metrics_Yearly_Ktotal4.csv')
    fullfile(thisDir, 'scenarios', 'metrics_Yearly_Ktotal8.csv')
    fullfile(thisDir, 'scenarios', 'metrics_Yearly_Ktotal12.csv')
    });

Ts = standardizeScenarioTable(readMetricFiles(seasonalFiles), "Seasonal");

switch string(analysisMode)
    case "seasonal_krep"
        Tscore = Ts;
        thresholdTable = buildSeasonalKrepTable(Tscore, targetKrep);
        excelName = 'Sensitivity_1_Seasonal_Krep3_vs_Krep2_critical_coefficients.xlsx';

    case "seasonal_yearly_high_vs_mid"
        Ty = standardizeScenarioTable(readMetricFiles(yearlyFiles), "Yearly");
        Tscore = buildFairBudgetTable(Ts, Ty);
        thresholdTable = buildSeasonalYearlyHighVsMidTable(Tscore, targetKrep);
        excelName = 'Sensitivity_2_SeasonalYearly_High_vs_MidBudget_critical_coefficients.xlsx';

    case "candidates_vs_reference"
        Ty = standardizeScenarioTable(readMetricFiles(yearlyFiles), "Yearly");
        Tscore = buildFairBudgetTable(Ts, Ty);
        thresholdTable = buildCandidatesVsReferenceTable(Tscore, targetKrep);
        excelName = 'Sensitivity_3_Candidates_vs_Seasonal_SWMVK_Krep2_critical_coefficients.xlsx';

    otherwise
        error('Unknown analysisMode: %s', string(analysisMode));
end

excelFile = fullfile(excelDir, excelName);

if saveExcel
    if isfile(excelFile)
        error('Output workbook already exists. Use a fresh output folder.');
    end

    writetable(thresholdTable, excelFile, 'Sheet', 'critical_coefficients');
    fprintf('[Saved] %s\n', excelFile);
else
    excelFile = '';
end

out = struct();
out.thresholdTable = thresholdTable;
out.excelFile = excelFile;
end

function thresholdTable = buildSeasonalKrepTable(Tscore, targetKrep)

Tscore.PerfScore = computeBaseScores(Tscore);
methodList = ["K-means", "ISODATA", "K-I-ISODATA", "SW-MVK-ISODATA"];
methodLabels = ["KM", "ISO", "K-l-ISO", "SW-MVK"];
thresholdTable = emptyThresholdTable();

for m = 1:numel(methodList)
    method = methodList(m);
    rowA = requireScenarioRow(Tscore, "Seasonal", method, 3, NaN);
    rowB = requireScenarioRow(Tscore, "Seasonal", method, 2, NaN);

    thresholdTable = appendThresholdRow(thresholdTable, ...
        "Seasonal-only Krep sensitivity", "Seasonal", methodLabels(m), method, ...
        "Seasonal | Krep=3 vs Krep=2", "Seasonal-only", ...
        rowA.PerfScore, rowB.PerfScore, ...
        abs(rowA.Krep - targetKrep), abs(rowB.Krep - targetKrep));
end
end

function thresholdTable = buildSeasonalYearlyHighVsMidTable(Tscore, targetKrep)

Tscore.PerfScore = computeBaseScores(Tscore);
methodList = ["K-means", "ISODATA", "K-I-ISODATA", "SW-MVK-ISODATA"];
methodLabels = ["KM", "ISO", "K-l-ISO", "SW-MVK"];
thresholdTable = emptyThresholdTable();

for m = 1:numel(methodList)
    method = methodList(m);

    rowA = requireScenarioRow(Tscore, "Seasonal", method, 3, NaN);
    rowB = requireScenarioRow(Tscore, "Seasonal", method, 2, NaN);
    thresholdTable = appendThresholdRow(thresholdTable, ...
        "High-budget vs intermediate-budget sensitivity", "Seasonal", ...
        methodLabels(m), method, "Seasonal | Krep=3 vs Krep=2", ...
        "Seasonal + Yearly common normalization", ...
        rowA.PerfScore, rowB.PerfScore, ...
        abs(rowA.Krep - targetKrep), abs(rowB.Krep - targetKrep));

    rowA = requireScenarioRow(Tscore, "Yearly", method, NaN, 12);
    rowB = requireScenarioRow(Tscore, "Yearly", method, NaN, 8);
    thresholdTable = appendThresholdRow(thresholdTable, ...
        "High-budget vs intermediate-budget sensitivity", "Yearly", ...
        methodLabels(m), method, "Yearly | Ktotal=12 vs Ktotal=8", ...
        "Seasonal + Yearly common normalization", ...
        rowA.PerfScore, rowB.PerfScore, ...
        abs(rowA.Krep - targetKrep), abs(rowB.Krep - targetKrep));
end
end

function thresholdTable = buildCandidatesVsReferenceTable(Tscore, targetKrep)

Tscore.PerfScore = computeBaseScores(Tscore);
methodList = ["K-means", "ISODATA", "K-I-ISODATA", "SW-MVK-ISODATA"];
methodLabels = ["KM", "ISO", "K-l-ISO", "SW-MVK"];
thresholdTable = emptyThresholdTable();

rowB = requireScenarioRow(Tscore, "Seasonal", "SW-MVK-ISODATA", 2, NaN);
distB = abs(rowB.Krep - targetKrep);

for strategy = ["Seasonal", "Yearly"]
    for m = 1:numel(methodList)
        method = methodList(m);

        if strategy == "Seasonal"
            rowA = requireScenarioRow(Tscore, strategy, method, 3, NaN);
            comparedScenarios = sprintf( ...
                'Seasonal | %s | Krep=3 vs Seasonal | SW-MVK | Krep=2', ...
                methodLabels(m));
        else
            rowA = requireScenarioRow(Tscore, strategy, method, NaN, 12);
            comparedScenarios = sprintf( ...
                'Yearly | %s | Ktotal=12 vs Seasonal | SW-MVK | Krep=2', ...
                methodLabels(m));
        end

        thresholdTable = appendThresholdRow(thresholdTable, ...
            "Candidate vs reference sensitivity", strategy, ...
            methodLabels(m), method, string(comparedScenarios), ...
            "Seasonal + Yearly common normalization", ...
            rowA.PerfScore, rowB.PerfScore, ...
            abs(rowA.Krep - targetKrep), distB);
    end
end
end

function T = appendThresholdRow(T, analysisType, strategy, methodLabel, ...
        method, comparedScenarios, normalizationScope, s0A, s0B, distA, distB)

deltaS0 = s0A - s0B;
deltaDist = distA - distB;

if abs(deltaDist) < 1e-12
    lambdaStar = NaN;
    interpretation = ...
        "No lambda-dependent crossing because the two compared schemes have the same penalty distance.";
else
    lambdaStar = deltaS0 / deltaDist;

    if lambdaStar < 0
        interpretation = "The candidate is already worse than the reference at lambda = 0.";
    else
        interpretation = ...
            "The two compared schemes have identical compactness-aware scores at lambda = Lambda_star.";
    end
end

row = table( ...
    string(analysisType), string(strategy), string(methodLabel), string(method), ...
    string(comparedScenarios), string(normalizationScope), ...
    double(s0A), double(s0B), double(deltaS0), ...
    double(distA), double(distB), double(deltaDist), double(lambdaStar), ...
    string(interpretation), ...
    'VariableNames', T.Properties.VariableNames);

T = [T; row];
end

function T = emptyThresholdTable()

T = table( ...
    strings(0, 1), strings(0, 1), strings(0, 1), strings(0, 1), ...
    strings(0, 1), strings(0, 1), ...
    zeros(0, 1), zeros(0, 1), zeros(0, 1), ...
    zeros(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), strings(0, 1), ...
    'VariableNames', { ...
        'AnalysisType', 'Strategy', 'MethodLabel', 'Method', ...
        'ComparedScenarios', 'NormalizationScope', ...
        'S0_A', 'S0_B', 'DeltaS0', ...
        'PenaltyDistance_A', 'PenaltyDistance_B', ...
        'DeltaPenaltyDistance', 'Lambda_star', 'Interpretation'});
end

function row = requireScenarioRow(T, strategy, method, krep, ktotal)

idx = T.ScenarioType == string(strategy) & T.Method == string(method);

if isfinite(krep)
    idx = idx & T.Krep == krep;
end

if isfinite(ktotal)
    idx = idx & T.Ktotal == ktotal;
end

row = T(idx, :);

if isempty(row)
    error('Required scenario row is missing: strategy=%s, method=%s, Krep=%g, Ktotal=%g.', ...
        strategy, method, krep, ktotal);
end

row = row(1, :);
end

function Tall = buildFairBudgetTable(Ts, Ty)

budgetPairs = [1 4; 2 8; 3 12];
methodList = ["K-means", "ISODATA", "K-I-ISODATA", "SW-MVK-ISODATA"];
Tall = Ts([], :);

for b = 1:size(budgetPairs, 1)
    for m = 1:numel(methodList)
        rowS = requireScenarioRow(Ts, "Seasonal", methodList(m), budgetPairs(b, 1), NaN);
        rowY = requireScenarioRow(Ty, "Yearly", methodList(m), NaN, budgetPairs(b, 2));
        Tall = [Tall; rowS; rowY]; %#ok<AGROW>
    end
end
end

function T = readMetricFiles(fileList)

T = table();

for i = 1:numel(fileList)
    file = fileList{i};

    if ~isfile(file)
        error('Required input CSV file not found: %s', file);
    end

    T = [T; readtable(file)]; %#ok<AGROW>
end
end

function T = standardizeScenarioTable(Traw, scenarioType)

T = Traw;
requiredCols = {'Method', 'Overall_MeanNRMSE_Mu', 'Overall_MeanNRMSE_Var', ...
    'Overall_JointCovErrRel', 'Overall_CorrErrRel', 'Overall_WeightEntropy'};

for i = 1:numel(requiredCols)
    if ~ismember(requiredCols{i}, T.Properties.VariableNames)
        error('Input table is missing required column: %s', requiredCols{i});
    end
end

T.ScenarioType = repmat(string(scenarioType), height(T), 1);
T.Method = string(T.Method);

if scenarioType == "Seasonal"
    if ismember('Krep', T.Properties.VariableNames)
        T.Krep = double(T.Krep);
    elseif ismember('K', T.Properties.VariableNames)
        T.Krep = double(T.K);
    else
        error('Seasonal input table must contain Krep or K.');
    end

    T.Ktotal = 4 * T.Krep;
else
    if ismember('Ktotal', T.Properties.VariableNames)
        T.Ktotal = double(T.Ktotal);
    elseif ismember('AnnualRepCount', T.Properties.VariableNames)
        T.Ktotal = double(T.AnnualRepCount);
    elseif ismember('K', T.Properties.VariableNames)
        T.Ktotal = double(T.K);
    elseif ismember('Krep', T.Properties.VariableNames)
        T.Ktotal = double(T.Krep);
    else
        error('Yearly input table must contain Ktotal, AnnualRepCount, K, or Krep.');
    end

    T.Krep = T.Ktotal / 4;
end
end

function perfScore = computeBaseScores(T)

metricRaw = [ ...
    T.Overall_MeanNRMSE_Mu, ...
    T.Overall_MeanNRMSE_Var, ...
    T.Overall_JointCovErrRel, ...
    T.Overall_CorrErrRel, ...
    T.Overall_WeightEntropy];

Z = zeros(height(T), 5);

for j = 1:4
    Z(:, j) = normalizeLowerBetter(metricRaw(:, j));
end

Z(:, 5) = normalizeHigherBetter(metricRaw(:, 5));
perfScore = mean(Z, 2, 'omitnan');
end

function s = normalizeLowerBetter(x)

mn = min(x);
mx = max(x);

if abs(mx - mn) < eps
    s = ones(size(x));
else
    s = (mx - x) ./ (mx - mn);
end
end

function s = normalizeHigherBetter(x)

mn = min(x);
mx = max(x);

if abs(mx - mn) < eps
    s = ones(size(x));
else
    s = (x - mn) ./ (mx - mn);
end
end

function val = getOpt(opts, name, defaultVal)

if isstruct(opts) && isfield(opts, name) && ~isempty(opts.(name))
    val = opts.(name);
else
    val = defaultVal;
end
end
