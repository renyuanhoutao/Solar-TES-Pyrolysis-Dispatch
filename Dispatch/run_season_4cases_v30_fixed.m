function RES = run_season_4cases_v30_fixed(TD_FILE, seasonID, repID, saveDir, fileTag, runOptions)
% Case A (no pyrolysis), B (fixed), C (flexible), D (dual-temperature).
% Inputs: generated TD file, season index, representative index and run options.
if nargin < 1 || isempty(TD_FILE)
    error('必须提供 TD_FILE，例如：run_season_4cases_v30_fixed(''TD_xxx.mat'',1,1)');
end
if nargin < 2 || isempty(seasonID)
    seasonID = 1;
end
if nargin < 3 || isempty(repID)
    repID = 1;
end
if nargin < 4 || isempty(saveDir)
    saveDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'outputs','baseline');
end
if nargin < 5 || isempty(fileTag)
    [~, fileTag, ~] = fileparts(TD_FILE);
end
if nargin < 6 || isempty(runOptions)
    runOptions = struct();
end

[seasonNameZh, seasonNameEn] = local_season_name(seasonID);
paramTag = sprintf('paper_summary_v35_%s_PowerLedWinter', seasonNameEn);

fprintf('\n================= %s 4 Case 对比开始 =================\n', seasonNameZh);
fprintf('当前参数集：%s\n', paramTag);

if ~isfile(TD_FILE)
    error('找不到典型日文件：%s', TD_FILE);
end
if ~exist(saveDir, 'dir')
    error('Please specify an existing output directory.');
end

%% ---------------------- 参数区 ----------------------
opts = struct();

% ========= 容量参数 =========
opts.PV_max        = 4200;   % kW
opts.WT_max        = 2800;   % kW
opts.CSP_max       = 4200;   % kW_th

% ========= 电转热 / TES =========
opts.eta_e2TES     = 0.90;

% ========= 单层TES（A/B/C） =========
opts.TES_cap       = 2.8e4;   % kWh_th
opts.TES_init_frac = 0.28;
opts.TES_ch_max    = 3400;
opts.TES_dis_max   = 3300;

% ========= 双层TES（D） =========
opts.HT_cap        = 2.5e4;
opts.MT_cap        = 1.8e4;
opts.HT_init_frac  = 0.28;
opts.MT_init_frac  = 0.16;
opts.HT_ch_max     = 3200;
opts.HT_dis_max    = 3400;
opts.MT_ch_max     = 3400;
opts.MT_dis_max    = 3400;
opts.eta_ht2mt     = 0.985;

% ========= 热解 / CCHP / 负荷侧 =========
opts.betaB_base = 0.18;

opts.betaC_base           = 0.18;
opts.betaC_max            = 0.55;
opts.Q_pyro_min_caseC     = 0;
opts.Q_pyro_max_caseC     = 9500;
opts.Q_pyro_ramp_up_caseC = 300;
opts.Q_pyro_ramp_dn_caseC = 300;

opts.q_pyro_base_profile  = [];
opts.pyro_flex_up_caseC   = 250;
opts.pyro_flex_dn_caseC   = 100;

opts.Q_pyro_min_caseD      = 0;
opts.Q_pyro_max_caseD      = 11000;
opts.betaD_min             = 0.18;
opts.q_pyro_base_profile_D = [];
opts.pyro_flex_up_caseD    = 350;
opts.pyro_flex_dn_caseD    = 150;

opts.phiCool_A = 0.00;
opts.phiCool_B = 0.10;
opts.phiCool_C = 0.25;
opts.phiCool_D = 0.40;

opts.Q_pyro_max    = 4500;
opts.Q_cchp_max    = 5000;
opts.Q_heat_max    = 4500;
opts.Q_boiler_max  = 0;
opts.Q_cool_ec_max = 4500;

opts.COP_ec        = 2.8;
opts.eta_eh        = 1.0;

% ========= 可调比例 CCHP 参数 =========
opts.eta_base      = 0.38;
opts.COP_abs       = 0.90;
opts.lambda_min    = 0.00;
opts.lambda_max    = 0.60;
opts.mu_min        = 0.00;
opts.mu_max        = 1.00;
opts.Ramp_lambda   = 0.15;
opts.Ramp_mu       = 0.15;

opts.eta_cchp_e    = 0.18;
opts.eta_cchp_h    = 0.45;
opts.eta_cchp_c    = 0.25;
opts.eta_boiler    = 0.90;

% ========= 负荷接口 =========
opts.load_interface_mode = 'external_function';
opts.load_function_name  = local_pick_load_function();
opts.load_function_opts  = struct();
opts.load_function_opts.scaleFactor    = 1.0;
opts.load_function_opts.buildingType   = 'campus';
opts.load_function_opts.loadMode       = 'hybrid';
opts.load_function_opts.flexLevel      = 1.0;
opts.load_function_opts.hybridAlpha_e  = 0.60;
opts.load_function_opts.hybridAlpha_h  = 0.50;
opts.load_function_opts.hybridAlpha_c  = 0.60;
opts.load_function_opts.hybridAlpha_g  = 0.45;

opts.load_function_opts.seasonElecScale   = [1.00, 1.00, 1.00, 0.94];
opts.load_function_opts.seasonHeatScale   = [0.95, 0.60, 0.95, 0.78];
opts.load_function_opts.seasonCoolScale   = [0.90, 1.10, 1.00, 0.10];
opts.load_function_opts.seasonGasScale    = [0.5, 0.70, 0.70, 0.49];

opts.load_function_opts.springMiddayHeatRelief = 0.18;
opts.load_function_opts.springMiddayHeatWidth  = 3.2;
opts.load_function_opts.springEveningHeatBoost = 0.10;
opts.load_function_opts.springMorningHeatBoost = 0.08;
opts.load_function_opts.springNoonCoolBoost    = 0.18;
opts.load_function_opts.springNoonElecBoost    = 0.08;
opts.load_function_opts.springKeepTotal        = false;
opts.load_function_opts.winterMiddayRelief = 0.34;
opts.load_function_opts.winterMiddayWidth  = 4.2;
opts.load_function_opts.winterMorningHeatBoost = 0.16;
opts.load_function_opts.winterEveningHeatBoost = 0.22;
opts.load_function_opts.winterGasPeakBoost     = 0.16;
opts.load_function_opts.winterGasMiddayRelief = 0.22;
opts.load_function_opts.winterGasMiddayWidth  = 3.8;
opts.load_function_opts.winterGasMorningBoost = 0.13;
opts.load_function_opts.winterGasEveningBoost = 0.18;
opts.load_function_opts.winterGasKeepTotal    = false;
opts.load_function_opts.winterKeepTotal       = false;

opts.manual_load_profile = struct('P_e',[],'P_h',[],'P_c',[],'P_g',[]);

opts.apply_post_load_adjustment = false;
opts.elec_load_scale_by_season  = [1.00, 1.00, 1.00, 0.95];
opts.heat_load_scale_by_season  = [1.00, 1.00, 1.00, 0.72];
opts.cool_load_scale_by_season  = [1.00, 1.00, 1.00, 0.35];
opts.gas_load_scale_by_season   = [1.00, 1.00, 1.00, 0.88];
opts.winter_heat_midday_relief  = 0.18;
opts.winter_heat_midday_width   = 3.5;
opts.winter_heat_shape_keep_total = false;

% ========= 按季节自动调整参数 =========
opts = local_apply_season_preset(opts, seasonID);

% ========= 冬季最终手动覆盖 =========
if seasonID == 4
    opts.load_function_opts.seasonHeatScale = [0.95, 0.60, 0.95, 0.62];
    opts.load_function_opts.seasonGasScale  = [0.92, 1.00, 1.00, 0.45];

    opts.CSP_max    = 5800;
    opts.Q_cchp_max = 7200;

    opts.lambda_min_ABC       = 0.20;
    opts.lambda_max_ABC       = 0.72;
    opts.eta_base_ABC         = 0.44;
    opts.C_cchp_e_credit_ABC  = 0.02;

    opts.Q_pyro_min_caseC     = 600;
    opts.Q_pyro_max_caseC     = 1800;
    opts.Q_pyro_ramp_up_caseC = 220;
    opts.Q_pyro_ramp_dn_caseC = 220;
    opts.pyro_flex_up_caseC   = 160;
    opts.pyro_flex_dn_caseC   = 220;

    opts.lambda_min_D         = 0.24;
    opts.lambda_max_D         = 0.78;
    opts.eta_base_D           = 0.54;
    opts.C_cchp_e_credit_D    = 0.04;

    opts.Q_pyro_min_caseD     = 1100;
    opts.Q_pyro_max_caseD     = 2200;
    opts.pyro_flex_up_caseD   = 220;
    opts.pyro_flex_dn_caseD   = 300;

    opts.eta_ht2mt            = 0.97;
end

% ========= 风电 =========
opts.hubH          = 80;
opts.alpha_ws      = 0.14;
opts.v_ci          = 2.5;
opts.v_r           = 9.0;
opts.v_co          = 20.0;

% ========= 价格参数 =========
opts.price_e_buy   = 0.62;
opts.price_e_sell  = 0.18;
opts.price_g_buy   = 0.32;
opts.price_g_sell  = 0.20;

% ========= 弃电/弃热惩罚 =========
opts.C_pv_curt     = 0.05;
opts.C_wt_curt     = 0.05;
opts.C_csp_dump    = 0.05;

% ========= 热解价值与碳 =========
opts.price_char      = 1.35;
opts.price_liq       = 0.55;
opts.price_feedstock = 1.00;

opts.char_yield_kg = 0.12;
opts.liq_yield_kg  = 0.10;
opts.gas_yield_kWh = 0.22;
opts.char_seq_tkg  = 0.0015;

opts.EF_grid       = 0.00072;
opts.EF_gas        = 0.000202;
opts.price_co2_lin = 60;

% ========= 其他 =========
opts.scaleFactor   = 1.0;
opts.Sell_max      = 0;
opts.allowGasSell  = false;
opts.LogToConsole  = 0;
opts.TimeLimit     = 120;
opts.makeFig       = false;
opts.saveResult    = true;
opts.verbose       = true;
opts.C_cchp_e_credit = getfield_with_default(opts,'C_cchp_e_credit',0.00);
opts = local_merge_structs(opts, runOptions);
makeFig    = getfield_with_default(opts, 'makeFig', true);
saveResult = getfield_with_default(opts, 'saveResult', true);
verbose    = getfield_with_default(opts, 'verbose', true);

%% ---------------------- 求解 4 个 Case ----------------------
if verbose, fprintf('\n------------- Running Case A -------------\n'); end
outA = IES_caseABC_singleTES_v22_fixed(TD_FILE, seasonID, repID, 'A', opts);

if verbose, fprintf('\n------------- Running Case B -------------\n'); end
outB = IES_caseABC_singleTES_v22_fixed(TD_FILE, seasonID, repID, 'B', opts);

optsC = opts;
optsC.q_pyro_base_profile = outB.ts.Q_pyro(:);

if verbose, fprintf('\n------------- Running Case C -------------\n'); end
outC = IES_caseABC_singleTES_v22_fixed(TD_FILE, seasonID, repID, 'C', optsC);

optsD = opts;
optsD.q_pyro_base_profile_D = outB.ts.Q_pyro(:);

if verbose, fprintf('\n------------- Running Case D -------------\n'); end
outD = IES_caseD_dualTES_v22_fixed(TD_FILE, seasonID, repID, optsD);

caseLabels = {'Case A','Case B','Case C','Case D'};

%% ---------------------- 提取核心指标 ----------------------
CaseName      = string(caseLabels(:));
Status        = string({outA.status; outB.status; outC.status; outD.status});

TotalCost     = [outA.totalCost; outB.totalCost; outC.totalCost; outD.totalCost];
CarbonTotal   = [outA.metrics.CO2_total; outB.metrics.CO2_total; outC.metrics.CO2_total; outD.metrics.CO2_total];
GridBuy       = [outA.metrics.GridBuy; outB.metrics.GridBuy; outC.metrics.GridBuy; outD.metrics.GridBuy];
NGBuy         = [outA.metrics.NGBuy; outB.metrics.NGBuy; outC.metrics.NGBuy; outD.metrics.NGBuy];
Qpyro         = [outA.metrics.Qpyro; outB.metrics.Qpyro; outC.metrics.Qpyro; outD.metrics.Qpyro];
Qcchp         = [outA.metrics.Qcchp; outB.metrics.Qcchp; outC.metrics.Qcchp; outD.metrics.Qcchp];
PVtoTES       = [outA.metrics.PVtoTES; outB.metrics.PVtoTES; outC.metrics.PVtoTES; outD.metrics.PVtoTES];
WTtoTES       = [outA.metrics.WTtoTES; outB.metrics.WTtoTES; outC.metrics.WTtoTES; outD.metrics.WTtoTES];
CurtTotal     = [outA.metrics.CurtTotal; outB.metrics.CurtTotal; outC.metrics.CurtTotal; outD.metrics.CurtTotal];

% ===== 新增：CSP 相关 =====
CSPtoStore = [ ...
    local_get_csp_to_store(outA); ...
    local_get_csp_to_store(outB); ...
    local_get_csp_to_store(outC); ...
    local_get_csp_to_store(outD)  ...
    ];

CSPdump = [ ...
    local_get_csp_dump(outA); ...
    local_get_csp_dump(outB); ...
    local_get_csp_dump(outC); ...
    local_get_csp_dump(outD)  ...
    ];

CurtTotalAll = CurtTotal + CSPdump;

Char_kg       = [outA.metrics.Char_kg; outB.metrics.Char_kg; outC.metrics.Char_kg; outD.metrics.Char_kg];
Liquid_kg     = [outA.metrics.Liquid_kg; outB.metrics.Liquid_kg; outC.metrics.Liquid_kg; outD.metrics.Liquid_kg];
Gas_kWh       = [outA.metrics.Gas_kWh; outB.metrics.Gas_kWh; outC.metrics.Gas_kWh; outD.metrics.Gas_kWh];

TESGapInfo = [outA.metrics.TES_terminal_gap; ...
              outB.metrics.TES_terminal_gap; ...
              outC.metrics.TES_terminal_gap; ...
              outD.metrics.HT_terminal_gap];

TESGapInfo2 = [0; 0; 0; outD.metrics.MT_terminal_gap];

%% ---------------------- 表1：绝对值汇总表 ----------------------
T_abs = table(CaseName, Status, ...
              TotalCost, CarbonTotal, GridBuy, NGBuy, ...
              Qpyro, Qcchp, PVtoTES, WTtoTES, CSPtoStore, CSPdump, CurtTotal, CurtTotalAll, ...
              Char_kg, Liquid_kg, Gas_kWh, ...
              TESGapInfo, TESGapInfo2);

disp(' ');
disp('================= 表1 绝对值汇总表（论文主表） =================');
disp(T_abs);

%% ---------------------- 表2：相对 Case A 的变化表 ----------------------
baseID = 1;

dCost    = TotalCost   - TotalCost(baseID);
dCarbon  = CarbonTotal - CarbonTotal(baseID);
dGrid    = GridBuy     - GridBuy(baseID);
dGasBuy  = NGBuy       - NGBuy(baseID);
dCurt    = CurtTotal   - CurtTotal(baseID);
dQpyro   = Qpyro       - Qpyro(baseID);
dChar    = Char_kg     - Char_kg(baseID);
dLiquid  = Liquid_kg   - Liquid_kg(baseID);
dGasProd = Gas_kWh     - Gas_kWh(baseID);

CostChangeDesc    = local_change_desc_vector(TotalCost,   TotalCost(baseID));
CarbonChangeDesc  = local_change_desc_vector(CarbonTotal, CarbonTotal(baseID));
GridChangeDesc    = local_change_desc_vector(GridBuy,     GridBuy(baseID));
GasBuyChangeDesc  = local_change_desc_vector(NGBuy,       NGBuy(baseID));
CurtChangeDesc    = local_change_desc_vector(CurtTotal,   CurtTotal(baseID));
QpyroChangeDesc   = local_change_desc_vector(Qpyro,       Qpyro(baseID));
CharChangeDesc    = local_change_desc_vector(Char_kg,     Char_kg(baseID));
LiquidChangeDesc  = local_change_desc_vector(Liquid_kg,   Liquid_kg(baseID));
GasProdChangeDesc = local_change_desc_vector(Gas_kWh,     Gas_kWh(baseID));

T_change = table(CaseName, ...
                 dCost,    CostChangeDesc, ...
                 dCarbon,  CarbonChangeDesc, ...
                 dGrid,    GridChangeDesc, ...
                 dGasBuy,  GasBuyChangeDesc, ...
                 dCurt,    CurtChangeDesc, ...
                 dQpyro,   QpyroChangeDesc, ...
                 dChar,    CharChangeDesc, ...
                 dLiquid,  LiquidChangeDesc, ...
                 dGasProd, GasProdChangeDesc);

disp(' ');
disp('================= 表2 相对 Case A 的变化表 =================');
disp(T_change);

%% ---------------------- 表3：论文式改善量摘要 ----------------------
Improvement_Cost_abs   = TotalCost(baseID)   - TotalCost;
Improvement_Carbon_abs = CarbonTotal(baseID) - CarbonTotal;
Improvement_Gas_abs    = NGBuy(baseID)       - NGBuy;
Increase_Qpyro_abs     = Qpyro               - Qpyro(baseID);
Increase_Char_abs      = Char_kg             - Char_kg(baseID);
Increase_Liquid_abs    = Liquid_kg           - Liquid_kg(baseID);
Increase_GasProd_abs   = Gas_kWh             - Gas_kWh(baseID);

Improvement_Cost_desc   = local_improvement_desc_vector(TotalCost,   TotalCost(baseID),   'min');
Improvement_Carbon_desc = local_improvement_desc_vector(CarbonTotal, CarbonTotal(baseID), 'min');
Improvement_Gas_desc    = local_improvement_desc_vector(NGBuy,       NGBuy(baseID),       'min');
Increase_Qpyro_desc     = local_improvement_desc_vector(Qpyro,       Qpyro(baseID),       'max');
Increase_Char_desc      = local_improvement_desc_vector(Char_kg,     Char_kg(baseID),     'max');
Increase_Liquid_desc    = local_improvement_desc_vector(Liquid_kg,   Liquid_kg(baseID),   'max');
Increase_GasProd_desc   = local_improvement_desc_vector(Gas_kWh,     Gas_kWh(baseID),     'max');

T_paper = table(CaseName, ...
                Improvement_Cost_abs,   Improvement_Cost_desc, ...
                Improvement_Carbon_abs, Improvement_Carbon_desc, ...
                Improvement_Gas_abs,    Improvement_Gas_desc, ...
                Increase_Qpyro_abs,     Increase_Qpyro_desc, ...
                Increase_Char_abs,      Increase_Char_desc, ...
                Increase_Liquid_abs,    Increase_Liquid_desc, ...
                Increase_GasProd_abs,   Increase_GasProd_desc);

disp(' ');
disp('================= 表3 论文式改善量摘要 =================');
disp(T_paper);

%% ---------------------- 单场景排名 ----------------------
gridTolAbs = 1e-3;
GridBuy_eff = GridBuy;
if max(GridBuy) - min(GridBuy) <= gridTolAbs
    GridBuy_eff(:) = mean(GridBuy);
end

[~, idx_cost]   = sort(TotalCost,   'ascend');
[~, idx_carbon] = sort(CarbonTotal, 'ascend');
[~, idx_grid]   = sort(GridBuy_eff, 'ascend');
[~, idx_gas]    = sort(NGBuy,       'ascend');
[~, idx_char]   = sort(Char_kg,     'descend');
[~, idx_liq]    = sort(Liquid_kg,   'descend');
[~, idx_gasprd] = sort(Gas_kWh,     'descend');

fprintf('================= 单场景指标排名 =================\n');
fprintf('成本（低优）      : %s > %s > %s > %s\n', caseLabels{idx_cost(1)}, caseLabels{idx_cost(2)}, caseLabels{idx_cost(3)}, caseLabels{idx_cost(4)});
fprintf('碳排（低优）      : %s > %s > %s > %s\n', caseLabels{idx_carbon(1)}, caseLabels{idx_carbon(2)}, caseLabels{idx_carbon(3)}, caseLabels{idx_carbon(4)});
if max(GridBuy) - min(GridBuy) <= gridTolAbs
    fprintf('购电（低优）      : 各 Case 基本相同（容差内视为并列）\n');
else
    fprintf('购电（低优）      : %s > %s > %s > %s\n', caseLabels{idx_grid(1)}, caseLabels{idx_grid(2)}, caseLabels{idx_grid(3)}, caseLabels{idx_grid(4)});
end
fprintf('购气（低优）      : %s > %s > %s > %s\n', caseLabels{idx_gas(1)}, caseLabels{idx_gas(2)}, caseLabels{idx_gas(3)}, caseLabels{idx_gas(4)});
fprintf('生物炭（高优）    : %s > %s > %s > %s\n', caseLabels{idx_char(1)}, caseLabels{idx_char(2)}, caseLabels{idx_char(3)}, caseLabels{idx_char(4)});
fprintf('液体产物（高优）  : %s > %s > %s > %s\n', caseLabels{idx_liq(1)}, caseLabels{idx_liq(2)}, caseLabels{idx_liq(3)}, caseLabels{idx_liq(4)});
fprintf('热解气（高优）    : %s > %s > %s > %s\n', caseLabels{idx_gasprd(1)}, caseLabels{idx_gasprd(2)}, caseLabels{idx_gasprd(3)}, caseLabels{idx_gasprd(4)});

%% ---------------------- 单场景综合得分 ----------------------
score_cost   = local_score_min(TotalCost);
score_carbon = local_score_min(CarbonTotal);
score_grid   = local_score_min(GridBuy_eff);
score_gas    = local_score_min(NGBuy);
score_char   = local_score_max(Char_kg);
score_liq    = local_score_max(Liquid_kg);
score_gasprd = local_score_max(Gas_kWh);

ScoreMatrix = [score_cost, score_carbon, score_grid, score_gas, ...
               score_char, score_liq, score_gasprd];
CompositeScore = mean(ScoreMatrix,2) * 100;

T_score = table(CaseName, ...
                score_cost, score_carbon, score_grid, score_gas, ...
                score_char, score_liq, score_gasprd, ...
                CompositeScore);

disp(' ');
disp('================= 表4 单场景综合得分（描述性） =================');
disp(T_score);

[~, idx_comp] = sort(CompositeScore, 'descend');
fprintf('单场景综合得分排序：%s > %s > %s > %s\n', ...
    caseLabels{idx_comp(1)}, caseLabels{idx_comp(2)}, caseLabels{idx_comp(3)}, caseLabels{idx_comp(4)});

%% ---------------------- 单场景支配关系判断 ----------------------
minMat = [TotalCost, CarbonTotal, GridBuy_eff, NGBuy];
maxMat = [Char_kg, Liquid_kg, Gas_kWh];
domMatrix = false(4,4);

for i = 1:4
    for j = 1:4
        if i == j
            continue;
        end
        condMin = all(minMat(i,:) <= minMat(j,:) + 1e-6);
        condMax = all(maxMat(i,:) >= maxMat(j,:) - 1e-6);
        strict1 = any(minMat(i,:) < minMat(j,:) - 1e-9);
        strict2 = any(maxMat(i,:) > maxMat(j,:) + 1e-9);
        if condMin && condMax && (strict1 || strict2)
            domMatrix(i,j) = true;
        end
    end
end

fprintf('\n================= 单场景支配关系 =================\n');
hasDom = false;
for i = 1:4
    dominatedList = {};
    for j = 1:4
        if domMatrix(i,j)
            dominatedList{end+1} = caseLabels{j}; %#ok<AGROW>
        end
    end
    if ~isempty(dominatedList)
        hasDom = true;
        fprintf('%s 在当前场景下支配：%s\n', caseLabels{i}, strjoin(dominatedList, '，'));
    end
end
if ~hasDom
    fprintf('当前场景下未发现严格支配关系。\n');
end

%% ---------------------- 论文式自动结论输出 ----------------------
fprintf('\n================= 论文式单场景结论 =================\n');
bestCostCase   = caseLabels{idx_cost(1)};
bestCarbonCase = caseLabels{idx_carbon(1)};
bestCompCase   = caseLabels{idx_comp(1)};

fprintf(['在当前场景（%s，seasonID=%d, repID=%d）下，四种运行策略的比较结果表明：\n' ...
         '（1）在经济性方面，%s 的总运行成本最低，为 %.2f 元；\n' ...
         '（2）在低碳性方面，%s 的净碳排放最低，为 %.4f tCO2；\n' ...
         '（3）在描述性综合得分方面，%s 排名第一，综合得分为 %.2f。\n'], ...
         seasonNameZh, seasonID, repID, ...
         bestCostCase, min(TotalCost), ...
         bestCarbonCase, min(CarbonTotal), ...
         bestCompCase, max(CompositeScore));

fprintf('\n相对 Case A：\n');
for k = 2:4
    fprintf('%s：\n', caseLabels{k});
    fprintf('  成本变化：%s\n', Improvement_Cost_desc(k));
    fprintf('  碳排变化：%s\n', Improvement_Carbon_desc(k));
    fprintf('  购气变化：%s\n', Improvement_Gas_desc(k));
    fprintf('  热解量变化：%s\n', Increase_Qpyro_desc(k));
    fprintf('  炭产量变化：%s\n', Increase_Char_desc(k));
    fprintf('  液体产物变化：%s\n', Increase_Liquid_desc(k));
    fprintf('  热解气变化：%s\n', Increase_GasProd_desc(k));
end

fprintf('\n说明：本结论仅对应当前单一场景，若要形成“D优于C优于B优于A”的稳健结论，仍需扩展到多季节、多代表日及参数敏感性分析。\n');

%% ---------------------- TES 闭环误差检查 ----------------------
fprintf('\n================= TES 闭环误差检查 =================\n');
fprintf('Case A TES gap   = %.6e kWh\n', outA.metrics.TES_terminal_gap);
fprintf('Case B TES gap   = %.6e kWh\n', outB.metrics.TES_terminal_gap);
fprintf('Case C TES gap   = %.6e kWh\n', outC.metrics.TES_terminal_gap);
fprintf('Case D HT gap    = %.6e kWh\n', outD.metrics.HT_terminal_gap);
fprintf('Case D MT gap    = %.6e kWh\n', outD.metrics.MT_terminal_gap);

%% ---------------------- Figure 1 ----------------------
S0 = load(TD_FILE, 'TD');
TD = S0.TD;

if isfield(TD.season(seasonID), 'name')
    seasonNameRaw = TD.season(seasonID).name;
    if ischar(seasonNameRaw) || isstring(seasonNameRaw)
        sceneSeasonName = char(seasonNameRaw);
    else
        sceneSeasonName = seasonNameEn;
    end
else
    sceneSeasonName = seasonNameEn;
end

if isfield(TD.season(seasonID), 'weightDays') && numel(TD.season(seasonID).weightDays) >= repID
    weightDays = double(TD.season(seasonID).weightDays(repID));
else
    weightDays = NaN;
end

methodTag = 'UnknownMethod';
krepVal   = NaN;

if isfield(TD, 'meta')
    if isfield(TD.meta, 'method') && ~isempty(TD.meta.method)
        methodTag = char(string(TD.meta.method));
    end
    if isfield(TD.meta, 'Krep') && ~isempty(TD.meta.Krep)
        krepVal = double(TD.meta.Krep);
    end
end

if isnan(krepVal)
    if isfield(TD, 'season') && numel(TD.season) >= seasonID && isfield(TD.season(seasonID), 'ts')
        krepVal = numel(TD.season(seasonID).ts);
    end
end

methodKey = local_sanitize_name(methodTag);

RES = struct();
RES.meta.TD_FILE      = TD_FILE;
RES.meta.fileTag      = fileTag;
RES.meta.method       = methodTag;
RES.meta.methodKey    = methodKey;
RES.meta.Krep         = krepVal;
RES.meta.seasonID     = seasonID;
RES.meta.repID        = repID;
RES.meta.seasonNameZh = seasonNameZh;
RES.meta.seasonNameEn = seasonNameEn;
RES.meta.sceneSeason  = sceneSeasonName;
RES.meta.sceneLabel   = sprintf('%s-R%d', seasonNameEn, repID);
RES.meta.weightDays   = weightDays;
RES.meta.paramTag     = paramTag;
RES.meta.makeFig      = makeFig;
RES.meta.saveResult   = saveResult;
RES.meta.verbose      = verbose;

RES.caseLabels = caseLabels;
RES.outA = outA;
RES.outB = outB;
RES.outC = outC;
RES.outD = outD;

RES.tables.T_abs    = T_abs;
RES.tables.T_change = T_change;
RES.tables.T_paper  = T_paper;
RES.tables.T_score  = T_score;

RES.metrics.TotalCost      = TotalCost;
RES.metrics.CarbonTotal    = CarbonTotal;
RES.metrics.GridBuy        = GridBuy;
RES.metrics.NGBuy          = NGBuy;
RES.metrics.Qpyro          = Qpyro;
RES.metrics.Qcchp          = Qcchp;
RES.metrics.PVtoTES        = PVtoTES;
RES.metrics.WTtoTES        = WTtoTES;
RES.metrics.CSPtoStore     = CSPtoStore;
RES.metrics.CSPdump        = CSPdump;
RES.metrics.CurtTotal      = CurtTotal;      % 仅 PV + WT
RES.metrics.CurtTotalAll   = CurtTotalAll;   % PV + WT + CSP
RES.metrics.Char_kg        = Char_kg;
RES.metrics.Liquid_kg      = Liquid_kg;
RES.metrics.Gas_kWh        = Gas_kWh;
RES.metrics.CompositeScore = CompositeScore;

if ~isnan(krepVal)
    saveName = sprintf('ABCD_dispatch_%s_Krep%d_S%d_R%d_fixed.mat', ...
        methodKey, krepVal, seasonID, repID);
else
    saveName = sprintf('ABCD_dispatch_%s_S%d_R%d_fixed.mat', ...
        methodKey, seasonID, repID);
end

if saveResult
    assert(~isfile(fullfile(saveDir,saveName)), 'Refusing to overwrite an existing result.');
    RES.meta.balanceVersion = 'fixed - direct bus, power-to-heat counted once';
    save(fullfile(saveDir, saveName), 'RES', '-v7.3');
fprintf('\n结果已保存：%s\n', fullfile(saveDir, saveName));

end

end

%% =======================================================================
%% Summary and season-specific options
%% =======================================================================
function descVec = local_change_desc_vector(vec, baseVal)
n = numel(vec);
descVec = strings(n,1);
eps0 = 1e-9;

for k = 1:n
    if k == 1
        descVec(k) = "基准";
        continue;
    end

    x = vec(k);

    if abs(baseVal) <= eps0
        if abs(x) <= eps0
            descVec(k) = "0（两者均为0）";
        else
            descVec(k) = sprintf('N/A（基准=0；由0增至 %.4f）', x);
        end
    else
        pct = 100 * (x - baseVal) / baseVal;
        descVec(k) = sprintf('%+.3f%%', pct);
    end
end
end

function descVec = local_improvement_desc_vector(vec, baseVal, mode)
n = numel(vec);
descVec = strings(n,1);
eps0 = 1e-9;

for k = 1:n
    if k == 1
        descVec(k) = "基准";
        continue;
    end

    x = vec(k);

    switch lower(mode)
        case 'min'
            improvement = baseVal - x;
            if abs(baseVal) <= eps0
                if abs(x) <= eps0
                    descVec(k) = "无变化（基准与对比均为0）";
                elseif x > 0
                    descVec(k) = sprintf('由0增至 %.4f（该指标恶化；基准为0不计算百分比）', x);
                else
                    descVec(k) = sprintf('由0降至 %.4f（该指标改善；基准为0不计算百分比）', x);
                end
            else
                pct = 100 * improvement / baseVal;
                if improvement > eps0
                    descVec(k) = sprintf('降低 %.4f（%+.3f%%）', improvement, pct);
                elseif improvement < -eps0
                    descVec(k) = sprintf('升高 %.4f（%+.3f%%）', -improvement, pct);
                else
                    descVec(k) = "基本不变";
                end
            end

        case 'max'
            improvement = x - baseVal;
            if abs(baseVal) <= eps0
                if abs(x) <= eps0
                    descVec(k) = "无变化（基准与对比均为0）";
                elseif x > 0
                    descVec(k) = sprintf('增加 %.4f（基准为0，不计算百分比）', x);
                else
                    descVec(k) = sprintf('减少 %.4f（基准为0，不计算百分比）', -x);
                end
            else
                pct = 100 * improvement / baseVal;
                if improvement > eps0
                    descVec(k) = sprintf('增加 %.4f（%+.3f%%）', improvement, pct);
                elseif improvement < -eps0
                    descVec(k) = sprintf('降低 %.4f（%+.3f%%）', -improvement, pct);
                else
                    descVec(k) = "基本不变";
                end
            end

        otherwise
            error('Unknown mode = %s', mode);
    end
end
end

function s = local_score_min(x)
x = x(:);
xmin = min(x);
xmax = max(x);
if abs(xmax - xmin) <= 1e-12
    s = 0.5 * ones(size(x));
else
    s = (xmax - x) ./ (xmax - xmin);
end
end

function s = local_score_max(x)
x = x(:);
xmin = min(x);
xmax = max(x);
if abs(xmax - xmin) <= 1e-12
    s = 0.5 * ones(size(x));
else
    s = (x - xmin) ./ (xmax - xmin);
end
end

function [seasonNameZh, seasonNameEn] = local_season_name(seasonID)
switch seasonID
    case 1
        seasonNameZh = '春季'; seasonNameEn = 'Spring';
    case 2
        seasonNameZh = '夏季'; seasonNameEn = 'Summer';
    case 3
        seasonNameZh = '秋季'; seasonNameEn = 'Autumn';
    case 4
        seasonNameZh = '冬季'; seasonNameEn = 'Winter';
    otherwise
        error('seasonID 必须为 1~4');
end
end

function val = getfield_with_default(s, field, defaultVal)
if isstruct(s) && isfield(s, field)
    val = s.(field);
else
    val = defaultVal;
end
end

function out = local_merge_structs(base, override)
out = base;
if ~isstruct(override)
    return;
end

fields = fieldnames(override);
for i = 1:numel(fields)
    name = fields{i};
    value = override.(name);
    if isfield(out, name) && isstruct(out.(name)) && isstruct(value)
        out.(name) = local_merge_structs(out.(name), value);
    else
        out.(name) = value;
    end
end
end

function s = local_sanitize_name(x)
s = upper(char(string(x)));
s = strrep(s, '-', '_');
s = strrep(s, ' ', '_');
s = regexprep(s, '[^A-Z0-9_]', '');
end

function opts = local_apply_season_preset(opts, seasonID)
switch seasonID
    case 1
        opts.betaB_base              = 0.15;
        opts.betaC_base              = 0.10;
        opts.betaC_max               = 0.42;
        opts.Q_pyro_max_caseC        = 5200;
        opts.Q_pyro_ramp_up_caseC    = 260;
        opts.Q_pyro_ramp_dn_caseC    = 260;
        opts.pyro_flex_up_caseC      = 340;
        opts.pyro_flex_dn_caseC      = 220;
        opts.pyro_base_lb_frac_caseC = 0.18;
        opts.pyro_base_ub_frac_caseC = 1.45;

        opts.Q_pyro_max_caseD        = 6200;
        opts.pyro_flex_up_caseD      = 450;
        opts.pyro_flex_dn_caseD      = 280;
        opts.pyro_base_lb_frac_caseD = 0.10;
        opts.pyro_base_ub_frac_caseD = 1.85;

        opts.phiCool_B               = 0.04;
        opts.phiCool_C               = 0.10;
        opts.phiCool_D               = 0.18;

        opts.Q_cchp_max              = 5400;
        opts.lambda_max              = 0.58;
        opts.COP_abs                 = 0.92;
        opts.COP_ec                  = 2.75;

        opts.load_interface_mode     = 'external_function';
        opts.load_function_name      = local_pick_load_function();
        opts.load_function_opts.buildingType = 'campus';
        opts.load_function_opts.loadMode     = 'hybrid';
        opts.load_function_opts.flexLevel    = 1.0;
        opts.load_function_opts.hybridAlpha_e = 0.60;
        opts.load_function_opts.hybridAlpha_h = 0.42;
        opts.load_function_opts.hybridAlpha_c = 0.62;
        opts.load_function_opts.hybridAlpha_g = 0.38;
        opts.load_function_opts.seasonElecScale = [0.97, 1.00, 1.00, 0.94];
        opts.load_function_opts.seasonHeatScale = [0.88, 0.60, 0.95, 0.78];
        opts.load_function_opts.seasonCoolScale = [0.98, 1.10, 1.00, 0.10];
        opts.load_function_opts.seasonGasScale  = [0.92, 1.00, 1.00, 0.78];
        opts.load_function_opts.springMiddayHeatRelief = 0.22;
        opts.load_function_opts.springMiddayHeatWidth  = 3.3;
        opts.load_function_opts.springEveningHeatBoost = 0.16;
        opts.load_function_opts.springMorningHeatBoost = 0.12;
        opts.load_function_opts.springNoonCoolBoost    = 0.24;
        opts.load_function_opts.springNoonElecBoost    = 0.10;
        opts.load_function_opts.springKeepTotal        = false;
        opts.apply_post_load_adjustment = false;

    case 4
        opts.betaB_base              = 0.02;
        opts.betaC_base              = 0.01;
        opts.betaC_max               = 0.10;
        opts.Q_pyro_max_caseC        = 2600;
        opts.Q_pyro_ramp_up_caseC    = 140;
        opts.Q_pyro_ramp_dn_caseC    = 220;
        opts.pyro_flex_up_caseC      = 160;
        opts.pyro_flex_dn_caseC      = 220;
        opts.pyro_base_lb_frac_caseC = 0.00;
        opts.pyro_base_ub_frac_caseC = 1.15;

        opts.Q_pyro_min_caseD        = 2050;
        opts.Q_pyro_max_caseD        = 4600;
        opts.pyro_flex_up_caseD      = 340;
        opts.pyro_flex_dn_caseD      = 240;
        opts.pyro_base_lb_frac_caseD = 0.08;
        opts.pyro_base_ub_frac_caseD = 2.00;

        opts.phiCool_B               = 0.00;
        opts.phiCool_C               = 0.00;
        opts.phiCool_D               = 0.00;

        opts.Q_cchp_max              = 7600;
        opts.lambda_min              = 0.00;
        opts.lambda_max              = 0.10;
        opts.mu_min                  = 0.00;
        opts.mu_max                  = 0.20;
        opts.COP_abs                 = 0.80;
        opts.COP_ec                  = 2.95;

        opts.HT_cap                  = 3.9e4;
        opts.MT_cap                  = 3.1e4;
        opts.HT_dis_max              = 5200;
        opts.MT_dis_max              = 5200;
        opts.eta_ht2mt               = 0.997;

        opts.load_interface_mode     = 'external_function';
        opts.load_function_name      = local_pick_load_function();
        opts.load_function_opts.buildingType = 'campus';
        opts.load_function_opts.loadMode     = 'hybrid';
        opts.load_function_opts.flexLevel    = 1.0;
        opts.load_function_opts.hybridAlpha_e = 0.52;
        opts.load_function_opts.hybridAlpha_h = 0.28;
        opts.load_function_opts.hybridAlpha_c = 0.35;
        opts.load_function_opts.hybridAlpha_g = 0.24;
        opts.load_function_opts.seasonElecScale = [0.97, 1.00, 1.00, 0.90];
        opts.load_function_opts.seasonHeatScale = [0.88, 0.60, 0.95, 0.66];
        opts.load_function_opts.seasonCoolScale = [0.98, 1.10, 1.00, 0.08];
        opts.load_function_opts.seasonGasScale  = [0.92, 1.00, 1.00, 0.60];
        opts.load_function_opts.winterMiddayRelief = 0.48;
        opts.load_function_opts.winterMiddayWidth  = 4.6;
        opts.load_function_opts.winterMorningHeatBoost = 0.18;
        opts.load_function_opts.winterEveningHeatBoost = 0.24;
        opts.load_function_opts.winterGasPeakBoost     = 0.18;
        opts.load_function_opts.winterGasMiddayRelief  = 0.26;
        opts.load_function_opts.winterGasMiddayWidth   = 3.6;
        opts.load_function_opts.winterGasMorningBoost  = 0.15;
        opts.load_function_opts.winterGasEveningBoost  = 0.22;
        opts.load_function_opts.winterGasKeepTotal     = false;
        opts.load_function_opts.winterKeepTotal        = false;
        opts.apply_post_load_adjustment = false;

    otherwise
        % 其余季节保持默认
end
end

function fname = local_pick_load_function()
fname = 'load_model_T2M_seasonal_v22';
end

% ===== 新增：CSP 汇总函数 =====
function v = local_get_csp_to_store(out)
v = 0;

if isfield(out,'metrics') && isstruct(out.metrics)
    if isfield(out.metrics,'CSPtoHT') && ~isempty(out.metrics.CSPtoHT)
        v = out.metrics.CSPtoHT;
        return;
    end
    if isfield(out.metrics,'CSPtoTES') && ~isempty(out.metrics.CSPtoTES)
        v = out.metrics.CSPtoTES;
        return;
    end
end

if isfield(out,'ts') && isstruct(out.ts)
    if isfield(out.ts,'CSP_toHT') && ~isempty(out.ts.CSP_toHT)
        v = sum(out.ts.CSP_toHT(:));
        return;
    end
    if isfield(out.ts,'CSP_toTES') && ~isempty(out.ts.CSP_toTES)
        v = sum(out.ts.CSP_toTES(:));
        return;
    end
end
end

function v = local_get_csp_dump(out)
v = 0;

if isfield(out,'metrics') && isstruct(out.metrics)
    if isfield(out.metrics,'CSPdump') && ~isempty(out.metrics.CSPdump)
        v = out.metrics.CSPdump;
        return;
    end
end

if isfield(out,'ts') && isstruct(out.ts)
    if isfield(out.ts,'CSP_dump') && ~isempty(out.ts.CSP_dump)
        v = sum(out.ts.CSP_dump(:));
        return;
    end
end
end

function v = local_get_hourly_csp_to_store(out)
if isfield(out,'ts') && isstruct(out.ts)
    if isfield(out.ts,'CSP_toHT') && ~isempty(out.ts.CSP_toHT)
        v = out.ts.CSP_toHT(:);
    elseif isfield(out.ts,'CSP_toTES') && ~isempty(out.ts.CSP_toTES)
        v = out.ts.CSP_toTES(:);
    else
        v = zeros(24,1);
    end
else
    v = zeros(24,1);
end

if numel(v) < 24
    v(end+1:24,1) = 0;
elseif numel(v) > 24
    v = v(1:24);
end
end

function v = local_get_hourly_csp_dump(out)
if isfield(out,'ts') && isstruct(out.ts) && isfield(out.ts,'CSP_dump') && ~isempty(out.ts.CSP_dump)
    v = out.ts.CSP_dump(:);
else
    v = zeros(24,1);
end

if numel(v) < 24
    v(end+1:24,1) = 0;
elseif numel(v) > 24
    v = v(1:24);
end
end
