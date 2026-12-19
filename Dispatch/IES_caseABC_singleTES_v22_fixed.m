function out = IES_caseABC_singleTES_v22_fixed(TD_FILE, seasonID, repID, caseName, opts)
% IES_caseABC_singleTES_v22_fixed
% -------------------------------------------------------------------------
% A/B/C 单层 TES 算例（允许 PV/WT 富余电转热充入 TES）
%   Case A : 无热解参与（Q_pyro = 0）
%   Case B : 基础热解（单层 TES 放热池固定比例进入热解）
%   Case C : 基础热解 + 柔性调节 + 爬坡约束
%
% 本版核心修改：
%   1) CCHP 从“固定产电/产热/产冷比例”改为“可调分配比例”
%      - 电份额控制变量：lambda(t)
%      - 冷份额控制变量：mu(t)
%      - 热份额 = 1 - lambda(t) - mu(t)
%   2) 热只由【可调比例 CCHP + 电制热】供应
%   3) 冷只由【可调比例 CCHP + 电制冷】供应
%   4) 取消燃气锅炉
%   5) 在图中新增 CCHP 电/热/冷分配比例变化与输出功率变化
%
% 说明：
%   - q_cchp 表示进入 CCHP 的热输入（来自 TES 放热）
%   - p_cchp_e / q_cchp_h / q_cchp_c 为 CCHP 对应的电/热/冷输出
%   - Case B/C 的热解比例约束基于单层 TES 放热池：q_pyro + q_cchp

if nargin < 5, opts = struct(); end
caseName = upper(string(caseName));

fprintf('\n=== IES_caseABC_singleTES_v22_fixed ===\n');
fprintf('Case = %s, seasonID = %d, repID = %d\n', caseName, seasonID, repID);

%% ----------------------------- 参数 -------------------------------------
PV_max          = get_opt(opts,'PV_max',1500);
WT_max          = get_opt(opts,'WT_max',1200);
CSP_max         = get_opt(opts,'CSP_max',2600);

eta_e2TES       = get_opt(opts,'eta_e2TES',0.88);
eta_tes_ch      = get_opt(opts,'eta_tes_ch',0.98);
eta_tes_dis     = get_opt(opts,'eta_tes_dis',0.95);
TES_cap         = get_opt(opts,'TES_cap',3.2e4);
TES_init_frac   = get_opt(opts,'TES_init_frac',0.35);
TES_ch_max      = get_opt(opts,'TES_ch_max',4.0e3);
TES_dis_max     = get_opt(opts,'TES_dis_max',4.0e3);

% -------- Case B / C: 基础热解 + 基线继承柔性热解参数 --------
betaB_base           = get_opt(opts,'betaB_base',0.18);

% 下面两个只在“没有传入 B 基线”时作为 fallback 使用
betaC_base           = get_opt(opts,'betaC_base',0.18);
betaC_max            = get_opt(opts,'betaC_max',0.55);

Q_pyro_min_caseC     = get_opt(opts,'Q_pyro_min_caseC',0);
Q_pyro_max_caseC     = get_opt(opts,'Q_pyro_max_caseC',9500);
Q_pyro_ramp_up_caseC = get_opt(opts,'Q_pyro_ramp_up_caseC',300);
Q_pyro_ramp_dn_caseC = get_opt(opts,'Q_pyro_ramp_dn_caseC',300);

% Case C 继承 B 的逐时热解基线
q_pyro_base_profile   = get_opt(opts,'q_pyro_base_profile',[]);
pyro_flex_up_caseC    = get_opt(opts,'pyro_flex_up_caseC',250);
pyro_flex_dn_caseC    = get_opt(opts,'pyro_flex_dn_caseC',100);
pyro_base_lb_frac_caseC = get_opt(opts,'pyro_base_lb_frac_caseC',0.60);
pyro_base_ub_frac_caseC = get_opt(opts,'pyro_base_ub_frac_caseC',1.60);

% 日总冷量分担比例
phiCool_A            = get_opt(opts,'phiCool_A',0.00);
phiCool_B            = get_opt(opts,'phiCool_B',0.10);
phiCool_C            = get_opt(opts,'phiCool_C',0.25);

if betaB_base < 0 || betaB_base >= 1
    error('betaB_base 必须满足 0 <= betaB_base < 1。');
end
if betaC_base < 0 || betaC_base >= 1
    error('betaC_base 必须满足 0 <= betaC_base < 1。');
end
if betaC_max <= betaC_base || betaC_max >= 1
    error('betaC_max 必须满足 betaC_base < betaC_max < 1。');
end

Q_pyro_max      = get_opt(opts,'Q_pyro_max',4.5e3);
Q_cchp_max      = get_opt(opts,'Q_cchp_max',5.0e3);
Q_heat_max      = get_opt(opts,'Q_heat_max',4.5e3);      % 电制热最大热功率
Q_cool_ec_max   = get_opt(opts,'Q_cool_ec_max',4.5e3);   % 电制冷最大冷功率

COP_ec          = get_opt(opts,'COP_ec',2.8);
eta_eh          = get_opt(opts,'eta_eh',1.0);            % 电制热效率 / COP，默认 1

% -------- 可调比例 CCHP 参数 --------
eta_base        = get_opt(opts,'eta_base_ABC', get_opt(opts,'eta_base',0.44));
COP_abs         = get_opt(opts,'COP_abs',0.90);
lambda_min      = get_opt(opts,'lambda_min_ABC', get_opt(opts,'lambda_min',0.20));
lambda_max      = get_opt(opts,'lambda_max_ABC', get_opt(opts,'lambda_max',0.72));
mu_min          = get_opt(opts,'mu_min',0.00);
mu_max          = get_opt(opts,'mu_max',1.00);
Ramp_lambda     = get_opt(opts,'Ramp_lambda',0.15);
Ramp_mu         = get_opt(opts,'Ramp_mu',0.15);

price_e_buy     = get_opt(opts,'price_e_buy',0.62);
price_e_sell    = get_opt(opts,'price_e_sell',0.18);
price_g_buy     = get_opt(opts,'price_g_buy',0.32);
price_g_sell    = get_opt(opts,'price_g_sell',0.20);

allowGasSell    = get_opt(opts,'allowGasSell',false);
Sell_max        = get_opt(opts,'Sell_max',0);
SellGas_max     = get_opt(opts,'SellGas_max', allowGasSell*3.0e3);

C_pv_curt       = get_opt(opts,'C_pv_curt',0.02);
C_wt_curt       = get_opt(opts,'C_wt_curt',0.02);
C_csp_dump      = get_opt(opts,'C_csp_dump',0.05);
C_cchp_om       = get_opt(opts,'C_cchp_om',0.01);
C_pyro_om       = get_opt(opts,'C_pyro_om',0.015);
C_cchp_e_credit = get_opt(opts,'C_cchp_e_credit_ABC', get_opt(opts,'C_cchp_e_credit',0.00));

% 碳与热解价值
EF_grid         = get_opt(opts,'EF_grid',0.00072);
EF_gas          = get_opt(opts,'EF_gas',0.000202);
char_yield_kg   = get_opt(opts,'char_yield_kg',0.12);
liq_yield_kg    = get_opt(opts,'liq_yield_kg',0.10);
gas_yield_kWh   = get_opt(opts,'gas_yield_kWh',0.22);
char_seq_tkg    = get_opt(opts,'char_seq_tkg',0.0015);
price_char      = get_opt(opts,'price_char',1.35);
price_liq       = get_opt(opts,'price_liq',0.55);
price_feedstock = get_opt(opts,'price_feedstock',1.0);
price_co2_lin   = get_opt(opts,'price_co2_lin',60);

scaleFactor     = get_opt(opts,'scaleFactor',1.0);
makeFig         = get_opt(opts,'makeFig',false);
logToConsole    = get_opt(opts,'LogToConsole',1);
timeLimit       = get_opt(opts,'TimeLimit',120);

%% ----------------------------- 时间 -------------------------------------
T   = 24;
dt  = 1;
hr  = (1:T)';

%% --------------------------- 典型日输入 ----------------------------------
S0 = load(TD_FILE,'TD');
TD = S0.TD;

W.DNI   = TD.season(seasonID).ts(repID).DNI(:);
W.GHI   = TD.season(seasonID).ts(repID).GHI(:);
W.DHI   = TD.season(seasonID).ts(repID).DHI(:);
W.T2M   = TD.season(seasonID).ts(repID).T2M(:);
W.WS10M = TD.season(seasonID).ts(repID).WS10M(:);

scenarioName = sprintf('%s_rep%d', TD.season(seasonID).name, repID);

%% ----------------------------- 负荷 --------------------------------------
[loadS, loadParam] = local_get_loads(W.T2M, hr, seasonID, scaleFactor, opts);
P_e_load = loadS.P_e(:);
P_h_load = loadS.P_h(:);
P_c_load = loadS.P_c(:);
P_g_load = loadS.P_g(:);
[P_e_load, P_h_load, P_c_load, P_g_load] = local_apply_load_adjustments(P_e_load, P_h_load, P_c_load, P_g_load, hr, seasonID, opts);
if ~isstruct(loadParam), loadParam = struct(); end
if ~isfield(loadParam,'source') || isempty(loadParam.source), loadParam.source = 'internal_builtin'; end
if get_opt(opts,'LogToConsole',1)
    fprintf('Load source            : %s\n', char(string(loadParam.source)));
    fprintf('Base loads E/H/C/G     : %.1f / %.1f / %.1f / %.1f kWh\n', sum(P_e_load), sum(P_h_load), sum(P_c_load), sum(P_g_load));
end

%% ------------------------- PV / WT / CSP 模型 ---------------------------
% ---- PV
G_stc    = 1000;
T_stc    = 25;
gamma_pv = -0.004;
NOCT     = 45;

GHI    = max(W.GHI, 0);
T_amb  = W.T2M(:);
T_cell = T_amb + (NOCT-20)/800 .* GHI;

P_PV_avail = PV_max .* (GHI./G_stc) .* (1 + gamma_pv.*(T_cell - T_stc));
P_PV_avail = max(0, min(P_PV_avail, PV_max));

% ---- WT：10m -> hub height -> 功率曲线
hubH     = get_opt(opts,'hubH',80);
alpha_ws = get_opt(opts,'alpha_ws',0.14);
v_hub    = max(0, W.WS10M(:)) .* (hubH/10)^alpha_ws;

v_ci     = get_opt(opts,'v_ci',2.5);
v_r      = get_opt(opts,'v_r',9.0);
v_co     = get_opt(opts,'v_co',20.0);

P_WT_avail = zeros(T,1);
for t = 1:T
    vv = v_hub(t);
    if vv < v_ci || vv >= v_co
        P_WT_avail(t) = 0;
    elseif vv < v_r
        P_WT_avail(t) = WT_max * (vv^3 - v_ci^3) / (v_r^3 - v_ci^3);
    else
        P_WT_avail(t) = WT_max;
    end
end
P_WT_avail = max(0, min(P_WT_avail, WT_max));

% ---- CSP
DNI_ref     = get_opt(opts,'DNI_ref',800);
eta_csp_opt = get_opt(opts,'eta_csp_opt',0.95);
Q_CSP_avail = CSP_max .* eta_csp_opt .* max(0, W.DNI(:)) ./ DNI_ref;
Q_CSP_avail = max(0, min(Q_CSP_avail, CSP_max));

%% -------------------------- 变量索引（22*T） -----------------------------
pv_dir      = 0*T + (1:T);
pv_tes      = 1*T + (1:T);
pv_curt     = 2*T + (1:T);

wt_dir      = 3*T + (1:T);
wt_tes      = 4*T + (1:T);
wt_curt     = 5*T + (1:T);

csp_tes     = 6*T + (1:T);
csp_dump    = 7*T + (1:T);

grid_buy    = 8*T + (1:T);
grid_sell   = 9*T + (1:T);

ng_buy      = 10*T + (1:T);
ng_sell     = 11*T + (1:T);

q_pyro      = 12*T + (1:T);
q_cchp      = 13*T + (1:T);
q_eheat     = 14*T + (1:T);
q_cool_ec   = 15*T + (1:T);
S_tes       = 16*T + (1:T);

lambda_v    = 17*T + (1:T);
mu_v        = 18*T + (1:T);
p_cchp_e    = 19*T + (1:T);
q_cchp_h    = 20*T + (1:T);
q_cchp_c    = 21*T + (1:T);

nvar = 22*T;

%% ------------------------ 目标函数系数 ----------------------------------
obj = zeros(nvar,1);

obj(grid_buy)  = price_e_buy + EF_grid*price_co2_lin;
obj(grid_sell) = -price_e_sell;

obj(ng_buy)    = price_g_buy + EF_gas*price_co2_lin;
obj(ng_sell)   = -price_g_sell;

obj(pv_curt)   = C_pv_curt;
obj(wt_curt)   = C_wt_curt;
obj(csp_dump)  = C_csp_dump;

obj(q_cchp)    = C_cchp_om;
obj(p_cchp_e)  = obj(p_cchp_e) - C_cchp_e_credit;
obj(q_pyro)    = C_pyro_om ...
               + price_feedstock*char_yield_kg ...
               - price_char*char_yield_kg ...
               - price_liq*liq_yield_kg ...
               - price_co2_lin*(char_yield_kg*char_seq_tkg);

%% --------------------------- 上下界 -------------------------------------
lb = zeros(nvar,1);
ub = inf(nvar,1);

ub(pv_dir)    = P_PV_avail;
ub(pv_tes)    = P_PV_avail;
ub(pv_curt)   = P_PV_avail;

ub(wt_dir)    = P_WT_avail;
ub(wt_tes)    = P_WT_avail;
ub(wt_curt)   = P_WT_avail;

ub(csp_tes)   = min(Q_CSP_avail, TES_ch_max);
ub(csp_dump)  = Q_CSP_avail;

ub(grid_sell) = Sell_max;
ub(ng_sell)   = SellGas_max;

ub(q_pyro)    = Q_pyro_max;
ub(q_cchp)    = Q_cchp_max;
ub(q_eheat)   = Q_heat_max;
ub(q_cool_ec) = Q_cool_ec_max;
ub(S_tes)     = TES_cap;

lb(lambda_v)  = lambda_min;
ub(lambda_v)  = lambda_max;
lb(mu_v)      = mu_min;
ub(mu_v)      = mu_max;

ub(p_cchp_e)  = eta_base * lambda_max * Q_cchp_max;
ub(q_cchp_h)  = Q_cchp_max;
ub(q_cchp_c)  = COP_abs * mu_max * Q_cchp_max;

S_init = TES_init_frac * TES_cap;

%% -------------------------- 线性约束构建 --------------------------------
I = [];
J = [];
V = [];
rhs = [];
sense = '';
row = 0;

    function add_con(cols, vals, s, b)
        row = row + 1;
        I = [I; row*ones(numel(cols),1)];
        J = [J; cols(:)];
        V = [V; vals(:)];
        rhs(row,1) = b;
        sense(row,1) = s;
    end

for t = 1:T
    % 1) PV split
    add_con([pv_dir(t), pv_tes(t), pv_curt(t)], [1 1 1], '=', P_PV_avail(t));

    % 2) WT split
    add_con([wt_dir(t), wt_tes(t), wt_curt(t)], [1 1 1], '=', P_WT_avail(t));

    % 3) CSP split
    add_con([csp_tes(t), csp_dump(t)], [1 1], '=', Q_CSP_avail(t));

    % 4) Direct bus: wind and PV allocated to storage are already excluded by splits 1 and 2.
    add_con([pv_dir(t), wt_dir(t), p_cchp_e(t), grid_buy(t), grid_sell(t), ...
             q_cool_ec(t), q_eheat(t)], ...
            [1, 1, 1, 1, -1, -1/COP_ec, -1/eta_eh], ...
            '=', P_e_load(t));

    % 5) Heat balance：仅 CCHP + 电制热
    add_con([q_cchp_h(t), q_eheat(t)], [1, 1], '=', P_h_load(t));

    % 6) Cool balance：仅 CCHP + 电制冷
    add_con([q_cchp_c(t), q_cool_ec(t)], [1, 1], '=', P_c_load(t));

    % 7) Gas balance：取消锅炉，仅负荷 + 热解气 + 外购/外售气
    add_con([ng_buy(t), ng_sell(t), q_pyro(t)], [1, -1, gas_yield_kWh], '=', P_g_load(t));

    % 8) TES 充放热功率上限
    add_con([csp_tes(t), pv_tes(t), wt_tes(t)], [1, eta_e2TES, eta_e2TES], '<', TES_ch_max);
    add_con([q_pyro(t), q_cchp(t)], [1, 1], '<', TES_dis_max);

    % 9) TES dynamic
    if t == 1
        add_con([S_tes(t), csp_tes(t), pv_tes(t), wt_tes(t), q_pyro(t), q_cchp(t)], ...
                [1, -eta_tes_ch, -eta_tes_ch*eta_e2TES, -eta_tes_ch*eta_e2TES, 1/eta_tes_dis, 1/eta_tes_dis], ...
                '=', S_init);
    else
        add_con([S_tes(t), S_tes(t-1), csp_tes(t), pv_tes(t), wt_tes(t), q_pyro(t), q_cchp(t)], ...
                [1, -1, -eta_tes_ch, -eta_tes_ch*eta_e2TES, -eta_tes_ch*eta_e2TES, 1/eta_tes_dis, 1/eta_tes_dis], ...
                '=', 0);
    end

    % 10) CCHP 可调分配边界
    add_con([lambda_v(t), mu_v(t)], [1, 1], '<', 1);

    % 10.1) 给 CCHP 电侧一个显式下界：p_cchp_e >= eta_base * lambda_min * q_cchp
    if lambda_min > 1e-9
        add_con([p_cchp_e(t), q_cchp(t)], [1, -eta_base*lambda_min], '>', 0);
    end
end

% 11) 末端 SOC 回到初值
add_con(S_tes(T), 1, '=', S_init);

% 12) Case A/B/C 约束（放热池 = q_pyro + q_cchp）
phiCool_this = 0;

switch caseName
    case "A"
        for t = 1:T
            add_con(q_pyro(t), 1, '=', 0);
        end
        phiCool_this = phiCool_A;

    case "B"
        for t = 1:T
            % 固定基础热解：q_pyro / (q_pyro + q_cchp) = betaB_base
            add_con([q_pyro(t), q_cchp(t)], [1-betaB_base, -betaB_base], '=', 0);
        end
        phiCool_this = phiCool_B;

    case "C"
        phiCool_this = phiCool_C;

        % 若主程序传入了 B 的逐时热解基线，则 C 在其基础上“上下浮动”
        if ~isempty(q_pyro_base_profile)
            q_base = q_pyro_base_profile(:);
            if numel(q_base) ~= T
                error('Case C: q_pyro_base_profile 长度必须为 %d。', T);
            end

            for t = 1:T
                q_lb_t = max([0, q_base(t) - pyro_flex_dn_caseC, pyro_base_lb_frac_caseC * q_base(t)]);
                q_ub_t = max(q_base(t) + pyro_flex_up_caseC, pyro_base_ub_frac_caseC * q_base(t));
                q_ub_t = min(q_ub_t, Q_pyro_max);
                if q_ub_t < q_lb_t
                    q_ub_t = q_lb_t;
                end
                add_con(q_pyro(t), 1, '>', q_lb_t);
                add_con(q_pyro(t), 1, '<', q_ub_t);
            end

        else
            % 若未传入基线，则退回到旧的比例区间逻辑
            for t = 1:T
                add_con([q_pyro(t), q_cchp(t)], [1-betaC_base, -betaC_base], '>', 0);
                add_con([q_pyro(t), q_cchp(t)], [1-betaC_max, -betaC_max], '<', 0);
            end
        end

        % 全日热解总量上下限
        add_con(q_pyro, ones(1,T), '>', Q_pyro_min_caseC);
        add_con(q_pyro, ones(1,T), '<', Q_pyro_max_caseC);

        % 逐时热解流量爬坡约束
        for t = 2:T
            add_con([q_pyro(t), q_pyro(t-1)], [1, -1], '<', Q_pyro_ramp_up_caseC);
            add_con([q_pyro(t), q_pyro(t-1)], [-1, 1], '<', Q_pyro_ramp_dn_caseC);
        end

    otherwise
        error('Unknown caseName = %s. Only A/B/C supported here.', caseName);
end

% 13) 日总冷量分担约束：让 CCHP 必须承担一定比例的冷负荷
if phiCool_this > 1e-9
    add_con(q_cchp_c, ones(1,T), '>', phiCool_this * sum(P_c_load));
end

% 14) lambda / mu 爬坡约束
for t = 2:T
    add_con([lambda_v(t), lambda_v(t-1)], [1, -1], '<', Ramp_lambda);
    add_con([lambda_v(t), lambda_v(t-1)], [-1, 1], '<', Ramp_lambda);
    add_con([mu_v(t), mu_v(t-1)], [1, -1], '<', Ramp_mu);
    add_con([mu_v(t), mu_v(t-1)], [-1, 1], '<', Ramp_mu);
end

%% -------------------------- 非凸二次约束 ---------------------------------
quadcon = struct('Qc',{},'q',{},'rhs',{},'sense',{});
qc = 0;

for t = 1:T
    iq    = q_cchp(t);
    ilam  = lambda_v(t);
    imu   = mu_v(t);
    ipe   = p_cchp_e(t);
    iqh   = q_cchp_h(t);
    iqc   = q_cchp_c(t);

    % p_cchp_e = eta_base * lambda * q_cchp
    qc = qc + 1;
    QcM = sparse(nvar,nvar);
    QcM(ilam, iq) = eta_base/2; QcM(iq, ilam) = eta_base/2;
    qv  = sparse(nvar,1); qv(ipe) = -1;
    quadcon(qc).Qc = QcM; quadcon(qc).q = qv; quadcon(qc).rhs = 0; quadcon(qc).sense = '=';

    % q_cchp_c = COP_abs * mu * q_cchp
    qc = qc + 1;
    QcM = sparse(nvar,nvar);
    QcM(imu, iq) = COP_abs/2; QcM(iq, imu) = COP_abs/2;
    qv  = sparse(nvar,1); qv(iqc) = -1;
    quadcon(qc).Qc = QcM; quadcon(qc).q = qv; quadcon(qc).rhs = 0; quadcon(qc).sense = '=';

    % q_cchp_h = (1 - lambda - mu) * q_cchp
    qc = qc + 1;
    QcM = sparse(nvar,nvar);
    QcM(ilam, iq) = 0.5; QcM(iq, ilam) = 0.5;
    QcM(imu,  iq) = 0.5; QcM(iq,  imu) = 0.5;
    qv  = sparse(nvar,1);
    qv(iqh) = 1; qv(iq) = -1;
    quadcon(qc).Qc = QcM; quadcon(qc).q = qv; quadcon(qc).rhs = 0; quadcon(qc).sense = '=';
end

%% ---------------------------- 求解 --------------------------------------
model.A          = sparse(I,J,V,row,nvar);
model.obj        = obj;
model.rhs        = rhs;
model.sense      = sense;
model.lb         = lb;
model.ub         = ub;
model.vtype      = repmat('C', nvar, 1);
model.modelsense = 'min';
model.quadcon    = quadcon;

params.TimeLimit    = timeLimit;
params.OutputFlag   = logToConsole;
params.LogToConsole = logToConsole;
params.NonConvex    = 2;

fprintf('\n调用 Gurobi 求解...\n');
result = gurobi(model, params);

if ~isfield(result,'x') || isempty(result.x)
    error('Gurobi 未返回解，status = %s', string(result.status));
end

x = result.x;
status = string(result.status);
objval = result.objval;

fprintf('\n=== 求解完成：status = %s, Obj = %.4f ===\n', status, objval);

%% ---------------------------- 结果提取 -----------------------------------
ts.hour        = hr;
ts.hour_state  = (0:T)';
ts.PV_dir      = x(pv_dir);
ts.PV_toTES    = x(pv_tes);
ts.PV_curt     = x(pv_curt);

ts.WT_dir      = x(wt_dir);
ts.WT_toTES    = x(wt_tes);
ts.WT_curt     = x(wt_curt);

ts.CSP_toTES   = x(csp_tes);
ts.CSP_dump    = x(csp_dump);

ts.GridBuy     = x(grid_buy);
ts.GridSell    = x(grid_sell);

ts.NGBuy       = x(ng_buy);
ts.NGSell      = x(ng_sell);

ts.Q_pyro      = x(q_pyro);
ts.Q_cchp      = x(q_cchp);
ts.Q_heat      = x(q_eheat);
ts.Q_cool_ec   = x(q_cool_ec);
ts.S_tes       = x(S_tes);
ts.S_tes_init  = S_init;
ts.S_tes_cycle = [S_init; x(S_tes)];

ts.CCHP_lambda = x(lambda_v);
ts.CCHP_mu     = x(mu_v);
ts.CCHP_nu     = max(0, 1 - ts.CCHP_lambda - ts.CCHP_mu);

ts.CCHP_e      = x(p_cchp_e);
ts.CCHP_h      = x(q_cchp_h);
ts.CCHP_c      = x(q_cchp_c);

ts.RES_toTES   = eta_e2TES * (ts.PV_toTES + ts.WT_toTES);
ts.Q_tes_dis_total = ts.Q_pyro + ts.Q_cchp;
ts.beta_pyro_discharge = zeros(T,1);
idx_beta = ts.Q_tes_dis_total > 1e-8;
ts.beta_pyro_discharge(idx_beta) = ts.Q_pyro(idx_beta) ./ ts.Q_tes_dis_total(idx_beta);

ts.CCHP_e_ratio = zeros(T,1);
ts.CCHP_h_ratio = zeros(T,1);
ts.CCHP_c_ratio = zeros(T,1);
idx_q = ts.Q_cchp > 1e-8;
ts.CCHP_e_ratio(idx_q) = ts.CCHP_e(idx_q) ./ ts.Q_cchp(idx_q);
ts.CCHP_h_ratio(idx_q) = ts.CCHP_h(idx_q) ./ ts.Q_cchp(idx_q);
ts.CCHP_c_ratio(idx_q) = ts.CCHP_c(idx_q) ./ ts.Q_cchp(idx_q);

% 热解产物逐时结果
ts.Char_kg_h   = char_yield_kg * ts.Q_pyro * dt;
ts.Liquid_kg_h = liq_yield_kg  * ts.Q_pyro * dt;
ts.Gas_kWh_h   = gas_yield_kWh * ts.Q_pyro * dt;

% 逐时供需口径
% System-wide plot uses non-curtailed renewables and includes P2H once.
ts.PV_used = ts.PV_dir + ts.PV_toTES;
ts.WT_used = ts.WT_dir + ts.WT_toTES;
ts.Elec_demand_total = P_e_load + ts.Q_cool_ec./COP_ec + ts.Q_heat./eta_eh + ts.PV_toTES + ts.WT_toTES;
ts.Heat_supply_total = ts.CCHP_h + ts.Q_heat;
ts.Cool_supply_total = ts.CCHP_c + ts.Q_cool_ec;
ts.Gas_supply_total  = ts.NGBuy + ts.Gas_kWh_h - ts.NGSell;
ts.Gas_demand_total  = P_g_load;

% 汇总
sumGridBuy   = sum(ts.GridBuy)*dt;
sumGridSell  = sum(ts.GridSell)*dt;
sumNGBuy     = sum(ts.NGBuy)*dt;
sumNGSell    = sum(ts.NGSell)*dt;
sumPVtoTES   = sum(ts.PV_toTES)*dt;
sumWTtoTES   = sum(ts.WT_toTES)*dt;
sumREStoTES  = sum(ts.RES_toTES)*dt;
sumCSPtoTES  = sum(ts.CSP_toTES)*dt;
sumCSPdump   = sum(ts.CSP_dump)*dt;
sumPVcurt    = sum(ts.PV_curt)*dt;
sumWTcurt    = sum(ts.WT_curt)*dt;
sumCurt      = sumPVcurt + sumWTcurt;
sumQpyro     = sum(ts.Q_pyro)*dt;
sumQcchp     = sum(ts.Q_cchp)*dt;
sumEheat     = sum(ts.Q_heat)*dt;
sumEcool     = sum(ts.Q_cool_ec)*dt;
sumCCHPe     = sum(ts.CCHP_e)*dt;
sumCCHPh     = sum(ts.CCHP_h)*dt;
sumCCHPc     = sum(ts.CCHP_c)*dt;

char_kg      = sum(ts.Char_kg_h);
liq_kg       = sum(ts.Liquid_kg_h);
gas_kWh      = sum(ts.Gas_kWh_h);
raw_feed_kg  = char_kg;
raw_cost     = price_feedstock * raw_feed_kg;

char_rev     = price_char * char_kg;
liq_rev      = price_liq  * liq_kg;

CO2_gross    = EF_grid*sumGridBuy + EF_gas*sumNGBuy;
CO2_char_seq = char_kg * char_seq_tkg;
CO2_net      = CO2_gross - CO2_char_seq;
CO2_total    = CO2_net;

ladderCarbonFee = local_ladder_carbon_cost(CO2_net);

elecCost   = price_e_buy*sumGridBuy - price_e_sell*sumGridSell;
gasCost    = price_g_buy*sumNGBuy   - price_g_sell*sumNGSell;
curtCost   = C_pv_curt*sumPVcurt + C_wt_curt*sumWTcurt + C_csp_dump*sumCSPdump;
omCost     = C_cchp_om*sumQcchp + C_pyro_om*sumQpyro;

totalCost  = elecCost + gasCost + curtCost + omCost + raw_cost ...
           - char_rev - liq_rev + ladderCarbonFee;

gasResid = max(abs(ts.NGBuy - ts.NGSell + gas_yield_kWh*ts.Q_pyro - P_g_load));
tesTerminalGap = ts.S_tes(end) - S_init;
tesCycleGapAbs = abs(tesTerminalGap);

%% ---------------------------- 输出 struct --------------------------------
metrics = struct();
metrics.CO2_total      = CO2_total;
metrics.CO2_net        = CO2_net;
metrics.CO2_gross      = CO2_gross;
metrics.CO2_char_seq   = CO2_char_seq;

metrics.GridBuy        = sumGridBuy;
metrics.GridSell       = sumGridSell;
metrics.NGBuy          = sumNGBuy;
metrics.NGSell         = sumNGSell;

metrics.Qpyro          = sumQpyro;
metrics.Qcchp          = sumQcchp;
metrics.E2Heat         = sumEheat;
metrics.E2Cool         = sumEcool;
metrics.CCHP_e_total   = sumCCHPe;
metrics.CCHP_h_total   = sumCCHPh;
metrics.CCHP_c_total   = sumCCHPc;

metrics.PVtoTES        = sumPVtoTES;
metrics.WTtoTES        = sumWTtoTES;
metrics.REStoTES       = sumREStoTES;
metrics.CSPtoTES       = sumCSPtoTES;
metrics.CSPdump        = sumCSPdump;

metrics.PVcurt         = sumPVcurt;
metrics.WTcurt         = sumWTcurt;
metrics.CurtTotal      = sumCurt;

metrics.Char_kg        = char_kg;
metrics.Liquid_kg      = liq_kg;
metrics.Gas_kWh        = gas_kWh;
metrics.RawFeedCost    = raw_cost;
metrics.CharRevenue    = char_rev;
metrics.LiquidRevenue  = liq_rev;

metrics.ElecCost       = elecCost;
metrics.GasCost        = gasCost;
metrics.CurtCost       = curtCost;
metrics.OMCost         = omCost;
metrics.CarbonFee      = ladderCarbonFee;
metrics.TotalCost      = totalCost;
metrics.GasBalanceMaxResidual = gasResid;
metrics.TES_init       = S_init;
metrics.TES_end        = ts.S_tes(end);
metrics.TES_terminal_gap = tesTerminalGap;
metrics.TES_terminal_gap_abs = tesCycleGapAbs;
metrics.betaB_base      = betaB_base;
metrics.betaC_base      = betaC_base;
metrics.betaC_max       = betaC_max;
metrics.lambda_mean     = mean(ts.CCHP_lambda);
metrics.mu_mean         = mean(ts.CCHP_mu);
metrics.nu_mean         = mean(ts.CCHP_nu);

out = struct();
out.caseName      = char(caseName);
out.scenarioName  = scenarioName;
out.status        = char(status);
out.obj           = objval;
out.totalCost     = totalCost;
out.metrics       = metrics;
out.ts            = ts;
out.inputs.W      = W;
out.inputs.load   = loadS;
out.inputs.P_e_load = P_e_load;
out.inputs.P_h_load = P_h_load;
out.inputs.P_c_load = P_c_load;
out.inputs.P_g_load = P_g_load;
out.loadParam     = loadParam;
out.params        = opts;
out.meta = struct();
out.meta.has_pyro_base_profile = ~isempty(q_pyro_base_profile);
out.meta.beta_base_plot = betaC_base;
out.meta.beta_max_plot  = betaC_max;

fprintf('\n=== %s | %s ===\n', scenarioName, caseName);
fprintf('购电总量             : %.2f kWh\n', sumGridBuy);
fprintf('售电总量             : %.2f kWh\n', sumGridSell);
fprintf('购气总量             : %.2f kWh\n', sumNGBuy);
fprintf('售气总量             : %.2f kWh\n', sumNGSell);
fprintf('CO2_gross(检查)      : %.4f tCO2\n', CO2_gross);
fprintf('CO2_char_seq         : %.4f tCO2\n', CO2_char_seq);
fprintf('CO2_net(检查/变量)   : %.4f / %.4f tCO2\n', CO2_net, CO2_total);
fprintf('阶梯碳费             : %.2f 元\n', ladderCarbonFee);
fprintf('CSP->TES             : %.2f kWh\n', sumCSPtoTES);
fprintf('RES->TES             : %.2f kWh\n', sumREStoTES);
fprintf('TES->pyro            : %.2f kWh\n', sumQpyro);
fprintf('TES->CCHP            : %.2f kWh\n', sumQcchp);
fprintf('电制热               : %.2f kWh_th\n', sumEheat);
fprintf('电制冷               : %.2f kWh_c\n', sumEcool);
fprintf('CCHP 电/热/冷输出    : %.2f / %.2f / %.2f\n', sumCCHPe, sumCCHPh, sumCCHPc);
fprintf('PV 弃电              : %.2f kWh\n', sumPVcurt);
fprintf('WT 弃电              : %.2f kWh\n', sumWTcurt);
fprintf('总弃能               : %.2f kWh\n', sumCurt + sumCSPdump);
fprintf('生物炭 / 液 / 气      : %.2f kg / %.2f kg / %.2f kWh\n', char_kg, liq_kg, gas_kWh);
fprintf('CCHP lambda/mu/nu均值: %.3f / %.3f / %.3f\n', mean(ts.CCHP_lambda), mean(ts.CCHP_mu), mean(ts.CCHP_nu));

end

function val = get_opt(opts, name, defaultVal)
if isstruct(opts) && isfield(opts,name) && ~isempty(opts.(name))
    val = opts.(name);
else
    val = defaultVal;
end
end


function [loadS, loadParam] = local_get_loads(T2M, tAxis, seasonID, scaleFactor, opts)
% 负荷接口：
%   external_function / internal_builtin / manual_profile
mode = lower(string(get_opt(opts,'load_interface_mode','external_function')));
funcName = char(get_opt(opts,'load_function_name','load_model_T2M_seasonal_v22'));
funcOpts = get_opt(opts,'load_function_opts',struct());
manualLoad = get_opt(opts,'manual_load_profile',struct('P_e',[],'P_h',[],'P_c',[],'P_g',[]));

if ~isfield(funcOpts,'scaleFactor') || isempty(funcOpts.scaleFactor)
    funcOpts.scaleFactor = scaleFactor;
end

switch mode
    case "manual_profile"
        req = {'P_e','P_h','P_c','P_g'};
        ok = true;
        for k = 1:numel(req)
            if ~isfield(manualLoad,req{k}) || numel(manualLoad.(req{k})) ~= numel(tAxis)
                ok = false;
            end
        end
        if ok
            loadS.P_e = manualLoad.P_e(:);
            loadS.P_h = manualLoad.P_h(:);
            loadS.P_c = manualLoad.P_c(:);
            loadS.P_g = manualLoad.P_g(:);
            loadParam = struct('source','manual_profile');
            return;
        else
            warning('manual_profile 模式下未提供完整 24x1 负荷，自动切换到 external/internal。');
        end
end

if mode == "external_function" && exist(funcName,'file') == 2
    try
        fh = str2func(funcName);
        [loadS, loadParam] = fh(T2M, tAxis, seasonID, funcOpts);
        if ~isstruct(loadParam), loadParam = struct(); end
        loadParam.source = funcName;
        return;
    catch ME
        warning('外部负荷函数 %s 调用失败：%s\n自动切换到内置 fallback 负荷模型。', funcName, ME.message);
    end
end

% internal_builtin / fallback
h = tAxis(:);
T2M = T2M(:);

switch seasonID
    case 1
        Pe_base = 760 + 120*cos((h-14)/24*2*pi);
        Ph_base = 520 + max(0, 18-T2M)*45;
        Pc_base = 80  + max(0, T2M-22)*40;
        Pg_base = 420 + 0.18*Ph_base;
    case 2
        Pe_base = 900 + 140*cos((h-14)/24*2*pi);
        Ph_base = 120 + max(0, 15-T2M)*10;
        Pc_base = 420 + max(0, T2M-24)*65;
        Pg_base = 260 + 0.10*Pc_base;
    case 3
        Pe_base = 700 + 110*cos((h-14)/24*2*pi);
        Ph_base = 320 + max(0, 18-T2M)*32;
        Pc_base = 120 + max(0, T2M-22)*28;
        Pg_base = 360 + 0.22*Ph_base;
    otherwise
        Pe_base = 820 + 130*cos((h-14)/24*2*pi);
        Ph_base = 560 + max(0, 16-T2M)*34;
        Pc_base = 16  + max(0, T2M-26)*5;
        Pg_base = 360 + 0.12*Ph_base;
end

shape1 = 1 + 0.08*sin((h-8)/24*2*pi) + 0.05*sin((h-19)/24*4*pi);
shape2 = 1 + 0.06*sin((h-10)/24*2*pi);
loadS.P_e = max(0, Pe_base(:).*shape1(:)*scaleFactor);
loadS.P_h = max(0, Ph_base(:).*shape2(:)*scaleFactor);
loadS.P_c = max(0, Pc_base(:).*shape2(:)*scaleFactor);
loadS.P_g = max(0, Pg_base(:)*scaleFactor);
loadParam = struct('source','internal_builtin');
end


function [P_e_load, P_h_load, P_c_load, P_g_load] = local_apply_load_adjustments(P_e_load, P_h_load, P_c_load, P_g_load, hr, seasonID, opts)
% 对外部/内部负荷模型生效的季节修正
if ~get_opt(opts,'apply_post_load_adjustment',true)
    return;
end
eScale = get_opt(opts,'elec_load_scale_by_season',[1 1 1 1]);
hScale = get_opt(opts,'heat_load_scale_by_season',[1 1 1 1]);
cScale = get_opt(opts,'cool_load_scale_by_season',[1 1 1 1]);
gScale = get_opt(opts,'gas_load_scale_by_season', [1 1 1 1]);

P_e_load = P_e_load * eScale(min(max(seasonID,1),numel(eScale)));
P_h_load = P_h_load * hScale(min(max(seasonID,1),numel(hScale)));
P_c_load = P_c_load * cScale(min(max(seasonID,1),numel(cScale)));
P_g_load = P_g_load * gScale(min(max(seasonID,1),numel(gScale)));

if seasonID == 4
    relief = get_opt(opts,'winter_heat_midday_relief',0.18);
    width  = get_opt(opts,'winter_heat_midday_width',3.5);
    keepTotal = get_opt(opts,'winter_heat_shape_keep_total',false);
    h = hr(:);
    shape = 1 - relief * exp(-((h-13)./width).^2);
    shape = max(shape, 0.55);
    oldSum = sum(P_h_load);
    P_h_load = P_h_load .* shape;
    if keepTotal && sum(P_h_load) > 1e-9
        P_h_load = P_h_load * (oldSum / sum(P_h_load));
    end
end
end

function fee = local_ladder_carbon_cost(CO2net)
seg1 = min(max(CO2net,0), 20);
seg2 = min(max(CO2net-20,0), 20);
seg3 = max(CO2net-40,0);
fee  = 60*seg1 + 90*seg2 + 120*seg3;
end
