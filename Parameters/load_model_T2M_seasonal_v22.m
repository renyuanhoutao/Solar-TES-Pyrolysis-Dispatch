
function [loadS, p] = load_model_T2M_seasonal_v22(T2M, tAxis, seasonID, opts)
% load_model_T2M_seasonal_v22
% -------------------------------------------------------------------------
% 外部季节负荷接口（v22）
% 在 v22 基础上新增：
%   1) 春季肩季形状调节：中午热谷、午后冷/电峰、晨晚热峰
%   2) 冬季双峰供热调节：晨晚热峰 + 中午减热谷 + 气负荷峰化
%   3) 更适合体现单层/双层储热与柔性热解差异
% -------------------------------------------------------------------------
if nargin < 4, opts = struct(); end
T2M   = T2M(:); tAxis = tAxis(:);
if numel(T2M) ~= numel(tAxis)
    error('T2M 与 tAxis 长度不一致。');
end
if seasonID < 1 || seasonID > 4
    error('seasonID 必须为 1~4。');
end

scaleFactor   = get_opt(opts, 'scaleFactor', 1.0);
buildingType  = lower(string(get_opt(opts, 'buildingType', 'campus')));
loadMode      = lower(string(get_opt(opts, 'loadMode', 'hybrid')));
flexLevel     = get_opt(opts, 'flexLevel', 1.0);
alphaE        = get_opt(opts, 'hybridAlpha_e', 0.60);
alphaH        = get_opt(opts, 'hybridAlpha_h', 0.50);
alphaC        = get_opt(opts, 'hybridAlpha_c', 0.60);
alphaG        = get_opt(opts, 'hybridAlpha_g', 0.45);

p = get_building_params(buildingType);
p.buildingType = char(buildingType);
p.loadMode     = char(loadMode);
p.scaleFactor  = scaleFactor;

h = tAxis;
HDD = max(0, p.T_heat_bal - T2M);
CDD = max(0, T2M - p.T_cool_bal);
[psi_e, psi_h, psi_c, psi_g] = get_daily_shapes(h, buildingType);

Pe_fix = p.E0(seasonID) * psi_e;
Ph_fix = p.H0(seasonID) * psi_h;
Pc_fix = p.C0(seasonID) * psi_c;
Pg_fix = p.G0(seasonID) * psi_g;

Pe_min = p.Emin * psi_e;
Ph_min = p.Hmin * psi_h;
Pc_min = p.Cmin * psi_c;
Pg_min = p.Gmin * psi_g;

Pe_temp = flexLevel * (p.beta_e_heat * HDD .* psi_h + p.beta_e_cool * CDD .* psi_c);
Ph_temp = flexLevel * (p.beta_h_heat * HDD .* psi_h);
Pc_temp = flexLevel * (p.beta_c_cool * CDD .* psi_c);
Pg_temp = flexLevel * (p.beta_g_heat * HDD .* psi_g);

switch loadMode
    case "fixed"
        P_e = Pe_fix; P_h = Ph_fix; P_c = Pc_fix; P_g = Pg_fix;
    case "flexible"
        P_e = Pe_min + Pe_temp; P_h = Ph_min + Ph_temp; P_c = Pc_min + Pc_temp; P_g = Pg_min + Pg_temp;
    case "hybrid"
        P_e = Pe_fix + alphaE * Pe_temp;
        P_h = Ph_fix + alphaH * Ph_temp;
        P_c = Pc_fix + alphaC * Pc_temp;
        P_g = Pg_fix + alphaG * Pg_temp;
    otherwise
        error('未知 loadMode = %s，必须为 fixed / flexible / hybrid', loadMode);
end

seasonElecScale = get_opt(opts,'seasonElecScale',[1.00, 1.00, 1.00, 0.94]);
seasonHeatScale = get_opt(opts,'seasonHeatScale',[0.95, 0.60, 0.95, 0.78]);
seasonCoolScale = get_opt(opts,'seasonCoolScale',[0.90, 1.10, 1.00, 0.10]);
seasonGasScale  = get_opt(opts,'seasonGasScale', [0.95, 1.00, 1.00, 0.70]);
P_e = seasonElecScale(seasonID) * P_e;
P_h = seasonHeatScale(seasonID) * P_h;
P_c = seasonCoolScale(seasonID) * P_c;
P_g = seasonGasScale(seasonID)  * P_g;

if seasonID == 1
    reliefH = get_opt(opts,'springMiddayHeatRelief',0.18);
    widthH  = get_opt(opts,'springMiddayHeatWidth',3.2);
    eveBoost = get_opt(opts,'springEveningHeatBoost',0.10);
    amBoost  = get_opt(opts,'springMorningHeatBoost',0.08);
    coolBoost = get_opt(opts,'springNoonCoolBoost',0.18);
    elecBoost = get_opt(opts,'springNoonElecBoost',0.08);
    keepTotal = get_opt(opts,'springKeepTotal',false);

    shape_h = (1 - reliefH * exp(-((h-13)./widthH).^2)) ...
            .* (1 + amBoost * exp(-((h-8)./2.3).^2) + eveBoost * exp(-((h-19)./2.7).^2));
    shape_h = max(shape_h, 0.60);
    oldH = sum(P_h);
    P_h = P_h .* shape_h;
    if keepTotal && sum(P_h) > 1e-9
        P_h = P_h * (oldH / sum(P_h));
    end

    P_c = P_c .* (1 + coolBoost * exp(-((h-14)./3.8).^2));
    P_e = P_e .* (1 + elecBoost * exp(-((h-13)./4.0).^2));
    P_g = P_g .* (1 + 0.04 * exp(-((h-8)./2.5).^2) + 0.06 * exp(-((h-19)./3.0).^2));
end

if seasonID == 4
    relief = get_opt(opts,'winterMiddayRelief',0.34);
    width  = get_opt(opts,'winterMiddayWidth',4.2);
    amBoost = get_opt(opts,'winterMorningHeatBoost',0.16);
    pmBoost = get_opt(opts,'winterEveningHeatBoost',0.22);
    keepTotal = get_opt(opts,'winterKeepTotal',false);
    shape = (1 - relief * exp(-((h-13)./width).^2)) ...
          .* (1 + amBoost * exp(-((h-8)./2.2).^2) + pmBoost * exp(-((h-20)./2.8).^2));
    shape = max(shape,0.45);
    oldH = sum(P_h);
    P_h = P_h .* shape;
    if keepTotal && sum(P_h) > 1e-9
        P_h = P_h * (oldH / sum(P_h));
    end

    gasRelief = get_opt(opts,'winterGasMiddayRelief',0.22);
    gasWidth  = get_opt(opts,'winterGasMiddayWidth',3.8);
    gasPeakBoost = get_opt(opts,'winterGasPeakBoost',0.16);
    gasAM = get_opt(opts,'winterGasMorningBoost',0.80 * gasPeakBoost);
    gasPM = get_opt(opts,'winterGasEveningBoost',1.10 * gasPeakBoost);
    gasKeepTotal = get_opt(opts,'winterGasKeepTotal',false);
    gasShape = (1 - gasRelief * exp(-((h-13)./gasWidth).^2)) ...
             .* (1 + gasAM * exp(-((h-8)./2.3).^2) + gasPM * exp(-((h-20)./2.9).^2));
    gasShape = max(gasShape, 0.40);
    oldG = sum(P_g);
    P_g = P_g .* gasShape;
    if gasKeepTotal && sum(P_g) > 1e-9
        P_g = P_g * (oldG / sum(P_g));
    end

    P_e = P_e .* (1 + 0.05 * exp(-((h-19)./3.5).^2));
end

loadS = struct();
loadS.P_e = max(0, scaleFactor * P_e);
loadS.P_h = max(0, scaleFactor * P_h);
loadS.P_c = max(0, scaleFactor * P_c);
loadS.P_g = max(0, scaleFactor * P_g);
loadS.HDD = HDD; loadS.CDD = CDD;
loadS.psi_e = psi_e; loadS.psi_h = psi_h; loadS.psi_c = psi_c; loadS.psi_g = psi_g;
p.seasonElecScale = seasonElecScale; p.seasonHeatScale = seasonHeatScale;
p.seasonCoolScale = seasonCoolScale; p.seasonGasScale = seasonGasScale;
p.springMiddayHeatRelief = get_opt(opts,'springMiddayHeatRelief',0.18);
p.springMiddayHeatWidth  = get_opt(opts,'springMiddayHeatWidth',3.2);
p.springEveningHeatBoost = get_opt(opts,'springEveningHeatBoost',0.10);
p.springMorningHeatBoost = get_opt(opts,'springMorningHeatBoost',0.08);
p.springNoonCoolBoost    = get_opt(opts,'springNoonCoolBoost',0.18);
p.springNoonElecBoost    = get_opt(opts,'springNoonElecBoost',0.08);
p.winterMiddayRelief = get_opt(opts,'winterMiddayRelief',0.34);
p.winterMiddayWidth  = get_opt(opts,'winterMiddayWidth',4.2);
p.winterMorningHeatBoost = get_opt(opts,'winterMorningHeatBoost',0.16);
p.winterEveningHeatBoost = get_opt(opts,'winterEveningHeatBoost',0.22);
p.winterGasPeakBoost     = get_opt(opts,'winterGasPeakBoost',0.16);
p.winterGasMiddayRelief = get_opt(opts,'winterGasMiddayRelief',0.22);
p.winterGasMiddayWidth  = get_opt(opts,'winterGasMiddayWidth',3.8);
p.winterGasMorningBoost = get_opt(opts,'winterGasMorningBoost',0.128);
p.winterGasEveningBoost = get_opt(opts,'winterGasEveningBoost',0.176);
p.winterGasKeepTotal    = get_opt(opts,'winterGasKeepTotal',false);
end

function val = get_opt(opts, name, defaultVal)
if isstruct(opts) && isfield(opts,name) && ~isempty(opts.(name))
    val = opts.(name);
else
    val = defaultVal;
end
end

function p = get_building_params(buildingType)
switch lower(string(buildingType))
    case "office"
        p.E0 = [800 980 760 920]; p.H0 = [140 40 100 220]; p.C0 = [60 260 80 15]; p.G0 = [120 110 120 160];
        p.Emin = 550; p.Hmin = 20; p.Cmin = 8; p.Gmin = 80;
        p.T_heat_bal = 18; p.T_cool_bal = 24;
        p.beta_e_heat = 6; p.beta_e_cool = 20; p.beta_h_heat = 28; p.beta_c_cool = 55; p.beta_g_heat = 6;
    case "residential"
        p.E0 = [600 760 620 780]; p.H0 = [220 100 180 420]; p.C0 = [40 140 50 10]; p.G0 = [260 240 250 340];
        p.Emin = 420; p.Hmin = 60; p.Cmin = 5; p.Gmin = 180;
        p.T_heat_bal = 18; p.T_cool_bal = 24;
        p.beta_e_heat = 10; p.beta_e_cool = 12; p.beta_h_heat = 42; p.beta_c_cool = 38; p.beta_g_heat = 18;
    case "hotel"
        p.E0 = [760 880 780 920]; p.H0 = [260 120 220 460]; p.C0 = [90 240 110 25]; p.G0 = [320 300 310 380];
        p.Emin = 600; p.Hmin = 100; p.Cmin = 25; p.Gmin = 240;
        p.T_heat_bal = 19; p.T_cool_bal = 24;
        p.beta_e_heat = 8; p.beta_e_cool = 18; p.beta_h_heat = 36; p.beta_c_cool = 42; p.beta_g_heat = 14;
    case "campus"
        p.E0 = [760 920 720 900]; p.H0 = [420 80 300 780]; p.C0 = [60 420 110 20]; p.G0 = [260 180 240 420];
        p.Emin = 520; p.Hmin = 40; p.Cmin = 10; p.Gmin = 140;
        p.T_heat_bal = 18; p.T_cool_bal = 24;
        p.beta_e_heat = 8; p.beta_e_cool = 18; p.beta_h_heat = 70; p.beta_c_cool = 75; p.beta_g_heat = 14;
    case "mixed"
        p1 = get_building_params('office'); p2 = get_building_params('residential');
        fields = fieldnames(p1);
        for k = 1:numel(fields)
            fn = fields{k}; p.(fn) = 0.5 * p1.(fn) + 0.5 * p2.(fn);
        end
    otherwise
        error('未知 buildingType = %s', buildingType);
end
end

function [psi_e, psi_h, psi_c, psi_g] = get_daily_shapes(h, buildingType)
switch lower(string(buildingType))
    case "office"
        e = 0.65 + 0.55*exp(-((h-14)/4.0).^2) + 0.18*exp(-((h-9)/2.3).^2);
        hh = 0.72 + 0.30*exp(-((h-8)/2.8).^2) + 0.25*exp(-((h-19)/3.0).^2);
        c = 0.55 + 0.70*exp(-((h-15)/4.2).^2);
        g = 0.78 + 0.22*exp(-((h-7)/2.4).^2) + 0.18*exp(-((h-19)/2.8).^2);
    case "residential"
        e = 0.60 + 0.35*exp(-((h-8)/2.2).^2) + 0.55*exp(-((h-20)/3.0).^2);
        hh = 0.70 + 0.35*exp(-((h-7)/2.4).^2) + 0.30*exp(-((h-21)/3.0).^2);
        c = 0.65 + 0.30*exp(-((h-15)/4.5).^2) + 0.18*exp(-((h-21)/3.2).^2);
        g = 0.85 + 0.28*exp(-((h-7)/2.2).^2) + 0.25*exp(-((h-20)/2.8).^2);
    case "hotel"
        e = 0.88 + 0.18*exp(-((h-14)/5.0).^2) + 0.12*exp(-((h-20)/4.5).^2);
        hh = 0.90 + 0.16*exp(-((h-8)/3.0).^2) + 0.12*exp(-((h-19)/3.5).^2);
        c = 0.82 + 0.25*exp(-((h-15)/5.0).^2);
        g = 0.92 + 0.15*exp(-((h-7)/2.8).^2) + 0.12*exp(-((h-20)/3.2).^2);
    case "campus"
        e = 0.72 + 0.45*exp(-((h-13)/4.5).^2) + 0.15*exp(-((h-9)/2.5).^2);
        hh = 0.74 + 0.26*exp(-((h-8)/2.8).^2) + 0.22*exp(-((h-19)/3.2).^2);
        c = 0.60 + 0.50*exp(-((h-15)/4.5).^2);
        g = 0.82 + 0.18*exp(-((h-7)/2.5).^2) + 0.16*exp(-((h-20)/3.0).^2);
    case "mixed"
        [e1,h1,c1,g1] = get_daily_shapes(h,'office'); [e2,h2,c2,g2] = get_daily_shapes(h,'residential');
        e  = 0.5*e1 + 0.5*e2; hh = 0.5*h1 + 0.5*h2; c  = 0.5*c1 + 0.5*c2; g  = 0.5*g1 + 0.5*g2;
    otherwise
        error('未知 buildingType = %s', buildingType);
end
psi_e = e / mean(e); psi_h = hh / mean(hh); psi_c = c / mean(c); psi_g = g / mean(g);
end
