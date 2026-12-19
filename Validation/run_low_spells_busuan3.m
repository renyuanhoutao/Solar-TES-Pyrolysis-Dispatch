function summary=run_low_spells_busuan3()
% Two longest spells in the joint low wind/PV screen, on original dated inputs.
% Recreate the independent Case B profiles and Case D reference from unchanged
% fixed-balance inputs. Link only HT/MT states, then also limit CCHP share jumps.
% No archive updates. Run once in the dispatch code directory.
cfg=paper_paths(); here=cfg.out; root=cfg.root;
arch=cfg.out;
dest=cfg.sens;
out=fullfile(dest,["low_spells_summary_busuan3.csv","low_spells_daily_busuan3.csv","low_spells_hourly_busuan3.csv","low_spells_busuan3.mat"]);
assert(~any(isfile(out)),'An output file already exists.');
storeIn=cfg.sens;
ref=readtable(cfg.daily,'TextType','string');
events=readtable(fullfile(storeIn,'coverage_low_events_busuan.csv'),'TextType','string');
events=events(events.DurationDays==max(events.DurationDays),:);
assert(height(events)==2 && all(events.DurationDays==4) && all(events.DOYAssigned=="2 2 2 2"));
f=cfg.calendar; in=load(f,'TD');
weather=readmatrix(cfg.weather,'Range','A2:I8761');
a=load(fullfile(cfg.base,'ABCD_dispatch_SW_MVK_ISODATA_Krep2_S4_R1_fixed.mat'),'RES');
pb=a.RES.outB.params; pd=a.RES.outD.params;
pb.LogToConsole=0;pb.makeFig=false;pb.saveResult=false;pd.LogToConsole=0;pd.makeFig=false;pd.saveResult=false;
assert(pd.C_cchp_e_credit_D==0.04 && pd.Ramp_lambda==.15 && pd.Ramp_mu==.15);
assert(contains(a.RES.meta.balanceVersion,'counted once'));
ds=[7:10;359:362]; names=["Daily","Linked","LinkedShare"];
v={'Cost_CNY','NetCO2_t','Curtail_kWhEq','Grid_kWh','Gas_kWh','Pyro_kWhth','CSPDump_kWh','CCHP_kWhth','Cascade_kWhth','Objective_CNY'};
dailyRows={};totalRows={};hourRows={};runs=cell(2,3);
for j=1:2
 dat=ds(j,:);
 assert(dat(1)==day(datetime(events.Start(j)),'dayofyear'));
 z=cell(1,4); daily0=cell(1,4);
 for d=1:4
  dd=dat(d);
  ix=find(in.TD.season(4).repDayDOY==dd); assert(isscalar(ix));
  W=in.TD.season(4).ts(ix);
  assert(max(abs([W.DNI(:) W.GHI(:) W.DHI(:) W.T2M(:) W.WS10M(:)]-weather(24*(dd-1)+(1:24),5:9)),[],'all')<1e-8);
  [~,b]=evalc('IES_caseABC_singleTES_v22_fixed(f,4,ix,''B'',pb);');
  assert(string(b.status)=="OPTIMAL");
  target=ref(ref.DOY==dd & ref.Case=="B",:);
  assert(max(abs([b.totalCost,b.metrics.CO2_net,b.metrics.CurtTotal+sum(b.ts.CSP_dump),b.metrics.GridBuy,b.metrics.NGBuy,b.metrics.Qpyro]-target{1,5:10}))<1e-3);
  pd.q_pyro_base_profile_D=b.ts.Q_pyro(:);
  [~,model]=evalc('dayModel(f,4,ix,pd);');z{d}=model;
  s=gurobi(model.m,model.par);
  assert(strcmp(s.status,'OPTIMAL'));
  daily0{d}=s;
  fprintf('Reproduced input DOY %d. Status %s\n',dd,s.status);
 end
 for test=1:3
  if test==1
   sol=struct('status','OPTIMAL','x',[],'objval',0,'mipgap',0);
   for t=1:4
    sol.x=[sol.x;daily0{t}.x];
    sol.objval=sol.objval+daily0{t}.objval;
    sol.mipgap=max(sol.mipgap,daily0{t}.mipgap);
   end
   m=joinmodels(z,0);
  else
   m=joinmodels(z,test-1);
   par=z{1}.par;par.Threads=4;par.TimeLimit=120;
   if test==2,m.start=runs{j,1}.x;end
   fprintf('Joining weather spell %d, %s\n',j,names(test));
   sol=gurobi(m,par);
  end
  assert(strcmp(sol.status,'OPTIMAL'),sol.status);
  x=sol.x; runs{j,test}=sol;
  err=m.A*x-m.rhs;
  res=max([0;abs(err(m.sense=='='));err(m.sense=='<');-err(m.sense=='>');m.lb-x;x-m.ub]);
  for r=1:numel(m.quadcon)
   zq=m.quadcon(r); res=max(res,abs(x'*zq.Qc*x+zq.q'*x-zq.rhs));
  end
  assert(res<1e-4,'Equation residual');
  vals=zeros(4,numel(v));di=zeros(4,2);xprev=z{1}.initial;
  maxstep=0;
  for d=1:4
   X=reshape(x((d-1)*576+(1:576)),24,24);
   sumv=sum(X,1); u=z{d};
   if test==1,xprev=u.initial;end
   sh=X(:,18:19);
   residual=[sh(1,:)-xprev;diff(sh)]-[.98*X(:,7)-(X(:,13)+X(:,14))/.95,...
       .98*.90*(X(:,2)+X(:,5))+.97*X(:,14)-X(:,15)/.95];
   assert(max(abs(residual),[],'all')<1e-4);
   grid=sumv(9);gas=sumv(11);py=sumv(13);cur=sumv(3)+sumv(6)+sumv(8);
   net=.00072*grid+.000202*gas-.12*.0015*py;
   fee=60*min(max(net,0),20)+90*min(max(net-20,0),20)+120*max(0,net-40);
   cost=.62*grid+.32*gas+.05*cur+.01*sumv(15)+(.015+.12-1.35*.12-.55*.10)*py+fee;
   obj=cost-fee+60*net-.04*sumv(22);
   assert(abs(sum(sumv([10 12])))<1e-6 && abs(u.m.obj(:)'*X(:)-obj)<1e-4);
   vals(d,:)=[cost,net,cur,grid,gas,py,sumv(8),sumv(15),sumv(14),obj];
   if test==1
     target=ref(ref.DOY==dat(d) & ref.Case=="D",:);
     assert(max(abs(vals(d,1:6)-target{1,5:10}))<.001,'Daily dispatch mismatch');
   end
   if d>1,maxstep=max(maxstep,max(abs(prevShare-X(1,20:21))));end
   prevShare=X(end,20:21);
   di(d,:)=sh(end,:)-u.initial;
   dailyRows(end+1,:)=[{j,names(test),dat(d)} num2cell([vals(d,:) xprev sh(end,:)])];
   xprev=sh(end,:);
   for hh=1:24
    hourRows(end+1,:)=[{j,names(test),dat(d),hh} num2cell(X(hh,:))];
   end
  end
  if test==3,assert(maxstep<=.15+1e-6);end
  assert(max(abs(di(end,:)))<1e-5 && abs(sum(vals(:,end))-sol.objval)<1e-4);
  totalRows(end+1,:)=[{j,names(test),string(sol.status)} num2cell([sum(vals,1),max(abs(di),[],1),maxstep,res,sol.mipgap])];
  fprintf('%d %s cost %.2f, CO2 %.2f, gap %.5g, residual %.3g\n',j,names(test),sum(vals(:,1)),sum(vals(:,2)),sol.mipgap,res);
 end
end
summary=cell2table(totalRows,'VariableNames',[{'Spell','Boundary','Status'},v,{'MaxMidnightHTDiff','MaxMidnightMTDiff','MaxShareJump','MaxResidual','RelativeGap'}]);
daily=cell2table(dailyRows,'VariableNames',[{'Spell','Boundary','DOY'},v,{'InitialHT','InitialMT','FinalHT','FinalMT'}]);
hourly=cell2table(hourRows,'VariableNames',{'Spell','Boundary','DOY','Hour','PVdir','PVcharge','PVcurt','WTdir','WTcharge','WTcurt','CSPcharge','CSPdump','GridBuy','GridSell','NGBuy','NGSell','Pyro','Sent','CCHP','ElecHeat','ElecCool','HT','MT','Lambda','Mu','Power','Heat','Cool'});
assert(~any(isfile(out)));
writetable(summary,out(1));writetable(daily,out(2));writetable(hourly,out(3));save(out(4),'daily','hourly','summary','runs','events');
end

function M=joinmodels(z,link)
% Exactly repeat the 24 h QCP blocks. Link 3 pairs of end/start states only.
n=576;N=4*n; M.modelsense='min';M.vtype=repmat('C',N,1);M.A=sparse(0,0);
M.obj=[];M.sense='';M.lb=[];M.ub=[];M.rhs=[];M.quadcon=struct('Qc',{},'q',{},'rhs',{},'sense',{});
for d=1:4
 m=z{d}.m;offset=(d-1)*n;prev=size(M.A,1);
 assert(numel(m.obj)==n);
 if link>0 && d<4
  idx=z{d}.terminal;assert(all(m.sense(idx)=='='));
  m.A(idx,:)=[];m.rhs(idx)=[];m.sense(idx)=[];
 end
 M.A=blkdiag(M.A,m.A);
 M.obj=[M.obj;m.obj(:)];M.sense=[M.sense;m.sense(:)];M.rhs=[M.rhs;m.rhs(:)];M.lb=[M.lb;m.lb(:)];M.ub=[M.ub;m.ub(:)];
 if link>0 && d>1
  for h=1:2
   r=prev+z{d}.startrow(h);
   assert(abs(M.rhs(r)-z{d}.initial(h))<1e-9);
   M.A(r,offset-n+(17+h)*24)=-1; M.rhs(r)=0;
  end
 end
 for r=1:numel(m.quadcon)
  qc=m.quadcon(r);[i,j,v]=find(qc.Qc);qc.Qc=sparse(i+offset,j+offset,v,N,N);
  [i,~,v]=find(qc.q);qc.q=sparse(i+offset,ones(size(i)),v,N,1);
  M.quadcon(end+1)=qc;
 end
end
if link==2
 for d=1:3
  for sh=19:20
   i=d*n+sh*24+1;j=(d-1)*n+(sh+1)*24;
   h=sparse([1;1],[i;j],[1;-1],1,N);
   M.A=[M.A;h;-h];M.sense=[M.sense;'<';'<'];M.rhs=[M.rhs;.15;.15];
  end
 end
end
end

% The following model constructor is derived from IES_caseD_dualTES_v22_fixed.m.
% Constraints, objective and limits unchanged. Only row markers and outputs added.
function out = dayModel(TD_FILE, seasonID, repID, opts)
% IES_caseD_dualTES_v22_fixed
% -------------------------------------------------------------------------
% Case D：双温层 TES
%   - 高温储热 HT：CSP 进入 HT，HT -> pyro，HT -> MT
%   - 中温储热 MT：接收 HT 级联热 + PV/WT 电转热，MT -> CCHP
%
% 本版核心修改：
%   1) CCHP 改为“可调分配比例”模型（lambda / mu / nu）
%   2) 取消燃气锅炉
%   3) 热只由【可调比例 CCHP + 电制热】供应
%   4) 冷只由【可调比例 CCHP + 电制冷】供应
%   5) 图中新增 CCHP 电/热/冷分配比例变化

if nargin < 4, opts = struct(); end

fprintf('\n=== IES_caseD_dualTES_v22_fixed ===\n');
fprintf('Case = D, seasonID = %d, repID = %d\n', seasonID, repID);

%% ----------------------------- 参数 -------------------------------------
PV_max          = get_opt(opts,'PV_max',1500);
WT_max          = get_opt(opts,'WT_max',1200);
CSP_max         = get_opt(opts,'CSP_max',2600);

eta_e2TES       = get_opt(opts,'eta_e2TES',0.88);
eta_ht_ch       = get_opt(opts,'eta_ht_ch',0.98);
eta_ht_dis      = get_opt(opts,'eta_ht_dis',0.95);
eta_mt_ch       = get_opt(opts,'eta_mt_ch',0.98);
eta_mt_dis      = get_opt(opts,'eta_mt_dis',0.95);
eta_ht2mt       = get_opt(opts,'eta_ht2mt',0.95);

HT_cap          = get_opt(opts,'HT_cap',2.2e4);
MT_cap          = get_opt(opts,'MT_cap',2.0e4);
HT_init_frac    = get_opt(opts,'HT_init_frac',0.35);
MT_init_frac    = get_opt(opts,'MT_init_frac',0.35);

HT_ch_max       = get_opt(opts,'HT_ch_max',3.5e3);
HT_dis_max      = get_opt(opts,'HT_dis_max',3.5e3);
MT_ch_max       = get_opt(opts,'MT_ch_max',3.0e3);
MT_dis_max      = get_opt(opts,'MT_dis_max',3.0e3);

Q_pyro_max      = get_opt(opts,'Q_pyro_max',4.5e3);
Q_cchp_max      = get_opt(opts,'Q_cchp_max',5.0e3);
Q_heat_max      = get_opt(opts,'Q_heat_max',4.5e3);      % 电制热最大热功率
Q_cool_ec_max   = get_opt(opts,'Q_cool_ec_max',4.5e3);   % 电制冷最大冷功率

COP_ec          = get_opt(opts,'COP_ec',2.8);
eta_eh          = get_opt(opts,'eta_eh',1.0);

% -------- 可调比例 CCHP 参数 --------
eta_base        = get_opt(opts,'eta_base_D', get_opt(opts,'eta_base',0.44));
COP_abs         = get_opt(opts,'COP_abs',0.90);
lambda_min      = get_opt(opts,'lambda_min_D', get_opt(opts,'lambda_min',0.20));
lambda_max      = get_opt(opts,'lambda_max_D', get_opt(opts,'lambda_max',0.78));
mu_min          = get_opt(opts,'mu_min',0.00);
mu_max          = get_opt(opts,'mu_max',1.00);
Ramp_lambda     = get_opt(opts,'Ramp_lambda',0.15);
Ramp_mu         = get_opt(opts,'Ramp_mu',0.15);

Q_pyro_min_caseD    = get_opt(opts,'Q_pyro_min_caseD',0);
Q_pyro_max_caseD    = get_opt(opts,'Q_pyro_max_caseD',11000);
betaD_min           = get_opt(opts,'betaD_min',0.18);   % 仅无基线时 fallback

% D 继承 B 的逐时热解基线
q_pyro_base_profile_D  = get_opt(opts,'q_pyro_base_profile_D',[]);
pyro_flex_up_caseD     = get_opt(opts,'pyro_flex_up_caseD',350);
pyro_flex_dn_caseD     = get_opt(opts,'pyro_flex_dn_caseD',150);
pyro_base_lb_frac_caseD = get_opt(opts,'pyro_base_lb_frac_caseD',0.70);
pyro_base_ub_frac_caseD = get_opt(opts,'pyro_base_ub_frac_caseD',1.90);

% 日总冷量分担比例
phiCool_D          = get_opt(opts,'phiCool_D',0.40);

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
C_cchp_e_credit = get_opt(opts,'C_cchp_e_credit_D', get_opt(opts,'C_cchp_e_credit',0.00));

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
G_stc    = 1000;
T_stc    = 25;
gamma_pv = -0.004;
NOCT     = 45;

GHI    = max(W.GHI, 0);
T_amb  = W.T2M(:);
T_cell = T_amb + (NOCT-20)/800 .* GHI;

P_PV_avail = PV_max .* (GHI./G_stc) .* (1 + gamma_pv.*(T_cell - T_stc));
P_PV_avail = max(0, min(P_PV_avail, PV_max));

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

DNI_ref     = get_opt(opts,'DNI_ref',800);
eta_csp_opt = get_opt(opts,'eta_csp_opt',0.95);
Q_CSP_avail = CSP_max .* eta_csp_opt .* max(0, W.DNI(:)) ./ DNI_ref;
Q_CSP_avail = max(0, min(Q_CSP_avail, CSP_max));

%% -------------------------- 变量索引（24*T） -----------------------------
pv_dir      = 0*T + (1:T);
pv_mt       = 1*T + (1:T);
pv_curt     = 2*T + (1:T);

wt_dir      = 3*T + (1:T);
wt_mt       = 4*T + (1:T);
wt_curt     = 5*T + (1:T);

csp_ht      = 6*T + (1:T);
csp_dump    = 7*T + (1:T);

grid_buy    = 8*T + (1:T);
grid_sell   = 9*T + (1:T);

ng_buy      = 10*T + (1:T);
ng_sell     = 11*T + (1:T);

q_pyro      = 12*T + (1:T);
q_ht2mt     = 13*T + (1:T);
q_cchp      = 14*T + (1:T);
q_eheat     = 15*T + (1:T);
q_cool_ec   = 16*T + (1:T);
S_ht        = 17*T + (1:T);
S_mt        = 18*T + (1:T);

lambda_v    = 19*T + (1:T);
mu_v        = 20*T + (1:T);
p_cchp_e    = 21*T + (1:T);
q_cchp_h    = 22*T + (1:T);
q_cchp_c    = 23*T + (1:T);

nvar = 24*T;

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
ub(pv_mt)     = P_PV_avail;
ub(pv_curt)   = P_PV_avail;
ub(wt_dir)    = P_WT_avail;
ub(wt_mt)     = P_WT_avail;
ub(wt_curt)   = P_WT_avail;
ub(csp_ht)    = min(Q_CSP_avail, HT_ch_max);
ub(csp_dump)  = Q_CSP_avail;
ub(grid_sell) = Sell_max;
ub(ng_sell)   = SellGas_max;
ub(q_pyro)    = Q_pyro_max;
ub(q_ht2mt)   = HT_dis_max;
ub(q_cchp)    = Q_cchp_max;
ub(q_eheat)   = Q_heat_max;
ub(q_cool_ec) = Q_cool_ec_max;
ub(S_ht)      = HT_cap;
ub(S_mt)      = MT_cap;

lb(lambda_v)  = lambda_min;
ub(lambda_v)  = lambda_max;
lb(mu_v)      = mu_min;
ub(mu_v)      = mu_max;
ub(p_cchp_e)  = eta_base * lambda_max * Q_cchp_max;
ub(q_cchp_h)  = Q_cchp_max;
ub(q_cchp_c)  = COP_abs * mu_max * Q_cchp_max;

Sht_init = HT_init_frac * HT_cap;
Smt_init = MT_init_frac * MT_cap;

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
    add_con([pv_dir(t), pv_mt(t), pv_curt(t)], [1 1 1], '=', P_PV_avail(t));

    % 2) WT split
    add_con([wt_dir(t), wt_mt(t), wt_curt(t)], [1 1 1], '=', P_WT_avail(t));

    % 3) CSP split
    add_con([csp_ht(t), csp_dump(t)], [1 1], '=', Q_CSP_avail(t));

    % 4) Direct bus: wind and PV allocated to storage are already excluded by splits 1 and 2.
    add_con([pv_dir(t), wt_dir(t), p_cchp_e(t), grid_buy(t), grid_sell(t), ...
             q_cool_ec(t), q_eheat(t)], ...
            [1, 1, 1, 1, -1, -1/COP_ec, -1/eta_eh], ...
            '=', P_e_load(t));

    % 5) Heat balance：仅 CCHP + 电制热
    add_con([q_cchp_h(t), q_eheat(t)], [1, 1], '=', P_h_load(t));

    % 6) Cool balance：仅 CCHP + 电制冷
    add_con([q_cchp_c(t), q_cool_ec(t)], [1, 1], '=', P_c_load(t));

    % 7) Gas balance：取消锅炉
    add_con([ng_buy(t), ng_sell(t), q_pyro(t)], [1, -1, gas_yield_kWh], '=', P_g_load(t));

    % 8) HT 充放功率上限
    add_con(csp_ht(t), 1, '<', HT_ch_max);
    add_con([q_pyro(t), q_ht2mt(t)], [1, 1], '<', HT_dis_max);

    % 9) MT 充放功率上限
    add_con([pv_mt(t), wt_mt(t)], [eta_e2TES, eta_e2TES], '<', MT_ch_max);
    add_con(q_cchp(t), 1, '<', MT_dis_max);

    % 10) HT dynamic
    if t == 1
        startrow(1)=row+1;
        add_con([S_ht(t), csp_ht(t), q_pyro(t), q_ht2mt(t)], ...
                [1, -eta_ht_ch, 1/eta_ht_dis, 1/eta_ht_dis], '=', Sht_init);
    else
        add_con([S_ht(t), S_ht(t-1), csp_ht(t), q_pyro(t), q_ht2mt(t)], ...
                [1, -1, -eta_ht_ch, 1/eta_ht_dis, 1/eta_ht_dis], '=', 0);
    end

    % 11) MT dynamic
    if t == 1
        startrow(2)=row+1;
        add_con([S_mt(t), pv_mt(t), wt_mt(t), q_ht2mt(t), q_cchp(t)], ...
                [1, -eta_mt_ch*eta_e2TES, -eta_mt_ch*eta_e2TES, -eta_ht2mt, 1/eta_mt_dis], '=', Smt_init);
    else
        add_con([S_mt(t), S_mt(t-1), pv_mt(t), wt_mt(t), q_ht2mt(t), q_cchp(t)], ...
                [1, -1, -eta_mt_ch*eta_e2TES, -eta_mt_ch*eta_e2TES, -eta_ht2mt, 1/eta_mt_dis], '=', 0);
    end

    % 12) CCHP 分配边界
    add_con([lambda_v(t), mu_v(t)], [1, 1], '<', 1);

    % 12.1) 给 CCHP 电侧一个显式下界：p_cchp_e >= eta_base * lambda_min * q_cchp
    if lambda_min > 1e-9
        add_con([p_cchp_e(t), q_cchp(t)], [1, -eta_base*lambda_min], '>', 0);
    end
end

% 14) 末端 SOC 回到初值
terminal=[row+1 row+2];
        add_con(S_ht(T), 1, '=', Sht_init);
add_con(S_mt(T), 1, '=', Smt_init);

% 15) D 的热解约束：
%     若主程序传入了 B 的逐时热解基线，则 D 在其基础上“更宽松地上下浮动”
%     否则回退到 betaD_min 的旧逻辑
if ~isempty(q_pyro_base_profile_D)
    q_baseD = q_pyro_base_profile_D(:);
    if numel(q_baseD) ~= T
        error('Case D: q_pyro_base_profile_D 长度必须为 %d。', T);
    end

    for t = 1:T
        q_lb_t = max([0, q_baseD(t) - pyro_flex_dn_caseD, pyro_base_lb_frac_caseD * q_baseD(t)]);
        q_ub_t = max(q_baseD(t) + pyro_flex_up_caseD, pyro_base_ub_frac_caseD * q_baseD(t));
        q_ub_t = min(q_ub_t, Q_pyro_max);
        if q_ub_t < q_lb_t
            q_ub_t = q_lb_t;
        end
        add_con(q_pyro(t), 1, '>', q_lb_t);
        add_con(q_pyro(t), 1, '<', q_ub_t);
    end
else
    for t = 1:T
        if betaD_min > 1e-9
            add_con([q_pyro(t), q_ht2mt(t)], [1-betaD_min, -betaD_min], '>', 0);
        end
    end
end

% 16) D 的热解总量上下限
add_con(q_pyro, ones(1,T), '>', Q_pyro_min_caseD);
add_con(q_pyro, ones(1,T), '<', Q_pyro_max_caseD);

% 17) D 的日总冷量分担约束
if phiCool_D > 1e-9
    add_con(q_cchp_c, ones(1,T), '>', phiCool_D * sum(P_c_load));
end

% 18) lambda / mu 爬坡约束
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

    qc = qc + 1;
    QcM = sparse(nvar,nvar);
    QcM(ilam, iq) = eta_base/2; QcM(iq, ilam) = eta_base/2;
    qv  = sparse(nvar,1); qv(ipe) = -1;
    quadcon(qc).Qc = QcM; quadcon(qc).q = qv; quadcon(qc).rhs = 0; quadcon(qc).sense = '=';

    qc = qc + 1;
    QcM = sparse(nvar,nvar);
    QcM(imu, iq) = COP_abs/2; QcM(iq, imu) = COP_abs/2;
    qv  = sparse(nvar,1); qv(iqc) = -1;
    quadcon(qc).Qc = QcM; quadcon(qc).q = qv; quadcon(qc).rhs = 0; quadcon(qc).sense = '=';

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
out.m=model;out.par=params;out.initial=[Sht_init,Smt_init];out.startrow=startrow;out.terminal=terminal;
end

function val = get_opt(opts, name, defaultVal)
if isstruct(opts) && isfield(opts,name) && ~isempty(opts.(name))
    val = opts.(name);
else
    val = defaultVal;
end
end


function [loadS, loadParam] = local_get_loads(T2M, tAxis, seasonID, scaleFactor, opts)
mode = lower(string(get_opt(opts,'load_interface_mode','external_function')));
funcName = char(get_opt(opts,'load_function_name','load_model_T2M_seasonal_v22'));
funcOpts = get_opt(opts,'load_function_opts',struct());
manualLoad = get_opt(opts,'manual_load_profile',struct('P_e',[],'P_h',[],'P_c',[],'P_g',[]));

if ~isfield(funcOpts,'scaleFactor') || isempty(funcOpts.scaleFactor)
    funcOpts.scaleFactor = scaleFactor;
end

if mode == "manual_profile"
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
