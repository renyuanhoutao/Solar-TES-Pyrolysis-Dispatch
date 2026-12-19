function [v,err]=day_metrics(o)
t=o.ts; p=o.params; m=o.metrics; a=o.inputs; w=a.W;
if isfield(t,'S_MT')
    xp=t.PV_toMT; xw=t.WT_toMT; heater=t.Q_heat_MT; cas=sum(t.Q_HT2MT);
    gap=max(abs([t.S_HT(end)-t.S_HT_init t.S_MT(end)-t.S_MT_init]));
else
    xp=t.PV_toTES; xw=t.WT_toTES; heater=t.Q_heat; cas=0;
    gap=abs(t.S_tes(end)-t.S_tes_init);
end
G=max(0,w.GHI(:)); Tc=w.T2M(:)+25/800*G;
pv=max(0,min(p.PV_max*G/1000.*(1-.004*(Tc-25)),p.PV_max));
u=max(w.WS10M(:),0).*(p.hubH/10)^p.alpha_ws;
wind=zeros(size(u)); h=u>=p.v_ci & u<p.v_r;
wind(h)=p.WT_max*(u(h).^3-p.v_ci^3)/(p.v_r^3-p.v_ci^3);
wind(u>=p.v_r & u<p.v_co)=p.WT_max;
spl=[pv-t.PV_dir-xp-t.PV_curt,wind-t.WT_dir-xw-t.WT_curt];
heatE=heater/p.eta_eh; coolE=t.Q_cool_ec/p.COP_ec;
res=[pv+wind-t.PV_curt-t.WT_curt+t.CCHP_e+t.GridBuy-t.GridSell-(a.P_e_load+heatE+coolE+xp+xw), ...
    t.CCHP_h+heater-a.P_h_load,t.CCHP_c+t.Q_cool_ec-a.P_c_load,...
    t.NGBuy-t.NGSell+t.Q_pyro*p.gas_yield_kWh-a.P_g_load];
err=[max(abs(res),[],1),max(abs(spl),[],'all'),gap];
dump=sum(t.CSP_dump);
v=[o.totalCost,m.CO2_total,m.CurtTotal+dump,m.NGBuy,m.GridBuy,m.Qpyro,m.Char_kg,...
    m.CO2_gross,m.CO2_char_seq,m.CurtTotal,dump,m.CCHP_e_total,m.CCHP_h_total,...
    m.CCHP_c_total,m.Qcchp,sum(xp+xw),cas,m.Gas_kWh,sum(heatE),sum(coolE),sum(t.PV_dir+t.WT_dir)];
end
