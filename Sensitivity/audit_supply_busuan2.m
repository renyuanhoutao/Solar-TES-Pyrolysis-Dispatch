function t = audit_supply_busuan2()
% Read hourly supply limits and load settings from the baseline.
cfg=paper_paths(); here=cfg.out; dir0=cfg.out;
out=fullfile(cfg.sens,["audit_supply_hourly_busuan2.csv","audit_supply_settings_busuan2.csv"]);
assert(~any(isfile(out)))
a=load(cfg.ref,'TD');
t=table();rows={};
for s=1:4
 for r=1:2
  f=fullfile(cfg.base,sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d_fixed.mat',s,r));
  z=load(f,'RES'); d=z.RES.outD; m=d.params.load_function_opts;
  w=z.RES.meta.weightDays; doy=a.TD.season(s).repDayDOY(r);
  assert(w==a.TD.season(s).weightDays(r))
  rows(end+1,:)={s,r,doy,w,d.params.load_function_name,m.buildingType,m.loadMode,m.scaleFactor,m.flexLevel,...
      m.hybridAlpha_e,m.hybridAlpha_h,m.hybridAlpha_c,m.hybridAlpha_g,m.seasonElecScale(s),m.seasonHeatScale(s),...
      m.seasonCoolScale(s),m.seasonGasScale(s),d.params.apply_post_load_adjustment}; %#ok<AGROW>
  L=d.inputs;W=L.W;
  h=array2table([ones(24,1)*[s r doy w] (1:24)' W.DNI(:) W.GHI(:) W.DHI(:) W.T2M(:) W.WS10M(:) L.P_e_load(:) L.P_h_load(:) L.P_c_load(:) L.P_g_load(:)],...
   'VariableNames',{'Season','Rep','DOY','Weight','Hour','DNI','GHI','DHI','T2M','WS10M','Electricity','Heat','Cooling','Gas'});
  for c='ABCD'
   x=z.RES.(['out' c]); y=x.ts;
   assert(isequaln(L.P_e_load,x.inputs.P_e_load) && isequaln(L.P_c_load,x.inputs.P_c_load) && ...
    isequaln(L.P_h_load,x.inputs.P_h_load) && isequaln(L.P_g_load,x.inputs.P_g_load));
   assert(max(abs(y.NGBuy+0.22*y.Q_pyro-L.P_g_load))<1e-5);
   h.(['Grid_' c])=y.GridBuy(:);
   h.(['Gas_' c])=y.NGBuy(:);
  end
  t=[t;h]; %#ok<AGROW>
 end
end
params=cell2table(rows,'VariableNames',{'Season','Rep','DOY','Weight','Generator','Building','Mode','Scale','Flex','AlphaE','AlphaH','AlphaC','AlphaG','SeasonE','SeasonH','SeasonC','SeasonG','PostAdjust'});
assert(height(t)==192 && sum(params.Weight)==365);
disp(params(1:2:7,:));disp(max(t{:,15:end},[],1));
writetable(t,out(1));writetable(params,out(2));
end
