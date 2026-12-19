function t=benchmark_dispatch_busuan2(mode)
% Run 'eight' and 'calendar' in separate fresh Windows MATLAB sessions.
cfg=paper_paths(); here=cfg.out;
root=cfg.root;
dir0=cfg.out;
dst=fullfile(cfg.sens,sprintf('bench_%s_busuan2.csv',mode));
assert(~isfile(dst)); assert(any(strcmp(mode,{'eight','calendar'})));
G=readtable(cfg.daily,'TextType','string');
file=cfg.calendar; F=load(file,'TD');
ref=zeros(365,4,6); valid=false(365,4); cases='ABCD'; params=cell(4,1);
for i=1:4
 x=sortrows(G(G.Case==string(cases(i)),:),'DOY');
 ref(:,i,:)=reshape(x{:,5:10},365,1,6);valid(:,i)=x.Status=="OPTIMAL";
 a=load(fullfile(cfg.base,sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R1_fixed.mat',i)),'RES');
 o=a.RES.outA.params;
 o.makeFig=false;o.LogToConsole=0;o.saveResult=false;
 params{i}=o;
end
selected=load(cfg.ref,'TD'); doys=[selected.TD.season.repDayDOY];if strcmp(mode,'calendar'),doys=1:365;end
disp(version);disp(computer);
% One warm-up day (not counted). The timed section contains model building,
% TD-file reads, solving and in-memory postprocessing only. No plotting.
proc=System.Diagnostics.Process.GetCurrentProcess();
s=1; j=find(F.TD.season(s).repDayDOY==selected.TD.season(1).repDayDOY(1));
oneDay(file,s,j,params{s});
proc.Refresh();warm=double(proc.WorkingSet64)/2^20;
t0=zeros(numel(doys),8);
for i=1:numel(doys)
 d=doys(i); s=1+floor(mod(month(datetime(2022,1,1)+days(d-1))-3,12)/3);
 j=find(F.TD.season(s).repDayDOY==d); assert(isscalar(j))
 start=tic;
 [u,ok]=oneDay(file,s,j,params{s});
 tm=toc(start);
 proc.Refresh(); mem=double(proc.WorkingSet64)/2^20; peak=double(proc.PeakWorkingSet64)/2^20;
 assert(isequal(valid(d,:),ok),'Status mismatch at %d',d)
 raw=squeeze(ref(d,:,:));
 gap=max(abs(raw(ok,:)-u(ok,:)),[],'all');
 assert(isfinite(gap) && gap<0.02,'Different archive at %d, gap %.8g',d,gap);
 t0(i,:)=[d,4,nnz(ok),tm,warm,mem,peak,gap];
 if mod(i,50)==0,fprintf('Checked %d dates\n',i);end
end
t=array2table(t0,'VariableNames',{'DOY','Scheduled','Optimal','Seconds','WarmRSS_MiB','AfterDayRSS_MiB','LifetimePeakRSS_MiB','ArchiveGap'});
writetable(t,dst);
fprintf('%s: scheduled %d, time %.4fs, warm %.2f MiB, sampled %.2f MiB, peak %.2f MiB, err %.7g\n',mode,sum(t.Scheduled),sum(t.Seconds),warm,max(t.AfterDayRSS_MiB),max(t.LifetimePeakRSS_MiB),max(t.ArchiveGap));
end
function [v,ok]=oneDay(file,s,j,p)
v=nan(4,6);ok=false(1,4);letters='ABCD';
for i=1:4
 q=p;
 if i==3,q.q_pyro_base_profile=b;end
 if i==4,q.q_pyro_base_profile_D=b;end
 try
  if i<4
   evalc('x=IES_caseABC_singleTES_v22_fixed(file,s,j,letters(i),q);');
  else
   evalc('x=IES_caseD_dualTES_v22_fixed(file,s,j,q);');
  end
 catch err
  if i==4 && contains(err.message,'INFEASIBLE'),continue;end
  rethrow(err)
 end
 if i==2,b=x.ts.Q_pyro;end
 m=x.metrics;ok(i)=strcmp(x.status,'OPTIMAL');
 v(i,:)=[x.totalCost m.CO2_net m.CurtTotal+sum(x.ts.CSP_dump) m.GridBuy m.NGBuy m.Qpyro];
end
end
