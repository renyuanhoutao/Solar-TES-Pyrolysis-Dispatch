function result=run_chronological_D_busuan()
% Compare independent and linked inventories on replayed days with fixed CCHP shares.
cfg=paper_paths(); here=cfg.out;
root=cfg.root;
p0=cfg.out;
dest=cfg.sens;
q=load(fullfile(cfg.val,'dispatch_validation_tables_fixed.mat'),'assignedMedoidDOY');
med=q.assignedMedoidDOY(:,15);
a=load(cfg.ref,'TD');
N=8760; Y=zeros(N,22); start=zeros(365,2); selected=zeros(365,1);
for s=1:4
 for r=1:2
  f=fullfile(cfg.base,sprintf('ABCD_dispatch_SW_MVK_ISODATA_Krep2_S%d_R%d_fixed.mat',s,r));
  g=load(f,'RES'); B=g.RES.outB; D=g.RES.outD; u=D.params; z=D.ts; L=D.inputs;
  did=find(med==a.TD.season(s).repDayDOY(r));
  assert(numel(did)==g.RES.meta.weightDays);
  b=B.ts.Q_pyro(:); lam=z.CCHP_lambda; mu=z.CCHP_mu;
  if ~isfield(u,'pyro_base_lb_frac_caseD'),u.pyro_base_lb_frac_caseD=.70;end
  if ~isfield(u,'pyro_base_ub_frac_caseD'),u.pyro_base_ub_frac_caseD=1.90;end
  yl=max([0*b b-u.pyro_flex_dn_caseD u.pyro_base_lb_frac_caseD*b],[],2);
  yu=min([0*b+u.Q_pyro_max max(b+u.pyro_flex_up_caseD,u.pyro_base_ub_frac_caseD*b) L.P_g_load/.22],[],2);
  eta=u.eta_base; credit=0;
  if s==4, eta=u.eta_base_D;credit=u.C_cchp_e_credit_D;end
  one=ones(24,1);
  e=eta*lam; h=1-lam-mu; c=mu*u.COP_abs;
  H=L.P_h_load; C=L.P_c_load; E=L.P_e_load+H+C/u.COP_ec;
  V=z.PV_used+z.WT_used+z.PV_curt+z.WT_curt;
  A=[V z.CSP_toHT+z.CSP_dump E L.P_g_load e+h+c/u.COP_ec h c H C yl yu ...
     one*[u.HT_cap u.MT_cap u.HT_ch_max u.HT_dis_max u.MT_ch_max min(u.MT_dis_max,u.Q_cchp_max) ...
       u.eta_ht2mt u.Q_pyro_min_caseD u.Q_pyro_max_caseD u.phiCool_D] e*credit];
  assert(max(abs(e.*z.Q_cchp-z.CCHP_e))<1e-3);
  for d=did'
   Y(24*(d-1)+(1:24),:)=A;
   start(d,:)=[z.S_HT_init z.S_MT_init]; selected(d)=2*s-2+r;
  end
 end
end
assert(all(selected>0));
% Direct renewable, P2H electrical, CSP to HT, CCHP input, pyrolysis,
% cascade sent, HT and MT inventory. GHI/PV and wind routes are pooled
% because they have identical curtailment fees, routing and conversion.
I=speye(N); Z=sparse(N,N); diagx=@(x)spdiags(x,0,N,N);
F=kron(speye(365),sparse(ones(1,24))); R=1:24:N;
A=[I I Z Z Z Z Z Z; I Z Z diagx(Y(:,5)) Z Z Z Z; ...
 Z Z Z diagx(Y(:,6)) Z Z Z Z; Z Z Z -diagx(Y(:,6)) Z Z Z Z; ...
 Z Z Z diagx(Y(:,7)) Z Z Z Z; Z Z Z -diagx(Y(:,7)) Z Z Z Z; ...
 Z Z Z Z I I Z Z; kron(sparse([0 0 0 0 1 0 0 0]),F); ...
 kron(sparse([0 0 0 0 -1 0 0 0]),F); kron(sparse([0 0 0 -1 0 0 0 0]),F*diagx(Y(:,7)))];
b=[Y(:,1);Y(:,3);Y(:,8);4500-Y(:,8);Y(:,9);4500-Y(:,9);Y(:,15);Y(R,20);-Y(R,19);-Y(R,21).*(F*Y(:,9))];
m.lb=reshape([zeros(N,4) Y(:,10) zeros(N,3)],[],1);
m.ub=reshape([Y(:,1) Y(:,16)/.90 min(Y(:,2),Y(:,14)) Y(:,17) Y(:,11) Y(:,15) Y(:,12:13)],[],1);
pe=.62+.00072*60; pg=.32+.000202*60;
m.obj=reshape([ones(N,1)*[-pe-.05 -.05 -.05] .01-Y(:,22)-pe*Y(:,5) ...
    ones(N,1)*[.015+(1-1.35)*.12-.55*.10-.22*pg-60*.12*.0015 0 0 0]],[],1);
m.modelsense='min'; params=struct('OutputFlag',0,'Threads',2,'FeasibilityTol',1e-7,'OptimalityTol',1e-8);
states=cell(2,1); out=zeros(2,9);
for it=1:2
 lag=sparse(2:N,1:N-1,ones(N-1,1),N,N);
 if it==1, rest=R; else, rest=1; end
 lag(rest,:)=0; B=I-lag;
 u0=zeros(N,2); u0(rest,:)=start((rest-1)/24+1,:);
 last=rest-1; last(1)=N;
 m.ub(6*N+last)=u0(rest,1);m.lb(6*N+last)=u0(rest,1);
 m.ub(7*N+last)=u0(rest,2);m.lb(7*N+last)=u0(rest,2);
 if it==1
    % Reset each day to its own initial state (also at season changes).
    m.lb(6*N+24:24:7*N)=start(:,1);m.ub(6*N+24:24:7*N)=start(:,1);
    m.lb(7*N+24:24:8*N)=start(:,2);m.ub(7*N+24:24:8*N)=start(:,2);
 else
    % An inventory crossing a season boundary must fit both capacities
    % before any flow during the first hour of the incoming season.
    for j=1:2
        ix=(5+j)*N+(1:N-1);
        m.ub(ix)=min(Y(1:end-1,11+j),Y(2:end,11+j));
    end
 end
 m.A=[A;Z Z -.98*I Z I/.95 I/.95 B Z;Z -.98*.9*I Z I/.95 Z -diagx(Y(:,18)) Z B];
 m.rhs=[b;u0(:)];
 m.sense=[repmat('<',numel(b),1);repmat('=',2*N,1)];
 solution=gurobi(m,params);
 assert(strcmp(solution.status,'OPTIMAL'),solution.status);
 x=solution.x;
 gap=max([A*x-b; abs(m.A(numel(b)+1:end,:)*x-u0(:));x-m.ub;m.lb-x]);
 assert(gap<1e-4);
 X=reshape(x,N,8); states{it}=X;
 grid=Y(:,3)-X(:,1)-Y(:,5).*X(:,4);gas=Y(:,4)-.22*X(:,5);
 curt=Y(:,1)+Y(:,2)-sum(X(:,1:3),2); pyro=X(:,5);
 co2=F*(.00072*grid+.000202*gas-.12*.0015*pyro);
 fee=60*min(20,max(co2,0))+90*min(20,max(co2-20,0))+120*max(co2-40,0);
 cost=sum(.62*grid+.32*gas+.05*curt+.01*X(:,4)+(.015+.12-1.35*.12-.55*.1)*pyro)+sum(fee);
 out(it,:)=[cost sum(co2) sum(curt) sum(grid) sum(gas) sum(pyro) sum(X(:,4)) sum(X(:,6)) gap];
 % Release every daily terminal equality before the linked solve.
 m.lb(6*N+1:end)=0; m.ub(6*N+1:end)=reshape(Y(:,12:13),[],1);
end
result=[table(["Cyclic";"Linked"],'VariableNames',{'Boundary'}) array2table(out,'VariableNames',{'Cost','NetCO2','Curt','Grid','NG','Pyro','CCHP','Cascade','MaxGap'})];
disp(result);
baselineAnnual=readtable(fullfile(cfg.base,'annual.csv'),'TextType','string');
assert(abs(out(1,1)-baselineAnnual.Cost_CNY(baselineAnnual.Case=="D"))<10, 'Check objective and preset consistency.');
writetable(result,fullfile(dest,'chronological_D_annual_busuan.csv'));
save(fullfile(dest,'chronological_D_busuan.mat'),'med','selected','result','states','Y','start','-v7');
end
