function [summary,independent,connected] = chron_A_compare_busuan
% Compare daily closure and connected inventory with prescribed hourly CCHP fractions.
cfg=paper_paths(); here=cfg.out;
root=cfg.root; out=cfg.val;
src=fullfile(out,'chron_A_2022_daily_busuan.mat');
if ~isfile(src), chron_A_daily_busuan(); end
d=load(src); x=d.hourly; N=height(x); assert(N==8760 && max(abs(d.checks{:,1:6}),[],'all')<1e-4);
for s=1:4
    o=d.cases{s};
    assert(o.C_pv_curt==.05 && o.C_wt_curt==.05 && o.C_csp_dump==.05 && ...
        o.EF_grid==.00072 && o.EF_gas==.000202 && o.price_co2_lin==60);
end
% Merge wind and PV because their prices, penalties, conversion and bus are
% identical and they have only separate nonnegative source splits.
R=x.PV_avail+x.WT_avail; H=x.CSP_avail;
A=x.EtaBase.*x.Lambda; B=x.COPabs.*x.Mu; C=1-x.Lambda-x.Mu;
assert(all(min([A B C])>=-1e-7) && all(x.E_load>=0) && all(x.G_load>=0));
C=max(C,0); B=max(B,0); A=max(A,0);
P=x.E_load+x.H_load+x.C_load./x.COPec;
F=A+C+B./x.COPec;
% Variables in each block: direct wind+PV, wind+PV to heat, CSP delivered,
% purchased electricity, CCHP heat input, stored heat at the end of the hour.
I=speye(N); Z=sparse(N,N); D=I-sparse(2:N,1:N-1,1,N,N);
M.A=[I,I,Z,Z,Z,Z; Z,.9*I,I,Z,Z,Z; I,Z,Z,I,spdiags(F,0,N,N),Z; ...
    Z,-.98*.9*I,-.98*I,Z,I/.95,D; Z,Z,Z,Z,spdiags(C,0,N,N),Z; ...
    Z,Z,Z,Z,spdiags(B,0,N,N),Z; Z,Z,Z,Z,-spdiags(C,0,N,N),Z; ...
    Z,Z,Z,Z,-spdiags(B,0,N,N),Z];
e=ones(N,1); z=zeros(N,1); initial=28000*.28; rhs0=z; rhs0(1)=initial;
M.rhs=[R;3400*e;P;rhs0;x.H_load;x.C_load;x.LHeat-x.H_load;x.LCool-x.C_load];
M.sense=[repmat('<',2*N,1);repmat('=',2*N,1);repmat('<',4*N,1)];
M.lb=zeros(6*N,1); M.ub=[R;R;min(H,3400);inf(N,1);min(3300,x.LCCHP);28000*e];
M.obj=[-.05*e;-.05*e;-.05*e;(.62+.00072*60)*e;.01*e-x.Ecredit.*A;z];
M.objcon=sum((.32+.000202*60)*x.G_load+.05*(R+H));
M.modelsense='min';
opts=struct('OutputFlag',0,'TimeLimit',120,'Method',1,'Threads',2);
summary=table();
for k=1:2
    if k==1
        terminal=(24:24:N)'; mode="DayReset";
    else
        terminal=N; mode="Linked";
    end
    model=M;
    model.lb(5*N+terminal)=initial;
    model.ub(5*N+terminal)=initial;
    r=gurobi(model,opts);
    assert(strcmp(r.status,'OPTIMAL'),'Unsolved LP: %s',r.status);
    v=reshape(r.x,N,6); check=model.A*r.x-model.rhs; eq=(model.sense=='=');
    viol=max([abs(check(eq));check(~eq);r.x-model.ub;model.lb-r.x]);
    assert(viol<1e-5);
    q=v(:,5); grid=v(:,4); stock=v(:,6); midnight=stock(24:24:end);
    ec=x.C_load-B.*q; heat=x.H_load-C.*q;
    pvwt=R-v(:,1)-v(:,2); csp=H-v(:,3);
    assert(max(abs(v(:,1)+A.*q+grid-ec./x.COPec-heat-x.E_load))<1e-5);
    co2=.00072*grid+.000202*x.G_load;
    dco2=sum(reshape(co2,24,365),1)';
    fee=60*min(20,dco2)+90*min(20,max(0,dco2-20))+120*max(0,dco2-40);
    basic=.62*grid+.32*x.G_load+.05*(pvwt+csp)+.01*q;
    obj=basic+60*co2-x.Ecredit.*A.*q;
    assert(abs(sum(obj)-r.objval)<1e-5);
    dailyCost=sum(reshape(basic,24,365),1)'+fee;
    summary=[summary;table(mode,string(r.status),r.runtime,viol,sum(obj),sum(dailyCost),sum(co2), ...
        sum(pvwt+csp),sum(grid),sum(x.G_load),sum(q),sum(v(:,2)),sum(csp),sum(pvwt), ...
        min(midnight),max(midnight),max(abs(midnight-initial)),nnz(abs(midnight-initial)>1e-4), ...
        min(stock),max(stock),stock(end),'VariableNames',{'Mode','Status','Solve_s','Violation', ...
        'Objective_CNY','Cost_CNY','NetCO2_t','CombinedCurt_kWhEq','Grid_kWh','NG_kWh', ...
        'CHP_kWhth','PowerToHeat_kWh','CSPdump_kWhth','PVWTcurt_kWh','MinMidnight_kWhth', ...
        'MaxMidnight_kWhth','MaxShift_kWhth','ChangedEnds','MinStock_kWhth','MaxStock_kWhth','EndStock_kWhth'})]; %#ok<AGROW>
    v=array2table(v,'VariableNames',{'Direct','PowerToHeat','CSPin','Grid','Qchp','S'});
    v.Time=d.t; v.Ec=ec; v.Heat=heat; v.PVWTcurt=pvwt; v.CSPdump=csp;
    v.CCHP_e=A.*q; v.CCHP_h=C.*q; v.CCHP_c=B.*q; v.NG=x.G_load;
    v.Lambda=x.Lambda; v.Mu=x.Mu; v.CO2=co2;
    if k==1
        independent=v;
        fprintf('Fixed-fraction day-reset versus nonconvex archived solve: cost %.6g, objective %.6g CNY\n', ...
            sum(dailyCost-d.checks.Cost),sum(obj)-sum(d.checks.Objective));
    else
        connected=v;
    end
end
assert(summary.Objective_CNY(2)<=summary.Objective_CNY(1)+1e-5);
disp(summary)
save(fullfile(out,'chron_A_linked_busuan.mat'),'summary','independent','connected','-v7');
writetable(summary,fullfile(out,'chron_A_linked_busuan.csv'));
end
