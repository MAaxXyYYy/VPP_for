function region_reservation_RO_10MW_Final()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  region_reservation_RO_10MW_Final.m (原始参数版)
%  说明：
%  1. 参数已恢复为你原始上传文件中的数值 (0.10, 1500等)。
%  2. 保留了 params 结构体打包修复，以支持滚动调度代码运行。
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ======================== 0) 参数与日序列 =================
clear; clc; rng(1);

% ---------- 基本 ----------
N    = 24;            
dt   = 1.0;           
hr   = 0:(N-1);       

% PCC
Pimp_max  = 16000;    
Pexp_max  = 12000;    
Pgrid_box = [-Pexp_max, Pimp_max];
Rgrid     = 10000;    

% BESS (保持原文件设置：5MW / 10MWh)
eta_c    = 0.95; eta_d    = 0.95;
Ebat_box = [500 10000];   
Pch_max  = 5000; Pdis_max = 5000;          

% HVAC
rho_hv = 0.94; eta_hv = 3.50; Phv_max = 5000;       
T_ref = 30; C_th  = 6000;         
is_day = (hr>=8 & hr<=18); is_even = (hr>=19 & hr<=22); is_night = ~is_day & ~is_even; 
Tmin = zeros(1,N); Tmax = zeros(1,N);
Tmin(is_day)=24.0; Tmax(is_day)=26.0;  
Tmin(is_even)=24.0; Tmax(is_even)=28.0;  
Tmin(is_night)=25.0; Tmax(is_night)=29.0;  
Ehv_min = smoothdata(C_th * (T_ref - Tmax),'movmean',3);
Ehv_max = smoothdata(C_th * (T_ref - Tmin),'movmean',3);
Eh_box  = [ max(0, floor(min(Ehv_min)-200)), ceil(max(Ehv_max)+200) ]; 

% 标称热扰动
H_seq = -350 * exp(-0.5*((hr-15)./3.0).^2) + ...
         50  * exp(-0.5*((hr-6 )./2.5).^2) - ...
         40  * exp(-0.5*((hr-19)./1.5).^2); 

% EV
Cev_box=[0 4500]; Pev_sta=4000;              
Cev_floor=1500; Cev_amp=2500;              
shape=zeros(size(hr)); mask=(hr>=7 & hr<=22);
shape(mask)=sin((pi/(22-7))*(hr(mask)-7));
boost=ones(size(hr)); boost(hr>=11 & hr<=16)=1.15;                  
Cev_cap=(Cev_floor + Cev_amp .* shape) .* boost;   
Cev_cap=min(max(Cev_cap, Cev_box(1)), Cev_box(2));
beta_ev=0.08*ones(1,N); beta_ev(is_day)=0.42; beta_ev(is_even)=0.12;      
Lev_seq=beta_ev .* Cev_cap; 

% PV/WT/Load (标称)
alpha_pv=0.35; alpha_wt=0.35;
pv_peak=16500; Pv_seq=pv_peak*exp(-0.5*((hr-12.3)/3.1).^2); Pv_seq(hr<6|hr>19)=0;
Wt_seq=5000+1500*sin(2*pi*(hr-3)/24)+1500*exp(-0.5*((hr-21)/1.3).^2); Wt_seq=max(Wt_seq,2000); 
Ld_seq=10000+3000*exp(-0.5*((hr-8)/2.1).^2)+4000*exp(-0.5*((hr-19.2)/2.3).^2)-500*exp(-0.5*((hr-13)/2.0).^2);

% ---------- [已恢复] 原始上传代码中的参数 (较宽松) ----------
RO.pct_pv = 0.10;      % 恢复为 0.10
RO.pct_wt = 0.10;      % 恢复为 0.10
RO.abs_ld = 1500;      % 恢复为 1500

RO.abs_ce = 400;       % 恢复为 400
RO.abs_h  = 40;        % 恢复为 40
RO.abs_lev= 200;       % 恢复为 200

USE_RO_CTRL = true;
w_seq = [ Pv_seq; Wt_seq; Ld_seq; Cev_cap; H_seq; Lev_seq ];

[scriptPath, ~, ~] = fileparts(mfilename('fullpath'));
if isempty(scriptPath), scriptPath = pwd; end
fprintf('[RO-Mode] 原始宽松参数已加载 (PV=10%%, Load=1500)\n');

%% ======================== 1) 求解器设置 =============================
FEAS_TOL  = 5e-3;
CUT_MIN   = 1e-2;
CUT_DEEP  = 0.35;
MERGE_TOL = 1e-6;
V_CAP     = 64;

SOLVER = 'cplex'; 
opt = sdpsettings('solver',SOLVER,'verbose',0,'cachesolvers',1);
switch SOLVER
    case 'cplex', opt.cplex.display = 0; opt.cplex.timelimit = 3;
    case 'gurobi', opt.gurobi.OutputFlag = 0; opt.gurobi.TimeLimit = 3;
end

%% ======================== 2) 容器 ======================================
Vcell  = cell(N+1,1);
planes = cell(N+1,1);
RODBG.margins = nan(6,N); 

%% ======================== 3) 终端集合初始化 (t = N) ====================
Vcell{N+1}  = allcomb(Ebat_box, [min(Ehv_min) max(Ehv_max)], Pgrid_box);
planes{N+1} = hull_to_planes(Vcell{N+1}, MERGE_TOL);

%% ======================== 4) 回溯 ============================
for t = N:-1:1
    fprintf('\n=== RO Backward step t = %d ===\n', t);
    idx_next = t+1; idx_prev = t;
    if isempty(Vcell{idx_next})
        Vcell{idx_prev} = []; planes{idx_prev} = {}; break;
    end
    
    Ebat2_box  = Ebat_box; Eh2_box = [Ehv_min(t), Ehv_max(t)]; Pgrid2_box = Pgrid_box;
    Vcell{idx_prev} = allcomb(Ebat2_box, Eh2_box, Pgrid_box);
    w_nom = w_seq(:,t);
    
    % 构建 RO 的两端极值 (Box Bounds)
    pv_nom = w_nom(1); RO_Bounds.pv = [max(0, pv_nom*(1-RO.pct_pv)), pv_nom*(1+RO.pct_pv)];
    wt_nom = w_nom(2); RO_Bounds.wt = [max(0, wt_nom*(1-RO.pct_wt)), wt_nom*(1+RO.pct_wt)];
    ld_nom = w_nom(3); RO_Bounds.ld = [ld_nom-RO.abs_ld, ld_nom+RO.abs_ld];
    ce_nom = w_nom(4); RO_Bounds.ce = [max(Cev_box(1), ce_nom-RO.abs_ce), min(Cev_box(2), ce_nom+RO.abs_ce)];
    h_nom = w_nom(5);  RO_Bounds.h  = [h_nom-RO.abs_h, h_nom+RO.abs_h];
    lev_nom = w_nom(6);RO_Bounds.lev= [max(0, lev_nom-RO.abs_lev), min(Pev_sta, lev_nom+RO.abs_lev)];
    
    planes_next_active = {};
    if ~isempty(planes{idx_next})
        box_now = [Ebat2_box; Eh2_box; Pgrid2_box];
        for p = 1:size(planes{idx_next},1)
            n = planes{idx_next}{p,1}; c = planes{idx_next}{p,2};
            if plane_active_in_box(n, c, box_now, 5), planes_next_active(end+1,:) = {n,c}; end %#ok<AGROW>
        end
    end
    
    iter = 0;
    while iter < 250
        iter = iter + 1;
        allFeasible = true;
        for v = 1:size(Vcell{idx_prev},1)
            xprev = Vcell{idx_prev}(v,:).';
            vio = dualFeas_vio_RO(t, xprev, w_nom, RO_Bounds, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, ...
                    Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_RO_CTRL, opt);
            if vio <= FEAS_TOL, continue; end
            
            [~, n, c, psl_here] = dualFeas_subgrad_RO(t, xprev, w_nom, RO_Bounds, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, ...
                    Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_RO_CTRL, opt);
            
            c = c + CUT_DEEP * max(vio, psl_here);
            Vcell{idx_prev} = cutPoly(Vcell{idx_prev}, n, c, MERGE_TOL);
            if size(Vcell{idx_prev},1) > V_CAP
                Vcell{idx_prev} = reconvexify_dir(Vcell{idx_prev}, V_CAP);
            end
            allFeasible = false; break; 
        end
        if allFeasible || size(Vcell{idx_prev},1)==0, break; end
        
        if ~allFeasible
             mx = -inf;
             for vv=1:size(Vcell{idx_prev},1)
                mx = max(mx, dualFeas_vio_RO(t, Vcell{idx_prev}(vv,:).', w_nom, RO_Bounds, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, ...
                    Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_RO_CTRL, opt));
             end
             if mx <= CUT_MIN, break; end
        end
    end
    fprintf('  End iter: %d, |V|=%d\n', iter, size(Vcell{idx_prev},1));
    if size(Vcell{idx_prev},1) >= 4
        planes{idx_prev} = hull_to_planes(Vcell{idx_prev}, MERGE_TOL);
    else
        planes{idx_prev} = {};
    end
end

%% ======================== 5) 导出 CSV =======================
rows3d = {};
for tt = 0:N
    P = planes{tt+1}; if isempty(P), continue; end
    for p = 1:size(P,1)
        n = P{p,1}; c = P{p,2}; a = -n(:).'; b = -c;          
        rows3d(end+1,:) = {tt, a(1), a(2), a(3), b}; %#ok<AGROW>
    end
end
if ~isempty(rows3d)
    T3 = cell2table(rows3d,'VariableNames',{'t','a_Ebat','a_Ehv','a_Pgrid','b'});
    writetable(T3, fullfile(scriptPath, 'RO_FOR.csv'));
end

% === [关键修复] 打包参数 ===
RODBG.w_seq = w_seq;
RODBG.RO_params = RO;

% 打包物理参数 (vpp_dispatch_roll 需要)
RODBG.params.dt = dt;
RODBG.params.eta_c = eta_c; RODBG.params.eta_d = eta_d;
RODBG.params.rho_hv = rho_hv; RODBG.params.eta_hv = eta_hv;
RODBG.params.Ebat_box = Ebat_box; RODBG.params.Eh_box = Eh_box;
RODBG.params.Pgrid_box = Pgrid_box;
RODBG.params.Pch_max = Pch_max; RODBG.params.Pdis_max = Pdis_max;
RODBG.params.Phv_max = Phv_max; RODBG.params.Pev_sta = Pev_sta;
RODBG.params.Rgrid = Rgrid;
RODBG.params.alpha_pv = alpha_pv; RODBG.params.alpha_wt = alpha_wt;

save(fullfile(scriptPath, 'RO_FOR.mat'),'RODBG','Vcell','planes','-v7');
fprintf('完成。已保存 RO_FOR.mat 和 .csv (含 params)\n');
end 

%% =========================================================================
%  RO 专用：违约度计算子函数
% =========================================================================
function vio = dualFeas_vio_RO(current_t, xprev, w_nom, B, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, planes_next, USE_RO_CTRL, opt)

    P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
    P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
    x    = sdpvar(3,1); Psl  = sdpvar(1);
    
    Ppv_nom = max(0,w_nom(1)); Pwt_nom = max(0,w_nom(2)); Ld_nom = w_nom(3);
    Ccap_nom= max(0,w_nom(4)); H_nom = w_nom(5); Lev_nom = max(0,w_nom(6));
    
    delta_H_up = B.h(2) - H_nom; delta_H_down = H_nom - B.h(1); 
    m_net_up   = (B.ld(2)-Ld_nom) + (Ppv_nom-B.pv(1)) + (Pwt_nom-B.wt(1));
    m_net_down = (Ld_nom-B.ld(1)) + (B.pv(2)-Ppv_nom) + (B.wt(2)-Pwt_nom);
    m_ce = Ccap_nom - B.ce(1); m_lev = B.lev(2) - Lev_nom;
    m_pv = alpha_pv * (Ppv_nom - B.pv(1)); m_wt = alpha_wt * (Pwt_nom - B.wt(1));

    balance = xprev(3) - Ld_nom - P_hv + (P_dis - P_ch) - P_ev + (Ppv_nom - P_cpv) + (Pwt_nom - P_cwt);
    
    F = [];
    F = [F; (x(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl];
    F = [F; (-x(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl];
    F = [F; (x(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H_nom)) <= Psl];
    F = [F; (-x(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H_nom)) <= Psl];
    F = [F; balance <= Psl; -balance <= Psl]; 
    F = [F; (x(3)-xprev(3)-Rgrid) <= Psl; (-x(3)+xprev(3)-Rgrid) <= Psl];
    F = [F; x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl];
    F = [F; x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl];
    F = [F; x(2)-Eh2_box(2) + delta_H_up <= Psl]; 
    F = [F; -x(2)+Eh2_box(1) + delta_H_down <= Psl]; 
    F = [F; P_ch - (Pch_max - m_net_down) <= Psl];
    F = [F; P_dis - (Pdis_max - m_net_up) <= Psl];
    F = [F; -P_ch<=Psl; -P_dis<=Psl; -P_hv<=Psl; P_hv-Phv_max<=Psl];
    F = [F; -P_ev<=Psl; P_ev-Pev_sta<=Psl; -P_cpv<=Psl; -P_cwt<=Psl];
    F = [F; -u<=Psl; u-1<=Psl; Psl>=0; P_ch-u*Pch_max<=Psl; P_dis-(1-u)*Pdis_max<=Psl];
    
    if USE_RO_CTRL
        F = [F; P_ev - (Ccap_nom - m_ce) <= Psl; -P_ev + (Lev_nom + m_lev) <= Psl;
                P_cpv - (alpha_pv*Ppv_nom - m_pv) <= Psl; P_cwt - (alpha_wt*Pwt_nom - m_wt) <= Psl];
    else
        F = [F; P_ev-Ccap_nom<=Psl; -P_ev+Lev_nom<=Psl; P_cpv-alpha_pv*Ppv_nom<=Psl; P_cwt-alpha_wt*Pwt_nom<=Psl];
    end
    if ~isempty(planes_next), for p=1:size(planes_next,1), F=[F; planes_next{p,1}'*x >= planes_next{p,2}]; end, end
    optimize(F,Psl,opt); vio = value(Psl);
end

function [ok,n,c,psl] = dualFeas_subgrad_RO(current_t, xprev, w_nom, B, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, planes_next, USE_RO_CTRL, opt)

    P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
    P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
    x    = sdpvar(3,1); Psl  = sdpvar(1);
    
    Ppv_nom = max(0,w_nom(1)); Pwt_nom = max(0,w_nom(2)); Ld_nom = w_nom(3);
    Ccap_nom= max(0,w_nom(4)); H_nom = w_nom(5); Lev_nom = max(0,w_nom(6));
    
    delta_H_up   = B.h(2) - H_nom; 
    delta_H_down = H_nom - B.h(1); 
    m_net_up   = (B.ld(2)-Ld_nom) + (Ppv_nom-B.pv(1)) + (Pwt_nom-B.wt(1));
    m_net_down = (Ld_nom-B.ld(1)) + (B.pv(2)-Ppv_nom) + (B.wt(2)-Pwt_nom);
    m_ce  = Ccap_nom - B.ce(1); 
    m_lev = B.lev(2) - Lev_nom;
    m_pv  = alpha_pv * (Ppv_nom - B.pv(1));
    m_wt  = alpha_wt * (Pwt_nom - B.wt(1));

    balance = xprev(3) - Ld_nom - P_hv + (P_dis - P_ch) - P_ev + (Ppv_nom - P_cpv) + (Pwt_nom - P_cwt);
    
    g_eq = [x(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d);
           -x(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d);
            x(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H_nom);
           -x(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H_nom);
            balance; -balance];
    F_eq = (g_eq <= Psl);
    g_ramp = [x(3)-xprev(3)-Rgrid; -x(3)+xprev(3)-Rgrid]; F_ramp = (g_ramp <= Psl);
    g_reach = [x(1)-xprev(1)-eta_c*Pch_max*dt;
              -x(1)+xprev(1)-(dt/eta_d)*Pdis_max;
               x(2)-rho_hv*xprev(2)-(H_nom+eta_hv*Phv_max*dt) + delta_H_up;
              -x(2)+rho_hv*xprev(2)+H_nom                     + delta_H_down];
    F_reach = (g_reach <= Psl);
    F_box = [x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl; x(2)-Eh2_box(2)<=Psl; -x(2)+Eh2_box(1)<=Psl;
             x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl];
    F_ctrl = [-P_ch<=Psl; -P_dis<=Psl;
              P_ch - (Pch_max - m_net_down) <= Psl;
              P_dis - (Pdis_max - m_net_up) <= Psl;
              -P_hv<=Psl; P_hv-Phv_max<=Psl; -P_ev<=Psl; P_ev-Pev_sta<=Psl; -P_cpv<=Psl; -P_cwt<=Psl;
              -u<=Psl; u-1<=Psl; Psl>=0; P_ch-u*Pch_max<=Psl; P_dis-(1-u)*Pdis_max<=Psl];
               
    if USE_RO_CTRL
        F_ctrl = [F_ctrl; P_ev - (Ccap_nom - m_ce) <= Psl; -P_ev + (Lev_nom + m_lev) <= Psl;
            P_cpv - (alpha_pv*Ppv_nom - m_pv) <= Psl; P_cwt - (alpha_wt*Pwt_nom - m_wt) <= Psl];
    else
        F_ctrl = [F_ctrl; P_ev-Ccap_nom<=Psl; -P_ev+Lev_nom<=Psl; P_cpv-alpha_pv*Ppv_nom<=Psl; P_cwt-alpha_wt*Pwt_nom<=Psl];
    end
    F_plane = [];
    if ~isempty(planes_next), for p=1:size(planes_next,1), F_plane=[F_plane; planes_next{p,1}'*x >= planes_next{p,2}]; end, end
    F = [F_eq; F_ramp; F_reach; F_box; F_ctrl; F_plane];
    optimize(F,Psl,opt); psl = value(Psl);
    ok = (psl <= 1e-6); if ok, n=[]; c=[]; return; end
    gamma_eq = max(value(dual(F_eq)),0); gamma_ramp = max(value(dual(F_ramp)),0); gamma_reach = max(value(dual(F_reach)),0);
    Cprev_eq = [-1 0 0; 1 0 0; 0 -rho_hv 0; 0 rho_hv 0; 0 0 1; 0 0 -1];
    Cprev_ramp = [0 0 -1; 0 0 1]; Cprev_reach= [-1 0 0; 1 0 0; 0 -rho_hv 0; 0 rho_hv 0];
    gsub = Cprev_eq.'*gamma_eq + Cprev_ramp.'*gamma_ramp + Cprev_reach.'*gamma_reach;
    n = -gsub; c = -gsub.'*xprev + psl;
end

function planes = hull_to_planes(V, MERGE_TOL)
planes = {}; if size(V,1) < 4, return; end
try K = qhull3(V); catch, return; end
ctr = mean(V,1).'; tol_c = max(1,max(abs(V),[],'all'))*MERGE_TOL;
for i=1:size(K,1)
    tri = V(K(i,:),:); e1=tri(2,:)-tri(1,:); e2=tri(3,:)-tri(1,:); n0=cross(e1,e2); nn=norm(n0);
    if nn<1e-12, continue; end
    n=(n0./nn).'; c=n.'*tri(1,:).'; if (n.'*ctr-c)<0, n=-n; c=-c; end
    merged=false;
    for j=1:size(planes,1)
        nj=planes{j,1}; cj=planes{j,2};
        if norm(n-nj)<1e-9 && abs(c-cj)<tol_c, merged=true; break; end
    end
    if ~merged, planes(end+1,:)={n,c}; end %#ok<AGROW>
end
end
function Vnew = cutPoly(V, n, c, MERGE_TOL)
if isempty(V), Vnew=V; return; end
scale=max(1,max(abs(V),[],'all')); tol=1e-9*scale; d=V*n - c;
if all(d>=-tol), Vnew=V; return; end
if all(d<= tol), Vnew=[]; return; end
V_keep = V(d>=-tol,:);
try K = qhull3(V); edges = sort([K(:,[1 2]); K(:,[1 3]); K(:,[2 3])],2); edges = unique(edges,'rows');
catch, edges = nchoosek(1:size(V,1),2); end
inters=[];
for k = 1:size(edges,1)
    i=edges(k,1); j=edges(k,2); di=d(i); dj=d(j);
    if di*dj < -tol^2, t=di/(di-dj); P=V(i,:)+t*(V(j,:)-V(i,:)); inters=[inters; P]; end
end
Vcand = uniquetol([V_keep; inters], MERGE_TOL*scale, 'ByRows', true);
if size(Vcand,1)>=4, try Kh=qhull3(Vcand); Vnew=unique(Vcand(unique(Kh),:),'rows'); catch, Vnew=Vcand; end
else, Vnew=Vcand; end
end
function K = qhull3(V)
try K=convhulln(V,{'QJ','Qx'}); catch, try K=convhulln(V); catch, K=[]; end, end
end
function keep = plane_active_in_box(n,c,box,slack_thr)
xbest=[ (n(1)>=0)*box(1,2)+(n(1)<0)*box(1,1); (n(2)>=0)*box(2,2)+(n(2)<0)*box(2,1); (n(3)>=0)*box(3,2)+(n(3)<0)*box(3,1) ];
slack = n.'*xbest - c; keep  = slack < slack_thr;
end
function V2 = reconvexify_dir(V, Kmax)
dirs=[]; B=[-1 0 1];
for a=B, for b=B, for c=B, if a==0&&b==0&&c==0, continue; end, d=[a b c]; d=d/norm(d); dirs=[dirs; d]; end, end, end
dirs=unique(round(dirs,6),'rows'); try Kh=qhull3(V); verts=unique(V(unique(Kh),:),'rows'); catch, verts=unique(V,'rows'); end
picks=zeros(0,3); for i=1:size(dirs,1), [~,idx]=max(verts*dirs(i,:)'); picks(end+1,:)=verts(idx,:); end
picks=unique(picks,'rows'); try Kh=qhull3(picks); V2=unique(picks(unique(Kh),:),'rows'); catch, V2=picks; end
if size(V2,1)>Kmax, rng(1); sel=randperm(size(V2,1),Kmax); V2=V2(sel,:); end
end
function M = allcomb(a,b,c)
[A,B,C]=ndgrid(a,b,c); M=[A(:) B(:) C(:)];
end