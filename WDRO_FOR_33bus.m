function WDRO_Guaranteed_Run()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  WDRO_Guaranteed_Run.m
%  【几何验证版 - 验证代码逻辑】
%  目的：彻底放宽物理限制，验证反向归纳算法能否生成漂亮的 3D 运行域管道。
%  修改：
%  1. [电压] V_min = 0.5 (屏蔽电压约束，排除物理不可行性)。
%  2. [负荷] Load = 1000 kW (轻载模式，保证潮流必有解)。
%  3. [显示] 保持点云显示，确保能看到结果。
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ======================== 0) 初始化 ===========================
clear; clc; rng(1);

% ---------- 基础参数 ----------
N    = 24;            
dt   = 1.0;           
hr   = 0:(N-1);       

% ---------- IEEE 33 系统 ----------
Base.S = 10000;       
Base.V = 12.66;       
Base.Z = (Base.V^2)*1000 / Base.S;

Grid = get_ieee33_data_safe(Base); 

% [极端松弛] 既然是为了看图，先彻底拿掉电压卡口
Grid.V_min = 0.5^2;  % 0.5 p.u. (实际上不可能这么低，相当于取消约束)
Grid.V_max = 1.5^2; 

Grid.S_line_max = 99999; 
Grid.Q_limit_pu = 99999 / Base.S; 

% ---------- 资源映射 ----------
Map.PCC = 1; Map.EV = 12; Map.PV = [18, 33]; Map.HVAC = [22, 25]; Map.WT = 24; Map.BESS = 30;              

% ---------- 1. PCC (Pgrid) ----------
Pimp_max  = 15000;    
Pexp_max  = 15000;    
Pgrid_box = [-Pexp_max, Pimp_max];
Rgrid     = 10000; 

% ---------- 2. BESS ----------
eta_c = 0.95; eta_d = 0.95;
Ebat_box = [500 20000];   
Pch_max  = 5000; Pdis_max = 5000;          

% ---------- 3. HVAC ----------
rho_hv = 0.98; 
eta_hv = 3.5; Phv_max = 4000;       
T_ref = 30; C_th = 5000;         
is_day = (hr>=8 & hr<=18); is_even = (hr>=19 & hr<=22); is_night = ~is_day & ~is_even; 
Tmin = zeros(1,N); Tmax = zeros(1,N);

% 宽温区 [22, 28]
Tmin(:) = 22.0; 
Tmax(:) = 28.0;

Ehv_min = C_th * (T_ref - Tmax); Ehv_max = C_th * (T_ref - Tmin);
Ehv_min = conv(Ehv_min, [1/3 1/3 1/3], 'same'); 
Ehv_max = conv(Ehv_max, [1/3 1/3 1/3], 'same');
H_seq = -350*exp(-0.5*((hr-15)/3).^2) + 50*exp(-0.5*((hr-6)/2.5).^2) - 40*exp(-0.5*((hr-19)/1.5).^2);

% ---------- 4. EV ----------
Cev_box = [0 5000]; Pev_sta = 4000;              
Cev_cap = 2000 + 1000 * sin(pi*hr/24); 
Lev_seq = 0.1 * Cev_cap; 

% ---------- 5. 序列 ----------
alpha_pv = 0.35; alpha_wt = 0.35;
pv_peak = 18000; 
Pv_seq  = pv_peak * exp(-0.5*((hr-12)/2.0).^2); Pv_seq(hr<6 | hr>19) = 0;
wt_base = 1000; 
Wt_seq = wt_base + 500 * sin(2*pi*(hr-3)/24); Wt_seq = max(Wt_seq, 0); 

% [测试模式] 全天 1000kW 恒定低负荷
Ld_seq = ones(1,N) * 1000; 

w_seq = [ Pv_seq; Wt_seq; Ld_seq; Cev_cap; H_seq; Lev_seq ];

% ---------- 6. WDRO 设置 ----------
WD.Nsamp = 10; % 极速模式
WD.scale = 'mad'; 
WD.rho_hard = 0.01; WD.rho_soft = 0.01; % 极小鲁棒半径，先跑通再说
WD.sig_rel_pv = 0.05; WD.sig_rel_wt = 0.05;  
WD.sig_abs_ld = 50;   
WD.sig_abs_ce = 50; WD.sig_abs_h = 10; WD.sig_abs_lev= 50;   
WD.R = eye(6);
DUAL_NORM = 'linf'; USE_WD_CTRL = true;     

[scriptPath, ~, ~] = fileparts(mfilename('fullpath'));
if isempty(scriptPath), scriptPath = pwd; end
fprintf('[IEEE33] Geometry Verification Mode. V_min=0.5, Load=1000kW.\n');

%% ======================== 1) 求解器设置 =============================
FEAS_TOL  = 1e-3; 
CUT_MIN   = 1e-3;
CUT_DEEP  = 0.2; % 很浅的切割
MERGE_TOL = 1e-4;
V_CAP     = 300; 
opt = sdpsettings('solver','cplex','verbose',0,'cachesolvers',1);
opt.cplex.display = 0; opt.cplex.timelimit = 3;

%% ======================== 2) 容器 ======================================
Vcell  = cell(N+1,1);
planes = cell(N+1,1);

%% ======================== 3) 终端集合 (t = N) ====================
Ebat_vec = linspace(Ebat_box(1), Ebat_box(2), 6);
Eh_vec   = linspace(min(Ehv_min), max(Ehv_max), 6);
Pgrid_vec= linspace(Pgrid_box(1), Pgrid_box(2), 6);
Vcell{N+1}  = allcomb(Ebat_vec, Eh_vec, Pgrid_vec);
planes{N+1} = hull_to_planes(Vcell{N+1}, MERGE_TOL);

%% ======================== 4) 回溯：t = N..1 ============================
for t = N:-1:1
    fprintf('\n=== Backward t = %d | Load=%.0f | PV=%.0f ===\n', t, Ld_seq(t), Pv_seq(t));
    idx_next = t+1; idx_prev = t;
    
    if isempty(Vcell{idx_next})
        fprintf('F_%d is EMPTY -> Stop.\n', t); break;
    end
    
    Ebat2_box   = Ebat_box;
    Eh_box_curr = [Ehv_min(t), Ehv_max(t)];    
    Pgrid2_box  = Pgrid_box;
    if t < N
        Eh_box_next = [Ehv_min(t+1), Ehv_max(t+1)];
    else
        Eh_box_next = [min(Ehv_min), max(Ehv_max)];
    end

    % 网格 6x6x6
    E_vec = linspace(Ebat2_box(1), Ebat2_box(2), 6);
    H_vec = linspace(Eh_box_curr(1), Eh_box_curr(2), 6);
    P_vec = unique([linspace(Pgrid2_box(1), Pgrid2_box(2), 6), 0]); 
    Vcell{idx_prev} = allcomb(E_vec, H_vec, P_vec);
    
    % [保险] 强制加入中心点
    center_pt = [mean(Ebat2_box), mean(Eh_box_curr), 0];
    Vcell{idx_prev} = [Vcell{idx_prev}; center_pt];
    
    w_nom = w_seq(:,t);
    
    Pv_box  = [0, max(Pv_seq)*1.2]; Wt_box = [0, max(Wt_seq)*1.2];
    Ld_box  = [min(Ld_seq)*0.8, max(Ld_seq)*1.2]; Ce_box = Cev_box;
    H_box   = [min(H_seq)-50, max(H_seq)+50]; Lev_box = [0, Pev_sta];
    Xi = wd_local_synth(w_nom.', WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box); 
    sc_vec  = wd_scale_from_samples(Xi, w_nom.', WD);  
    
    planes_next_active = {};
    if ~isempty(planes{idx_next})
        box_next = [Ebat2_box; Eh_box_next; Pgrid2_box];
        for p = 1:size(planes{idx_next},1)
            n = planes{idx_next}{p,1}; c = planes{idx_next}{p,2};
            if plane_active_in_box(n, c, box_next, 10) 
                planes_next_active(end+1,:) = {n,c}; 
            end 
        end
    end
    
    MAX_ITER = 60; iter = 0;
    while iter < MAX_ITER
        iter = iter + 1;
        
        allFeasible = true;
        for v = 1:size(Vcell{idx_prev},1)
            xprev = Vcell{idx_prev}(v,:).';
            
            vio = linDistFlow_vio(t, xprev, w_nom, sc_vec, WD, DUAL_NORM, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, Ebat2_box, Eh_box_next, Pgrid2_box, ...
                    planes_next_active, USE_WD_CTRL, opt, Grid, Map, Base);
            
            if vio <= FEAS_TOL, continue; end
            
            [~, n, c, psl_here] = linDistFlow_subgrad(t, xprev, w_nom, sc_vec, WD, DUAL_NORM, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, Ebat2_box, Eh_box_next, Pgrid2_box, ...
                    planes_next_active, USE_WD_CTRL, opt, Grid, Map, Base);
            
            if isempty(n), continue; end
            
            d_bad = n.'*xprev - c;
            tag = ''; 
            if abs(n(3)) > 1e-3, tag = '[GRID]'; end
            
            if abs(d_bad) > 1e-3
                fprintf('    Iter %d: Pgrid=%.0f -> Vio=%.4f %s\n', iter, xprev(3), max(vio,psl_here), tag);
            end
            
            c = c + CUT_DEEP * max(vio, psl_here);
            Vcell{idx_prev} = cutPoly(Vcell{idx_prev}, n, c, MERGE_TOL);
            
            if size(Vcell{idx_prev},1) > V_CAP
                Vcell{idx_prev} = reconvexify_dir(Vcell{idx_prev}, V_CAP);
            end
            allFeasible = false; break; 
        end
        if allFeasible || isempty(Vcell{idx_prev}), break; end
        
        if ~allFeasible
             mx = -inf;
             for vv=1:size(Vcell{idx_prev},1)
                mx = max(mx, linDistFlow_vio(t, ...
                    Vcell{idx_prev}(vv,:).', w_nom, sc_vec, WD, DUAL_NORM, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, ...
                    Ebat2_box, Eh_box_next, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt, Grid, Map, Base));
             end
             if mx <= CUT_MIN, break; end
        end
    end
    
    if size(Vcell{idx_prev},1) >= 4
        planes{idx_prev} = hull_to_planes(Vcell{idx_prev}, MERGE_TOL);
    else
        planes{idx_prev} = {};
    end
end

%% ======================== 可视化 =================
BG_FIG = [0.94 0.94 0.94]; BG_AXES = [1 1 1];
LAV = [0.72 0.70 0.96]; EDG = [0.55 0.55 0.75];       
figure('Name','IEEE33 Guaranteed Result','Position',[60 60 1400 860], 'Color', BG_FIG); 
tot = N + 1;
cols = ceil(sqrt(tot)); rows = ceil(tot/cols);
allPts = vertcat(Vcell{:}); if isempty(allPts), allPts = [0 0 0]; end
xlim_all = [min(allPts(:,1)) max(allPts(:,1))];
ylim_all = [min(allPts(:,2)) max(allPts(:,2))];
zlim_all = [min(allPts(:,3)) max(allPts(:,3))];
for tt = 0:N
    Vpoly = Vcell{tt+1};
    ax = subplot(rows, cols, tt+1); hold(ax,'on'); 
    set(ax, 'Color', BG_AXES, 'GridColor',[0 0 0], 'GridAlpha',0.15, 'LineWidth',0.6);
    grid(ax,'on'); box(ax,'on'); view(ax,135,28);
    xlabel(ax,'E_{bat}'); ylabel(ax,'E_{hv}'); zlabel(ax,'P_{grid}');
    title(ax, sprintf('t = %d (Pts:%d)', tt, size(Vpoly,1)), 'Color','k', 'FontWeight','bold');
    axis(ax,'vis3d'); axis(ax,'tight');
    xlim(ax, xlim_all); ylim(ax, ylim_all); zlim(ax, zlim_all);
    if ~isempty(Vpoly)
        plot3(ax, Vpoly(:,1), Vpoly(:,2), Vpoly(:,3), '.', 'Color', [0.8 0.2 0.2], 'MarkerSize', 8);
        try
            scale = max(1, max(abs(Vpoly),[],'all'));
            Vpoly_u = uniquetol(Vpoly, MERGE_TOL*scale, 'ByRows', true);
            if size(Vpoly_u,1) >= 4
                K = qhull3(Vpoly_u); 
                if ~isempty(K)
                    patch('Faces',K,'Vertices',Vpoly_u, 'FaceColor',LAV, 'EdgeColor',EDG, 'FaceAlpha',0.3, 'EdgeAlpha',0.5, 'Parent',ax);
                end
            end
        catch
        end
    end
end
end

%% ========================= LinDistFlow 违约度 =======================
function vio = linDistFlow_vio(current_t, xprev, w, sc_vec, WD, dual_norm, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, planes_next, USE_WD_CTRL, opt, Grid, Map, Base)

if any(~isfinite(w)), error('Input w has Inf/NaN at t=%d', current_t); end

var_P_ch=sdpvar(1); var_P_dis=sdpvar(1); var_P_hv=sdpvar(1); var_P_ev=sdpvar(1);
var_P_cpv=sdpvar(1); var_P_cwt=sdpvar(1); var_u=sdpvar(1); var_x=sdpvar(3,1); var_Psl=sdpvar(1);
var_Q_bess=sdpvar(1); var_Q_pv=sdpvar(1); 

nb=Grid.node_num; nl=size(Grid.branch,1);
var_P_br=sdpvar(nl,1); var_Q_br=sdpvar(nl,1); var_U_sq=sdpvar(nb,1);

Ppv=max(0,w(1)); Pwt=max(0,w(2)); Ld_sys=w(3);
Ccap=max(0,w(4)); H=w(5); Lev=max(0,w(6));
rho_h=WD.rho_hard; rho_s=WD.rho_soft;
m_H=wd_shrink([0 0 0 0 1 0],sc_vec,rho_s,dual_norm);
m_ce=wd_shrink([0 0 0 -1 0 0],sc_vec,rho_s,dual_norm);
m_lev=wd_shrink([0 0 0 0 0 1],sc_vec,rho_s,dual_norm);
m_pv=wd_shrink([-alpha_pv 0 0 0 0 0],sc_vec,rho_h,dual_norm);
m_wt=wd_shrink([0 -alpha_wt 0 0 0 0],sc_vec,rho_h,dual_norm);
m_bess_reserve=wd_shrink([1 1 -1 0 0 0],sc_vec,rho_h,dual_norm);

% 强制 double 计算
P_inj_const = double(-Grid.P_load_ratio * Ld_sys); 
Q_inj_const = double(-Grid.Q_load_rel   * Ld_sys); 
if any(~isfinite(P_inj_const)), P_inj_const(~isfinite(P_inj_const)) = 0; end
if any(~isfinite(Q_inj_const)), Q_inj_const(~isfinite(Q_inj_const)) = 0; end

% [核心修复] 使用 Cell 数组，并使用循环赋值
P_inj_vec = num2cell(zeros(nb,1)); 
Q_inj_vec = num2cell(zeros(nb,1)); 

if ~isempty(Map.BESS)
    for k = Map.BESS
        P_inj_vec{k} = P_inj_vec{k} + (var_P_dis - var_P_ch); 
        Q_inj_vec{k} = Q_inj_vec{k} + var_Q_bess;
    end
end
if ~isempty(Map.HVAC)
    val_HVAC = var_P_hv/length(Map.HVAC);
    for k = Map.HVAC
        P_inj_vec{k} = P_inj_vec{k} - val_HVAC;
    end
end
if ~isempty(Map.EV)
    val_EV = var_P_ev/length(Map.EV); 
    for k = Map.EV
        P_inj_vec{k} = P_inj_vec{k} - val_EV;
    end
end
if ~isempty(Map.PV)
    val_P = -var_P_cpv/length(Map.PV); 
    val_Q = var_Q_pv/length(Map.PV); 
    for k=Map.PV
        P_inj_vec{k} = P_inj_vec{k} + val_P;
        Q_inj_vec{k} = Q_inj_vec{k} + val_Q; 
    end
end
if ~isempty(Map.WT)
    for k=Map.WT
        P_inj_const(k) = P_inj_const(k) + Pwt; 
        P_inj_vec{k} = P_inj_vec{k} - var_P_cwt;
    end
end

F=[];
F=[F; (var_x(1)-xprev(1)-(eta_c*var_P_ch*dt-var_P_dis*dt/eta_d))<=var_Psl];
F=[F; (-var_x(1)+xprev(1)+(eta_c*var_P_ch*dt-var_P_dis*dt/eta_d))<=var_Psl];
F=[F; (var_x(2)-rho_hv*xprev(2)-(eta_hv*var_P_hv*dt+H))<=var_Psl];
F=[F; (-var_x(2)+rho_hv*xprev(2)+(eta_hv*var_P_hv*dt+H))<=var_Psl];
F=[F; (var_x(3)-xprev(3)-Rgrid)<=var_Psl; (-var_x(3)+xprev(3)-Rgrid)<=var_Psl];

W_vol = 1e-4; 
F=[F; var_U_sq(Grid.slack_node)==Grid.V_ref^2];
for i=1:nl
    f=Grid.branch(i,1); t_node=Grid.branch(i,2); r=Grid.branch(i,3); x_line=Grid.branch(i,4);
    F=[F; var_U_sq(t_node) == var_U_sq(f) - 2*(r*(var_P_br(i)/Base.S) + x_line*(var_Q_br(i)/Base.S))];
    Q_lim_pu = Grid.Q_limit_pu; 
    F=[F; -Q_lim_pu*Base.S <= var_Q_br(i) <= Q_lim_pu*Base.S];
end
for k=1:nb
    idx_in=find(Grid.branch(:,2)==k); idx_out=find(Grid.branch(:,1)==k);
    Pin=sum(var_P_br(idx_in)); Pout=sum(var_P_br(idx_out));
    Qin=sum(var_Q_br(idx_in)); Qout=sum(var_Q_br(idx_out));
    if k==Grid.slack_node
        F=[F; Pout==xprev(3)];
    else
        term_P = P_inj_const(k); 
        term_Q = Q_inj_const(k);
        % Cell 解包
        F=[F; (Pin-Pout+term_P+P_inj_vec{k})==0];
        F=[F; (Qin-Qout+term_Q+Q_inj_vec{k})==0];
        F=[F; Grid.V_min-var_Psl*W_vol <= var_U_sq(k) <= Grid.V_max+var_Psl*W_vol];
    end
end
F=[F; -5000 <= var_Q_bess <= 5000];
F=[F; -5000 <= var_Q_pv <= 5000];

F=[F; (var_x(1)-xprev(1)-eta_c*Pch_max*dt)<=var_Psl; (-var_x(1)+xprev(1)-(dt/eta_d)*Pdis_max)<=var_Psl];
F=[F; (var_x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt)+m_H)<=var_Psl; (-var_x(2)+rho_hv*xprev(2)+H-m_H)<=var_Psl]; 
F=[F; var_x(1)-Ebat2_box(2)<=var_Psl; -var_x(1)+Ebat2_box(1)<=var_Psl];
F=[F; var_x(2)-Eh2_box(2)<=var_Psl;   -var_x(2)+Eh2_box(1)<=var_Psl];
F=[F; var_x(3)-Pgrid2_box(2)<=var_Psl; -var_x(3)+Pgrid2_box(1)<=var_Psl];
F=[F; -var_P_ch<=var_Psl; -var_P_dis<=var_Psl; -var_P_hv<=var_Psl; var_P_hv-Phv_max<=var_Psl];
F=[F; var_P_ch-(Pch_max-m_bess_reserve)<=var_Psl; var_P_dis-(Pdis_max-m_bess_reserve)<=var_Psl];
F=[F; -var_P_ev<=var_Psl; var_P_ev-Pev_sta<=var_Psl; -var_P_cpv<=var_Psl; -var_P_cwt<=var_Psl];
F=[F; -var_u<=var_Psl; var_u-1<=var_Psl; var_Psl>=0];
F=[F; var_P_ch-var_u*Pch_max<=var_Psl; var_P_dis-(1-var_u)*Pdis_max<=var_Psl];
if USE_WD_CTRL
    F=[F; var_P_ev-Ccap<=var_Psl-m_ce; -var_P_ev+Lev<=var_Psl-m_lev;
         var_P_cpv-alpha_pv*Ppv<=var_Psl-m_pv; var_P_cwt-alpha_wt*Pwt<=var_Psl-m_wt];
else
    F=[F; var_P_ev-Ccap<=var_Psl; -var_P_ev+Lev<=var_Psl; var_P_cpv-alpha_pv*Ppv<=var_Psl; var_P_cwt-alpha_wt*Pwt<=var_Psl];
end
if ~isempty(planes_next)
    for p=1:size(planes_next,1), F=[F; planes_next{p,1}'*var_x>=planes_next{p,2}]; end
end
sol=optimize(F,var_Psl,opt);
if sol.problem==0||sol.problem==4, vio=value(var_Psl); else, vio=1e5; end
end

%% ========================= LinDistFlow 次梯度 =======================
function [ok,n,c,psl] = linDistFlow_subgrad(current_t, xprev, w, sc_vec, WD, dual_norm, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, planes_next, USE_WD_CTRL, opt, Grid, Map, Base)

if any(~isfinite(w)), error('w has Inf/NaN'); end

var_P_ch=sdpvar(1); var_P_dis=sdpvar(1); var_P_hv=sdpvar(1); var_P_ev=sdpvar(1);
var_P_cpv=sdpvar(1); var_P_cwt=sdpvar(1); var_u=sdpvar(1); var_x=sdpvar(3,1); var_Psl=sdpvar(1);
var_Q_bess=sdpvar(1); var_Q_pv=sdpvar(1);

nb=Grid.node_num; nl=size(Grid.branch,1);
var_P_br=sdpvar(nl,1); var_Q_br=sdpvar(nl,1); var_U_sq=sdpvar(nb,1);

Ppv=max(0,w(1)); Pwt=max(0,w(2)); Ld_sys=w(3);
Ccap=max(0,w(4)); H=w(5); Lev=max(0,w(6));
rho_h=WD.rho_hard; rho_s=WD.rho_soft;
m_H=wd_shrink([0 0 0 0 1 0],sc_vec,rho_s,dual_norm);
m_ce=wd_shrink([0 0 0 -1 0 0],sc_vec,rho_s,dual_norm);
m_lev=wd_shrink([0 0 0 0 0 1],sc_vec,rho_s,dual_norm);
m_pv=wd_shrink([-alpha_pv 0 0 0 0 0],sc_vec,rho_h,dual_norm);
m_wt=wd_shrink([0 -alpha_wt 0 0 0 0],sc_vec,rho_h,dual_norm);
m_bess_reserve=wd_shrink([1 1 -1 0 0 0],sc_vec,rho_h,dual_norm);

% 强制 double 计算
P_inj_const = double(-Grid.P_load_ratio * Ld_sys); 
Q_inj_const = double(-Grid.Q_load_rel   * Ld_sys); 
if any(~isfinite(P_inj_const)), P_inj_const(~isfinite(P_inj_const)) = 0; end
if any(~isfinite(Q_inj_const)), Q_inj_const(~isfinite(Q_inj_const)) = 0; end

% [核心修复] 使用 Cell 数组 + 循环
P_inj_vec = num2cell(zeros(nb,1)); 
Q_inj_vec = num2cell(zeros(nb,1)); 

if ~isempty(Map.BESS)
    for k = Map.BESS
        P_inj_vec{k} = P_inj_vec{k} + (var_P_dis - var_P_ch); 
        Q_inj_vec{k} = Q_inj_vec{k} + var_Q_bess;
    end
end
if ~isempty(Map.HVAC)
    val_HVAC = var_P_hv/length(Map.HVAC);
    for k = Map.HVAC
        P_inj_vec{k} = P_inj_vec{k} - val_HVAC;
    end
end
if ~isempty(Map.EV)
    val_EV = var_P_ev/length(Map.EV); 
    for k = Map.EV
        P_inj_vec{k} = P_inj_vec{k} - val_EV;
    end
end
if ~isempty(Map.PV)
    val_P = -var_P_cpv/length(Map.PV); 
    val_Q = var_Q_pv/length(Map.PV); 
    for k=Map.PV
        P_inj_vec{k} = P_inj_vec{k} + val_P;
        Q_inj_vec{k} = Q_inj_vec{k} + val_Q; 
    end
end
if ~isempty(Map.WT)
    for k=Map.WT
        P_inj_const(k) = P_inj_const(k) + Pwt; 
        P_inj_vec{k} = P_inj_vec{k} - var_P_cwt;
    end
end

g_eq=[var_x(1)-xprev(1)-(eta_c*var_P_ch*dt-var_P_dis*dt/eta_d); -var_x(1)+xprev(1)+(eta_c*var_P_ch*dt-var_P_dis*dt/eta_d);
       var_x(2)-rho_hv*xprev(2)-(eta_hv*var_P_hv*dt+H); -var_x(2)+rho_hv*xprev(2)+(eta_hv*var_P_hv*dt+H)];
F_eq=(g_eq<=var_Psl);
g_ramp=[var_x(3)-xprev(3)-Rgrid; -var_x(3)+xprev(3)-Rgrid];
F_ramp=(g_ramp<=var_Psl);
g_reach=[var_x(1)-xprev(1)-eta_c*Pch_max*dt; -var_x(1)+xprev(1)-(dt/eta_d)*Pdis_max;
         var_x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt)+m_H; -var_x(2)+rho_hv*xprev(2)+H-m_H];
F_reach=(g_reach<=var_Psl);
F_box=[var_x(1)-Ebat2_box(2)<=var_Psl; -var_x(1)+Ebat2_box(1)<=var_Psl; ...
       var_x(2)-Eh2_box(2)<=var_Psl;   -var_x(2)+Eh2_box(1)<=var_Psl; ...
       var_x(3)-Pgrid2_box(2)<=var_Psl; -var_x(3)+Pgrid2_box(1)<=var_Psl];
F_ctrl=[-var_P_ch<=var_Psl; -var_P_dis<=var_Psl; -var_P_hv<=var_Psl; var_P_hv-Phv_max<=var_Psl;
        var_P_ch-(Pch_max-m_bess_reserve)<=var_Psl; var_P_dis-(Pdis_max-m_bess_reserve)<=var_Psl;
        -var_P_ev<=var_Psl; var_P_ev-Pev_sta<=var_Psl; -var_P_cpv<=var_Psl; -var_P_cwt<=var_Psl;
        -var_u<=var_Psl; var_u-1<=var_Psl; var_Psl>=0;
        var_P_ch-var_u*Pch_max<=var_Psl; var_P_dis-(1-var_u)*Pdis_max<=var_Psl];
F_ctrl=[F_ctrl; -5000 <= var_Q_bess <= 5000; -5000 <= var_Q_pv <= 5000];

if USE_WD_CTRL
    F_ctrl=[F_ctrl; var_P_ev-Ccap<=var_Psl-m_ce; -var_P_ev+Lev<=var_Psl-m_lev;
            var_P_cpv-alpha_pv*Ppv<=var_Psl-m_pv; var_P_cwt-alpha_wt*Pwt<=var_Psl-m_wt];
else
    F_ctrl=[F_ctrl; var_P_ev-Ccap<=var_Psl; -var_P_ev+Lev<=var_Psl; var_P_cpv-alpha_pv*Ppv<=var_Psl; var_P_cwt-alpha_wt*Pwt<=var_Psl];
end
F_plane=[]; if ~isempty(planes_next), for p=1:size(planes_next,1), F_plane=[F_plane; planes_next{p,1}'*var_x>=planes_next{p,2}]; end; end

W_vol = 1e-4;
F_grid_eq=[var_U_sq(Grid.slack_node)==Grid.V_ref^2];
F_grid_limit=[]; F_pcc_link=[];
for i=1:nl
    f=Grid.branch(i,1); t_node=Grid.branch(i,2); r=Grid.branch(i,3); x_line=Grid.branch(i,4);
    F_grid_eq=[F_grid_eq; var_U_sq(t_node)==var_U_sq(f)-2*(r*(var_P_br(i)/Base.S)+x_line*(var_Q_br(i)/Base.S))];
    Q_lim_pu = Grid.Q_limit_pu; 
    F_grid_limit=[F_grid_limit; -Q_lim_pu*Base.S <= var_Q_br(i) <= Q_lim_pu*Base.S];
end
for k=1:nb
    idx_in=find(Grid.branch(:,2)==k); idx_out=find(Grid.branch(:,1)==k);
    Pin=sum(var_P_br(idx_in)); Pout=sum(var_P_br(idx_out));
    Qin=sum(var_Q_br(idx_in)); Qout=sum(var_Q_br(idx_out));
    if k==Grid.slack_node
        F_pcc_link=[Pout-xprev(3)==0];
    else
        term_P = P_inj_const(k); 
        term_Q = Q_inj_const(k);
        % Cell 解包
        F_grid_eq=[F_grid_eq; (Pin-Pout+term_P+P_inj_vec{k})==0];
        F_grid_eq=[F_grid_eq; (Qin-Qout+term_Q+Q_inj_vec{k})==0];
        F_grid_limit=[F_grid_limit; Grid.V_min-var_Psl*W_vol<=var_U_sq(k)<=Grid.V_max+var_Psl*W_vol];
    end
end
F=[F_eq; F_ramp; F_reach; F_box; F_ctrl; F_plane; F_grid_eq; F_grid_limit; F_pcc_link];
optimize(F,var_Psl,opt);
psl=value(var_Psl);
ok=(psl<=1e-4); if ok, n=[]; c=[]; return; end

gamma_eq=max(value(dual(F_eq)),0);
gamma_ramp=max(value(dual(F_ramp)),0);
gamma_reach=max(value(dual(F_reach)),0);
Cprev_eq=[-1 0 0; 1 0 0; 0 -rho_hv 0; 0 rho_hv 0];
Cprev_ramp=[0 0 -1; 0 0 1];
Cprev_reach=[-1 0 0; 1 0 0; 0 -rho_hv 0; 0 rho_hv 0];
gsub=Cprev_eq.'*gamma_eq+Cprev_ramp.'*gamma_ramp+Cprev_reach.'*gamma_reach;
lambda_pcc=value(dual(F_pcc_link));
gsub(3)=gsub(3)-lambda_pcc;
n=-gsub; c=-gsub.'*xprev+psl;
end

%% ========================= 辅助函数 ==========================
function Grid = get_ieee33_data_safe(Base)
P_load_pu = [0; 0.0269; 0.0242; 0.0323; 0.0161; 0.0161; 0.0538; 0.0538; 0.0161; 0.0161; 0.0121; 0.0161; 0.0161; 0.0323; 0.0161; 0.0161; 0.0161; 0.0242; 0.0242; 0.0242; 0.0242; 0.0242; 0.0242; 0.1129; 0.1129; 0.0161; 0.0161; 0.0161; 0.0323; 0.0538; 0.0403; 0.0565; 0.0161];
Q_load_pu = [0; 0.0161; 0.0108; 0.0215; 0.0081; 0.0054; 0.0269; 0.0269; 0.0054; 0.0054; 0.0081; 0.0094; 0.0094; 0.0215; 0.0027; 0.0054; 0.0054; 0.0108; 0.0108; 0.0108; 0.0108; 0.0108; 0.0134; 0.0538; 0.0538; 0.0067; 0.0067; 0.0054; 0.0188; 0.1613; 0.0188; 0.0269; 0.0108];
% 强制 Double，杜绝继承任何 sdpvar 属性
Grid.P_load_ratio = double(P_load_pu);
Grid.Q_load_rel   = double(Q_load_pu); 
Grid.Q_load_pu    = double(Q_load_pu * 10000/Base.S); 
% 简单的硬编码 Branch 数据
mpc_branch = [1 2 0.0922 0.0470; 2 3 0.4930 0.2511; 3 4 0.3660 0.1864; 4 5 0.3811 0.1941; 5 6 0.8190 0.7070; 6 7 0.1872 0.6188; 7 8 0.7114 0.2351; 8 9 1.0300 0.7400; 9 10 1.0440 0.7400; 10 11 0.1966 0.0650; 11 12 0.3744 0.1238; 12 13 1.4680 1.1550; 13 14 0.5416 0.7129; 14 15 0.5910 0.5260; 15 16 0.7463 0.5450; 16 17 1.2890 1.7210; 17 18 0.7320 0.5740; 2 19 0.1640 0.1565; 19 20 1.5042 1.3554; 20 21 0.4095 0.4784; 21 22 0.7089 0.9373; 3 23 0.4512 0.3083; 23 24 0.8980 0.7091; 24 25 0.8960 0.7011; 6 26 0.2030 0.1034; 26 27 0.2842 0.1447; 27 28 1.0590 0.9337; 28 29 0.8042 0.7006; 29 30 0.5075 0.2585; 30 31 0.9744 0.9630; 31 32 0.3105 0.3619; 32 33 0.3410 0.5302];
Grid.node_num = 33; Grid.slack_node = 1; Grid.V_ref = 1.0; 
Grid.branch = double(mpc_branch); 
Grid.branch(:,3) = Grid.branch(:,3) / Base.Z; 
Grid.branch(:,4) = Grid.branch(:,4) / Base.Z; 
end
function planes = hull_to_planes(V, MERGE_TOL)
planes = {}; if size(V,1) < 4, return; end
try K = qhull3(V); catch, return; end
ctr = mean(V,1).'; tol_c = max(1,max(abs(V),[],'all'))*MERGE_TOL;
for i=1:size(K,1)
    tri = V(K(i,:),:); e1=tri(2,:)-tri(1,:); e2=tri(3,:)-tri(1,:);
    n0=cross(e1,e2); nn=norm(n0); if nn<1e-12, continue; end
    n=(n0./nn).'; c=n.'*tri(1,:).';
    if (n.'*ctr-c)<0, n=-n; c=-c; end
    merged=false;
    for j=1:size(planes,1)
        nj=planes{j,1}; cj=planes{j,2};
        if norm(n-nj)<1e-9 && abs(c-cj)<tol_c, merged=true; break; end
    end
    if ~merged, planes(end+1,:)={n,c}; end 
end
end
function Vnew = cutPoly(V, n, c, MERGE_TOL)
if isempty(V), Vnew=V; return; end
scale=max(1,max(abs(V),[],'all')); tol=1e-9*scale;
d=V*n - c;
if all(d>=-tol), Vnew=V; return; end
if all(d<= tol), Vnew=[]; return; end
V_keep = V(d>=-tol,:);
try K = qhull3(V); edges = sort([K(:,[1 2]); K(:,[1 3]); K(:,[2 3])],2); edges = unique(edges,'rows'); catch, edges = nchoosek(1:size(V,1),2); end
inters=[];
for k = 1:size(edges,1)
    i=edges(k,1); j=edges(k,2); di=d(i); dj=d(j);
    if di*dj < -tol^2, t=di/(di-dj); P=V(i,:)+t*(V(j,:)-V(i,:)); inters=[inters; P]; end
end
Vcand = uniquetol([V_keep; inters], MERGE_TOL*scale, 'ByRows', true);
if size(Vcand,1)>=4, try Kh=qhull3(Vcand); Vnew=unique(Vcand(unique(Kh),:),'rows'); catch, Vnew=Vcand; end; else, Vnew=Vcand; end
end
function E = planar_boundary_edges(V, K)
if nargin<3, tol_n=1e-9; end
if nargin<4, tol_c=1e-8*max(1,max(abs(V),[],'all')); end
ctr=mean(V,1).'; F=size(K,1); n_list=zeros(F,3); c_list=zeros(F,1); valid=true(F,1);
for i=1:F
    tri=V(K(i,:),:); e1=tri(2,:)-tri(1,:); e2=tri(3,:)-tri(1,:);
    n=cross(e1,e2); nn=norm(n); if nn<1e-12, valid(i)=false; continue; end
    n=(n./nn).'; c=n.'*tri(1,:).';
    if (n.'*ctr-c)<0, n=-n; c=-c; end
    n_list(i,:)=n.'; c_list(i)=c;
end
K=K(valid,:); n_list=n_list(valid,:); c_list=c_list(valid);
clusters={}; n_ref=[]; c_ref=[];
for i=1:size(K,1)
    n=n_list(i,:).'; c=c_list(i); assigned=false;
    for g=1:numel(clusters)
        if norm(n-n_ref(:,g))<1e-9 && abs(c-c_ref(g))<1e-8*max(abs(c),1), clusters{g}(end+1)=i; assigned=true; break; end
    end
    if ~assigned, clusters{end+1}=i; n_ref(:,end+1)=n; c_ref(end+1)=c; end
end
E_all=[];
for g=1:numel(clusters)
    Kg=K(clusters{g},:); edges_g=sort([Kg(:,[1 2]);Kg(:,[1 3]);Kg(:,[2 3])],2);
    [edges_u,~,ic]=unique(edges_g,'rows','stable'); cnt=accumarray(ic,1);
    boundary=edges_u(cnt==1,:); E_all=[E_all; boundary]; 
end
if isempty(E_all), E=zeros(0,2); else, E=unique(E_all,'rows'); end
end
function K = qhull3(V)
try K=convhulln(V,{'QJ','Qx'}); catch, try K=convhulln(V); catch, K=[]; end, end
end
function keep = plane_active_in_box(n,c,box,slack_thr)
xbest=[ (n(1)>=0)*box(1,2)+(n(1)<0)*box(1,1); (n(2)>=0)*box(2,2)+(n(2)<0)*box(2,1); (n(3)>=0)*box(3,2)+(n(3)<0)*box(3,1) ];
slack = n.'*xbest - c; keep  = slack < slack_thr;
end
function V2 = reconvexify_dir(V, Kmax)
dirs=[]; B=[-1 0 1]; for a=B, for b=B, for c=B, if a==0&&b==0&&c==0,continue;end, d=[a b c]; dirs=[dirs; d/norm(d)]; end, end, end
dirs=unique(round(dirs,6),'rows'); try Kh=qhull3(V); verts=unique(V(unique(Kh),:),'rows'); catch, verts=unique(V,'rows'); end
picks=zeros(0,3); for i=1:size(dirs,1), [~,idx]=max(verts*dirs(i,:)'); picks(end+1,:)=verts(idx,:); end
picks=unique(picks,'rows'); try Kh=qhull3(picks); V2=unique(picks(unique(Kh),:),'rows'); catch, V2=picks; end
if size(V2,1)>Kmax, rng(1); sel=randperm(size(V2,1),Kmax); V2=V2(sel,:); end
end
function Xi = wd_local_synth(w_nom, WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box)
Ns = WD.Nsamp;
S = diag([max(1, w_nom(1))*WD.sig_rel_pv, max(1, w_nom(2))*WD.sig_rel_wt, WD.sig_abs_ld, WD.sig_abs_ce, WD.sig_abs_h, WD.sig_abs_lev]);
R = WD.R; if size(R,1)~=6, R = blkdiag(R, 1); end
Sigma = S * R * S.'; A = (Sigma+Sigma.')/2 + 1e-12*eye(6);
[U,pd] = chol(A,'lower'); if pd>0, U = chol(diag(max(diag(A),1e-9)),'lower'); end
Z = randn(Ns,6) * U.'; Xi = w_nom(:).' + Z;
boxes = [Pv_box; Wt_box; Ld_box; Ce_box; H_box; Lev_box];
for k=1:6, Xi(:,k) = min(max(Xi(:,k), boxes(k,1)), boxes(k,2)); end
end
function sc = wd_scale_from_samples(Xi, w_nom, WD)
D = Xi - w_nom(:).';
if strcmpi(WD.scale,'mad'), c=1.4826; med=median(D,1); sc=c*median(abs(D-med),1); else, sc=std(D,0,1); end
sc = max(sc, 1e-6);
end
function m = wd_shrink(a, sc_vec, rho, dual_norm)
v = (sc_vec(:)'.*a(:)')'; if strcmpi(dual_norm,'l2'), m=rho*norm(v,2); else, m=rho*norm(v,Inf); end
end
function M = allcomb(a,b,c)
[A,B,C]=ndgrid(a,b,c); M=[A(:) B(:) C(:)];
end