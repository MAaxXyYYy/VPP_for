function Experiment_WDRO_Rho_3Groups()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Experiment_WDRO_Rho_3Groups.m
%  修改：
%  1. 仅测试 3 组参数。
%  2. 范围：0.30 -> 0.45 -> 0.60 (上限)。
%  3. 核心算法逻辑保持完全一致。
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ======================== 0) 实验设置 =================
clear; clc; 

% 定义测试组：[组号, 硬约束rho, 软约束rho, 名称]
scenarios = {
    1, 0.30, 0.20, 'Group 1: Loose (\rho=0.30)';
    2, 0.45, 0.30, 'Group 2: Medium (\rho=0.45)';
    3, 0.60, 0.40, 'Group 3: Base  (\rho=0.60)';
};

num_scenarios = size(scenarios, 1);
N = 24;
results_vol = zeros(N, num_scenarios); 

fprintf('开始 WDRO 半径实验 (3组, Max Rho=0.60)...\n');

%% ======================== 1) 循环实验 =================
for k = 1:num_scenarios
    r_hard = scenarios{k,2};
    r_soft = scenarios{k,3};
    name   = scenarios{k,4};
    
    fprintf('\n>>> 正在运行 %s [Hard=%.2f, Soft=%.2f]\n', ...
             name, r_hard, r_soft);
    
    % *** 核心：调用求解函数 ***
    vol_profile = run_core_logic(r_hard, r_soft);
    
    results_vol(:, k) = vol_profile;
end

%% ======================== 2) 结果可视化 =================
figure('Name','WDRO Volume Sensitivity (3 Groups)','Position',[100 100 900 450], 'Color','w');
hold on; grid on; box on;

% 配色：三阶蓝 (浅 -> 中 -> 深)
colors = [
    0.40 0.70 0.95;  % Group 1: 浅天蓝
    0.20 0.50 0.85;  % Group 2: 正蓝色
    0.05 0.25 0.60;  % Group 3: 深海蓝 (基准)
];

hrs = 0:(N-1);
for k = 1:num_scenarios
    plot(hrs, results_vol(:,k), '-o', ...
         'LineWidth', 2.0, ...
         'Color', colors(k,:), ...
         'MarkerFaceColor', colors(k,:), ...
         'MarkerSize', 6, ...
         'DisplayName', scenarios{k,4});
end

title('Feasible Region Volume vs. WDRO Radius (Max \rho=0.6)');
xlabel('Hour'); 
ylabel('Volume (kWh^2 \cdot kW)');
legend('Location','best');
xlim([0 23]);
xticks(0:23);

% 添加辅助标记
yl = ylim;
% 标记基准线
yline(mean(results_vol(:,3)), '--', 'Color', colors(3,:), 'Alpha', 0.3, 'HandleVisibility','off');

% 保存数据
save('WDRO_Volume_3Groups.mat', 'results_vol', 'scenarios');
fprintf('\n实验完成。结果已保存至 WDRO_Volume_3Groups.mat\n');

end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                            核心逻辑函数
%             (保持不变，确保与原始逻辑 1:1 一致)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function vol_seq = run_core_logic(rho_hard_in, rho_soft_in)

rng(1); % [关键] 固定随机性

% ---------- 0) 参数定义 ----------
N    = 24;            
dt   = 1.0;           
hr   = 0:(N-1);       

% 1. PCC
Pimp_max  = 16000;    
Pexp_max  = 12000;    
Pgrid_box = [-Pexp_max, Pimp_max];
Rgrid     = 10000;    

% 2. BESS
eta_c    = 0.95; eta_d = 0.95;
Ebat_box = [500 10000];   
Pch_max  = 5000; Pdis_max = 5000;          

% 3. HVAC
rho_hv = 0.94; eta_hv = 3.50; Phv_max = 5000;       
T_ref = 30; C_th  = 6000;         
is_day   = (hr>=8 & hr<=18);    
is_even  = (hr>=19 & hr<=22);   
is_night = ~is_day & ~is_even; 
Tmin = zeros(1,N); Tmax = zeros(1,N);
Tmin(is_day)   = 24.0;  Tmax(is_day)   = 26.0;  
Tmin(is_even)  = 24.0;  Tmax(is_even)  = 28.0;  
Tmin(is_night) = 25.0;  Tmax(is_night) = 29.0;  
Ehv_min = smoothdata(C_th * (T_ref - Tmax),'movmean',3);           
Ehv_max = smoothdata(C_th * (T_ref - Tmin),'movmean',3);
Eh_box  = [ max(0, floor(min(Ehv_min)-200)), ceil(max(Ehv_max)+200) ]; 

H_seq    =  -350 * exp(-0.5*((hr-15)./3.0).^2) + ...
            +50  * exp(-0.5*((hr-6 )./2.5).^2) + ...
            -40  * exp(-0.5*((hr-19)./1.5).^2); 

% 4. EV
Cev_box   = [0 4500]; Pev_sta = 4000; Cev_floor = 1500; Cev_amp = 2500;              
shape = zeros(size(hr)); mask = (hr>=7 & hr<=22);
shape(mask) = sin( (pi/(22-7)) * (hr(mask)-7) );
boost = ones(size(hr)); boost(hr>=11 & hr<=16) = 1.15;                  
Cev_cap = min(max((Cev_floor + Cev_amp .* shape) .* boost, Cev_box(1)), Cev_box(2));
beta_ev = 0.08*ones(1,N); beta_ev(is_day)=0.42; beta_ev(is_even)=0.12;      
Lev_seq = beta_ev .* Cev_cap; 

% 5. Profiles
alpha_pv = 0.35; alpha_wt = 0.35;
pv_peak = 16500; Pv_seq  = pv_peak * exp(-0.5*((hr-12.3)/3.1).^2); Pv_seq(hr<6 | hr>19) = 0;
wt_base = 5000; Wt_seq = wt_base + 1500 * sin(2*pi*(hr-3)/24) + 1500 * exp(-0.5*((hr-21)/1.3).^2);
Wt_seq = max(Wt_seq, 2000); 
Ld_seq = 10000 + 3000 * exp(-0.5*((hr-8)./2.1).^2) + ...
         4000 * exp(-0.5*((hr-19.2)./2.3).^2) - 500 * exp(-0.5*((hr-13 )./2.0 ).^2);
w_seq = [ Pv_seq; Wt_seq; Ld_seq; Cev_cap; H_seq; Lev_seq ];

% 6. WDRO Config (注入 rho)
WD.Nsamp = 120;
WD.scale = 'mad';      
WD.rho_hard = rho_hard_in;    
WD.rho_soft = rho_soft_in;    
WD.sig_rel_pv = 0.25; WD.sig_rel_wt = 0.25; WD.sig_abs_ld = 1500;
WD.sig_abs_ce = 800;  WD.sig_abs_h  = 80;   WD.sig_abs_lev= 1000;   
WD.R = [ 1.00  0.25 -0.40  0.10  0.00;
         0.25  1.00 -0.25  0.05  0.00;
        -0.40 -0.25  1.00  0.25 -0.20;
         0.10  0.05  0.25  1.00  0.00;
         0.00  0.00 -0.20  0.00  1.00 ];
DUAL_NORM   = 'linf';   
USE_WD_CTRL = true;     

% ---------- Solver ----------
FEAS_TOL  = 5e-3; CUT_MIN = 1e-2; CUT_DEEP = 0.35; MERGE_TOL = 1e-6; V_CAP = 64;
SOLVER = 'cplex'; 
opt = sdpsettings('solver',SOLVER,'verbose',0,'cachesolvers',1);
switch SOLVER
    case 'cplex', opt.cplex.display=0; opt.cplex.timelimit=3;
    case 'gurobi', opt.gurobi.OutputFlag=0; opt.gurobi.TimeLimit=3;
end

% ---------- 容器 ----------
Vcell  = cell(N+1,1);
planes = cell(N+1,1);
vol_seq = zeros(N, 1);

% ---------- 终端集合 ----------
Vcell{N+1}  = allcomb(Ebat_box, [min(Ehv_min) max(Ehv_max)], Pgrid_box);
planes{N+1} = hull_to_planes(Vcell{N+1}, MERGE_TOL);

% ---------- 回溯 ----------
for t = N:-1:1
    idx_next = t+1; idx_prev = t;
    if isempty(Vcell{idx_next})
        vol_seq(t) = 0; continue; 
    end
    
    Ebat2_box  = Ebat_box;
    Eh2_box    = [Ehv_min(t), Ehv_max(t)];    
    Pgrid2_box = Pgrid_box;
    Vcell{idx_prev} = allcomb(Ebat2_box, Eh2_box, Pgrid_box);
    w_nom = w_seq(:,t);
    
    % WD 采样
    Pv_box=[0, max(Pv_seq)*1.2]; Wt_box=[0, max(Wt_seq)*1.2]; Ld_box=[min(Ld_seq)*0.8, max(Ld_seq)*1.2];
    Ce_box=Cev_box; H_box=[min(H_seq)-50, max(H_seq)+50]; Lev_box=[0, Pev_sta];
    
    Xi = wd_local_synth(w_nom.', WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box); 
    sc_vec  = wd_scale_from_samples(Xi, w_nom.', WD);  
    
    planes_next_active = {};
    if ~isempty(planes{idx_next})
        box_now = [Ebat2_box; Eh2_box; Pgrid2_box];
        for p = 1:size(planes{idx_next},1)
            n = planes{idx_next}{p,1}; c = planes{idx_next}{p,2};
            if plane_active_in_box(n, c, box_now, 5), planes_next_active(end+1,:) = {n,c}; end %#ok<AGROW>
        end
    end
    
    % 迭代切割
    MAX_ITER = 250; iter = 0;
    while iter < MAX_ITER
        iter = iter + 1;
        allFeasible = true;
        for v = 1:size(Vcell{idx_prev},1)
            xprev = Vcell{idx_prev}(v,:).';
            vio = dualFeas_vio_wdro(t, xprev, w_nom, sc_vec, WD, DUAL_NORM, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt);
            
            if vio <= FEAS_TOL, continue; end
            
            [~, n, c, psl_here] = dualFeas_subgrad_wdro(t, xprev, w_nom, sc_vec, WD, DUAL_NORM, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt);
            
            c = c + CUT_DEEP * max(vio, psl_here);
            Vcell{idx_prev} = cutPoly(Vcell{idx_prev}, n, c, MERGE_TOL);
            
            if size(Vcell{idx_prev},1) >= 4
                try, K = qhull3(Vcell{idx_prev}); Vcell{idx_prev} = unique(Vcell{idx_prev}(unique(K),:),'rows'); catch, end
            end
            if size(Vcell{idx_prev},1) > V_CAP
                Vcell{idx_prev} = reconvexify_dir(Vcell{idx_prev}, V_CAP);
            end
            allFeasible = false; break; 
        end
        if allFeasible || size(Vcell{idx_prev},1)==0, break; end
        
        if ~allFeasible && size(Vcell{idx_prev},1)>0
             mx = -inf;
             for vv=1:size(Vcell{idx_prev},1)
                mx = max(mx, dualFeas_vio_wdro(t, Vcell{idx_prev}(vv,:).', w_nom, sc_vec, WD, DUAL_NORM, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt));
             end
             if mx <= CUT_MIN, break; end
        end
    end
    
    if size(Vcell{idx_prev},1) >= 4
        planes{idx_prev} = hull_to_planes(Vcell{idx_prev}, MERGE_TOL);
        try
            [~, vol] = convhulln(Vcell{idx_prev}, {'QJ', 'Pp'});
            vol_seq(t) = vol;
        catch
            vol_seq(t) = 0;
        end
    else
        planes{idx_prev} = {};
        vol_seq(t) = 0;
    end
    fprintf('   t=%d |V|=%d Vol=%.2e\n', t, size(Vcell{idx_prev},1), vol_seq(t));
end
end

%% ========================= 辅助函数 (保持不变) =======================
function vio = dualFeas_vio_wdro(current_t, xprev, w, sc_vec, WD, dual_norm, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, planes_next, USE_WD_CTRL, opt)
P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
x    = sdpvar(3,1); Psl  = sdpvar(1);
Ppv = max(0,w(1)); Pwt = max(0,w(2)); Ld = w(3);
Ccap= max(0,w(4)); H = w(5); Lev = max(0,w(6));
rho_h = WD.rho_hard; rho_s = WD.rho_soft;
m_H   = wd_shrink([0 0 0 0 1 0],          sc_vec, rho_s, dual_norm);
m_ce  = wd_shrink([0 0 0 -1 0 0],         sc_vec, rho_s, dual_norm);
m_lev = wd_shrink([0 0 0 0 0 1],          sc_vec, rho_s, dual_norm);
m_pv  = wd_shrink([-alpha_pv 0 0 0 0 0],  sc_vec, rho_h, dual_norm);
m_wt  = wd_shrink([0 -alpha_wt 0 0 0 0],  sc_vec, rho_h, dual_norm);
m_bess_reserve = wd_shrink([1 1 -1 0 0 0], sc_vec, rho_h, dual_norm);
balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);
F = [];
F = [F; (x(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl];
F = [F; (-x(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl];
F = [F; (x(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H)) <= Psl];
F = [F; (-x(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H)) <= Psl];
F = [F; balance <= Psl; -balance <= Psl];
F = [F; (x(3)-xprev(3)-Rgrid) <= Psl; (-x(3)+xprev(3)-Rgrid) <= Psl];
F = [F; (x(1)-xprev(1)-eta_c*Pch_max*dt) <= Psl; (-x(1)+xprev(1)-(dt/eta_d)*Pdis_max) <= Psl];
F = [F; (x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt) + m_H) <= Psl];
F = [F; (-x(2)+rho_hv*xprev(2)+H                    - m_H) <= Psl];
F = [F; x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl; x(2)-Eh2_box(2)<=Psl; -x(2)+Eh2_box(1)<=Psl; x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl ];
F = [F; -P_ch<=Psl; -P_dis<=Psl; -P_hv<=Psl; P_hv-Phv_max<=Psl];
F = [F; P_ch - (Pch_max - m_bess_reserve) <= Psl; P_dis - (Pdis_max - m_bess_reserve) <= Psl];
F = [F; -P_ev<=Psl; P_ev-Pev_sta<=Psl; -P_cpv<=Psl; -P_cwt<=Psl];
F = [F; -u<=Psl; u-1<=Psl; Psl>=0; P_ch-u*Pch_max<=Psl; P_dis-(1-u)*Pdis_max<=Psl];
if USE_WD_CTRL
    F = [F; P_ev - Ccap <= Psl - m_ce; -P_ev + Lev <= Psl - m_lev; P_cpv - alpha_pv*Ppv <= Psl - m_pv; P_cwt - alpha_wt*Pwt <= Psl - m_wt];
else
    F = [F; P_ev-Ccap<=Psl; -P_ev+Lev<=Psl; P_cpv-alpha_pv*Ppv<=Psl; P_cwt-alpha_wt*Pwt<=Psl];
end
if ~isempty(planes_next)
    for p=1:size(planes_next,1), F=[F; planes_next{p,1}'*x >= planes_next{p,2}]; end
end
optimize(F,Psl,opt); vio = value(Psl);
end

function [ok,n,c,psl] = dualFeas_subgrad_wdro(current_t, xprev, w, sc_vec, WD, dual_norm, ...
        eta_c, eta_d, rho_hv, eta_hv, dt, Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
        alpha_pv, alpha_wt, Ebat2_box, Eh2_box, Pgrid2_box, planes_next, USE_WD_CTRL, opt)
P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
x    = sdpvar(3,1); Psl  = sdpvar(1);
Ppv = max(0,w(1)); Pwt = max(0,w(2)); Ld = w(3);
Ccap= max(0,w(4)); H = w(5); Lev = max(0,w(6));
rho_h = WD.rho_hard; rho_s = WD.rho_soft;
m_H   = wd_shrink([0 0 0 0 1 0], sc_vec, rho_s, dual_norm);
m_ce  = wd_shrink([0 0 0 -1 0 0], sc_vec, rho_s, dual_norm);
m_lev = wd_shrink([0 0 0 0 0 1], sc_vec, rho_s, dual_norm);
m_pv  = wd_shrink([-alpha_pv 0 0 0 0 0], sc_vec, rho_h, dual_norm);
m_wt  = wd_shrink([0 -alpha_wt 0 0 0 0], sc_vec, rho_h, dual_norm);
m_bess_reserve = wd_shrink([1 1 -1 0 0 0], sc_vec, rho_h, dual_norm);
balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);
g_eq = [x(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d); -x(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d);
        x(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H); -x(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H);
        balance; -balance];
g_ramp = [x(3)-xprev(3)-Rgrid; -x(3)+xprev(3)-Rgrid];
g_reach = [x(1)-xprev(1)-eta_c*Pch_max*dt; -x(1)+xprev(1)-(dt/eta_d)*Pdis_max;
           x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt) + m_H; -x(2)+rho_hv*xprev(2)+H - m_H];
F_eq = (g_eq <= Psl); F_ramp = (g_ramp <= Psl); F_reach = (g_reach <= Psl);
F_box = [x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl; x(2)-Eh2_box(2)<=Psl; -x(2)+Eh2_box(1)<=Psl; x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl];
F_ctrl = [-P_ch<=Psl; -P_dis<=Psl; P_ch - (Pch_max - m_bess_reserve) <= Psl; P_dis - (Pdis_max - m_bess_reserve) <= Psl;
          -P_hv<=Psl; P_hv-Phv_max<=Psl; -P_ev<=Psl; P_ev-Pev_sta<=Psl; -P_cpv<=Psl; -P_cwt<=Psl;
          -u<=Psl; u-1<=Psl; Psl>=0; P_ch-u*Pch_max<=Psl; P_dis-(1-u)*Pdis_max<=Psl];
if USE_WD_CTRL
    F_ctrl = [F_ctrl; P_ev - Ccap <= Psl - m_ce; -P_ev + Lev <= Psl - m_lev; P_cpv - alpha_pv*Ppv <= Psl - m_pv; P_cwt - alpha_wt*Pwt <= Psl - m_wt];
else
    F_ctrl = [F_ctrl; P_ev-Ccap<=Psl; -P_ev+Lev<=Psl; P_cpv-alpha_pv*Ppv<=Psl; P_cwt-alpha_wt*Pwt<=Psl];
end
F_plane = [];
if ~isempty(planes_next)
    for p=1:size(planes_next,1), F_plane=[F_plane; planes_next{p,1}'*x >= planes_next{p,2}]; end
end
F = [F_eq; F_ramp; F_reach; F_box; F_ctrl; F_plane];
optimize(F,Psl,opt); psl = value(Psl);
ok = (psl <= 1e-6); 
if ok, n=[]; c=[]; return; end
gamma_eq = max(value(dual(F_eq)),0); gamma_ramp = max(value(dual(F_ramp)),0); gamma_reach = max(value(dual(F_reach)),0);
Cprev_eq = [-1 0 0; 1 0 0; 0 -rho_hv 0; 0 rho_hv 0; 0 0 1; 0 0 -1];
Cprev_ramp = [0 0 -1; 0 0 1];
Cprev_reach= [-1 0 0; 1 0 0; 0 -rho_hv 0; 0 rho_hv 0];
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
    n=(n0./nn).'; c=n.'*tri(1,:).';
    if (n.'*ctr-c)<0, n=-n; c=-c; end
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
try K = qhull3(V); edges = unique(sort([K(:,[1 2]); K(:,[1 3]); K(:,[2 3])],2),'rows'); catch, edges = nchoosek(1:size(V,1),2); end
inters=[];
for k = 1:size(edges,1)
    i=edges(k,1); j=edges(k,2); di=d(i); dj=d(j);
    if di*dj < -tol^2, t=di/(di-dj); P=V(i,:)+t*(V(j,:)-V(i,:)); inters=[inters; P]; end
end
Vcand = uniquetol([V_keep; inters], MERGE_TOL*scale, 'ByRows', true);
if size(Vcand,1)>=4, try Kh=qhull3(Vcand); Vnew=unique(Vcand(unique(Kh),:),'rows'); catch, Vnew=Vcand; end; else, Vnew=Vcand; end
end

function K = qhull3(V)
try K=convhulln(V,{'QJ','Qx'}); catch, try K=convhulln(V); catch, K=[]; end, end
end

function keep = plane_active_in_box(n,c,box,slack_thr)
xbest=[ (n(1)>=0)*box(1,2)+(n(1)<0)*box(1,1); (n(2)>=0)*box(2,2)+(n(2)<0)*box(2,1); (n(3)>=0)*box(3,2)+(n(3)<0)*box(3,1) ];
keep  = (n.'*xbest - c) < slack_thr;
end

function V2 = reconvexify_dir(V, Kmax)
dirs=[]; B=[-1 0 1]; for a=B, for b=B, for c=B, if a==0&&b==0&&c==0,continue;end; d=[a b c]; dirs=[dirs; d/norm(d)]; end, end, end
try Kh=qhull3(V); verts=unique(V(unique(Kh),:),'rows'); catch, verts=unique(V,'rows'); end
picks=[]; for i=1:size(dirs,1), [~,idx]=max(verts*dirs(i,:)'); picks=[picks; verts(idx,:)]; end
V2 = unique(picks,'rows');
if size(V2,1)>Kmax, rng(1); V2=V2(randperm(size(V2,1),Kmax),:); end
end

function Xi = wd_local_synth(w_nom, WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box)
Ns = WD.Nsamp;
S = diag([max(1,w_nom(1))*WD.sig_rel_pv, max(1,w_nom(2))*WD.sig_rel_wt, WD.sig_abs_ld, WD.sig_abs_ce, WD.sig_abs_h, WD.sig_abs_lev]);
R = WD.R; if size(R,1)~=6, R = blkdiag(R, 1); end
Sigma = S * R * S.';  A = (Sigma+Sigma.')/2 + 1e-12*eye(6);
[U,pd] = chol(A,'lower'); if pd>0, U = chol(diag(max(diag(A),1e-9)),'lower'); end
Xi = min(max(w_nom(:).' + randn(Ns,6) * U.', [Pv_box(1) Wt_box(1) Ld_box(1) Ce_box(1) H_box(1) Lev_box(1)]), [Pv_box(2) Wt_box(2) Ld_box(2) Ce_box(2) H_box(2) Lev_box(2)]);
end

function sc = wd_scale_from_samples(Xi, w_nom, WD)
D = Xi - w_nom(:).';
switch lower(WD.scale), case 'mad', sc = 1.4826 * median(abs(D - median(D,1)), 1); otherwise, sc = std(D, 0, 1); end
sc = max(sc, 1e-6);
end

function m = wd_shrink(a, sc_vec, rho, dual_norm)
v = (sc_vec(:)'.*a(:)')'; m = rho * norm(v,Inf);
end

function M = allcomb(a,b,c)
[A,B,C]=ndgrid(a,b,c); M=[A(:) B(:) C(:)];
end