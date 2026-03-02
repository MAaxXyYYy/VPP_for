function region_reservation_WDRO_Switchable()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  region_reservation_WDRO_Switchable.m
%  修复说明 (V3):
%  1. [恢复] 找回了被遗漏的命令行“收敛总结”输出 (Converged at t=...)。
%  2. [保持] params 结构体打包 (修复 vpp_dispatch_roll 报错)。
%  3. [保持] CSV 索引对齐修正 (t=1..N)。
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ======================== [用户控制区] ========================
% [开关] true = 开启双范数自适应; false = 原始单范数模式
ENABLE_INNOVATION = true; 
% ENABLE_INNOVATION = false; 

%% ======================== 0) 参数与日序列 =================
clearvars -except ENABLE_INNOVATION; 
clc; rng(1);
global DEBUG_T_PRINTED; 

if ENABLE_INNOVATION
    fprintf('>>> 当前模式：【双范数 + 自适应收缩】(Dual-Norm + Adaptive)\n');
else
    fprintf('>>> 当前模式：【原始版】(Original Fixed Single-Norm)\n');
end

% ---------- 基本参数 ----------
N    = 24;            
dt   = 1.0;           
hr   = 0:(N-1);       

% ---------- 1. PCC (20MW) ----------
Pimp_max  = 16000;    
Pexp_max  = 14000;    
Pgrid_box = [-Pexp_max, Pimp_max];
Rgrid     = 10000;    

% ---------- 2. BESS (5MW/10MWh) ----------
eta_c    = 0.95;
eta_d    = 0.95;
Ebat_box = [500 20000];   
Pch_max  = 5000;          
Pdis_max = 5000;          

% ---------- 3. HVAC ----------
rho_hv = 0.94;        
eta_hv = 3.50;
Phv_max = 5000;       
T_ref = 30;           
C_th  = 6000;         
is_day   = (hr>=8 & hr<=18);    
is_even  = (hr>=19 & hr<=22);   
is_night = ~is_day & ~is_even; 

Tmin = zeros(1,N); Tmax = zeros(1,N);
Tmin(is_day)   = 24.0;  Tmax(is_day)   = 26.0;  
Tmin(is_even)  = 24.0;  Tmax(is_even)  = 28.0;  
Tmin(is_night) = 25.0;  Tmax(is_night) = 29.0;  
Ehv_min = C_th * (T_ref - Tmax);           
Ehv_max = C_th * (T_ref - Tmin);
Ehv_min = smoothdata(Ehv_min,'movmean',3);
Ehv_max = smoothdata(Ehv_max,'movmean',3);
Eh_box  = [ max(0, floor(min(Ehv_min)-200)), ceil(max(Ehv_max)+200) ]; 

H_day    =  -350 * exp(-0.5*((hr-15)./3.0).^2);
H_morn   =  +50  * exp(-0.5*((hr-6 )./2.5).^2);
H_tail   =  -40  * exp(-0.5*((hr-19)./1.5).^2); 
H_seq    = H_morn + H_day + H_tail;

% ---------- 4. EV ----------
Cev_box   = [0 4500];          
Pev_sta   = 4000;              
Cev_floor = 1500;              
Cev_amp   = 2500;              
shape = zeros(size(hr)); mask = (hr>=7 & hr<=22);
shape(mask) = sin( (pi/(22-7)) * (hr(mask)-7) );
boost = ones(size(hr));
boost(hr>=11 & hr<=16) = 1.15;                  
Cev_cap = (Cev_floor + Cev_amp .* shape) .* boost;   
Cev_cap = min(max(Cev_cap, Cev_box(1)), Cev_box(2));
beta_ev = 0.08*ones(1,N);     
beta_ev(is_day)  = 0.42;      
beta_ev(is_even) = 0.12;      
Lev_seq = beta_ev .* Cev_cap; 

% ---------- 5. PV/WT/Load ----------
alpha_pv = 0.35;
alpha_wt = 0.35;
pv_peak = 16500;  mu = 12.3; sig = 3.1;
Pv_seq  = pv_peak * exp(-0.5*((hr-mu)/sig).^2);
Pv_seq(hr<6 | hr>19) = 0;
wt_base = 5000; wt_amp = 1500;
Wt_seq = wt_base + wt_amp * sin(2*pi*(hr-3)/24);
Wt_seq = Wt_seq + 1500 * exp(-0.5*((hr-21)/1.3).^2);
Wt_seq = max(Wt_seq, 2000); 
ld_base = 7500;
ld_morn_amp = 3000;  ld_morn_mu = 8;    ld_morn_sig = 2.1;
ld_even_amp = 4000;  ld_even_mu = 19.2; ld_even_sig = 2.3;
ld_mid_val  = -500;  ld_mid_mu  = 13;   ld_mid_sig  = 2.0;
Ld_seq = ld_base ...
       + ld_morn_amp * exp(-0.5*((hr-ld_morn_mu)./ld_morn_sig).^2) ...
       + ld_even_amp * exp(-0.5*((hr-ld_even_mu)./ld_even_sig).^2) ...
       + ld_mid_val  * exp(-0.5*((hr-ld_mid_mu )./ld_mid_sig ).^2);

% ---------- 6. WDRO 参数 ----------
WD.Nsamp = 120;
WD.scale = 'mad';      
WD.rho_inf_base = 0.75;    
WD.rho_1_base   = 2.50;    
WD.rho_soft_base = 0.525;  
WD.rho_min_scale   = 0.6;  
WD.rho_max_scale   = 1.4;  
WD.sensitivity     = 2.0;  
WD.vol_threshold   = 0.12; 
WD.sig_rel_pv = 0.15;  
WD.sig_rel_wt = 0.15;  
WD.sig_abs_ld = 500 ;  
WD.sig_abs_ce = 800;   
WD.sig_abs_h  = 80;    
WD.sig_abs_lev= 1000;   
WD.R = [ 1.00  0.25 -0.40  0.10  0.00;
         0.25  1.00 -0.25  0.05  0.00;
        -0.40 -0.25  1.00  0.25 -0.20;
         0.10  0.05  0.25  1.00  0.00;
         0.00  0.00 -0.20  0.00  1.00 ];

if ENABLE_INNOVATION
    DUAL_NORM_MODE = 'combined'; 
else
    DUAL_NORM_MODE = 'linf';     
end
USE_WD_CTRL = true;     

w_seq = [ Pv_seq; Wt_seq; Ld_seq; Cev_cap; H_seq; Lev_seq ];
[scriptPath, ~, ~] = fileparts(mfilename('fullpath'));
if isempty(scriptPath), scriptPath = pwd; end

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
WDDBG.eps = nan(6,N);     
WDDBG.sc  = nan(6,N);      
WDDBG.Xi  = cell(1,N);
WDDBG.rho_profile = nan(1,N); 
WDDBG.vol_idx     = nan(1,N); 

%% ======================== 3) 终端集合初始化 (t = N) ====================
Vcell{N+1}  = allcomb(Ebat_box, [min(Ehv_min) max(Ehv_max)], Pgrid_box);
planes{N+1} = hull_to_planes(Vcell{N+1}, MERGE_TOL);

%% ======================== 4) 回溯：t = N..1 ============================
DEBUG_T_PRINTED = containers.Map('KeyType','double','ValueType','logical');

for t = N:-1:1
    fprintf('\n================  Backward step t = %d  ================\n', t);
    idx_next = t+1;
    idx_prev = t; 
    if isempty(Vcell{idx_next})
        for tau = 1:idx_prev, Vcell{tau} = []; planes{tau} = {}; end
        break;
    end
    
    Ebat2_box  = Ebat_box;
    Eh2_box    = [Ehv_min(t), Ehv_max(t)];    
    Pgrid2_box = Pgrid_box;
    Vcell{idx_prev} = allcomb(Ebat2_box, Eh2_box, Pgrid_box);
    
    w_nom = w_seq(:,t);
    
    Pv_box  = [0, max(Pv_seq)*1.2];
    Wt_box  = [0, max(Wt_seq)*1.2];
    Ld_box  = [min(Ld_seq)*0.8, max(Ld_seq)*1.2];
    Ce_box  = Cev_box;
    H_box   = [min(H_seq)-50, max(H_seq)+50];
    Lev_box = [0, Pev_sta];
    
    Xi = wd_local_synth(w_nom.', WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box); 
    sc_vec  = wd_scale_from_samples(Xi, w_nom.', WD);  
    
    if ENABLE_INNOVATION
        rel_var = sc_vec ./ (abs(w_nom.') + 100); 
        vol_idx_t = 0.45*rel_var(1) + 0.45*rel_var(2) + 0.1*rel_var(3);
        WDDBG.vol_idx(t) = vol_idx_t;
        scale_factor = WD.rho_min_scale + (WD.rho_max_scale - WD.rho_min_scale) * ...
                       (1 ./ (1 + exp(-WD.sensitivity * (vol_idx_t - WD.vol_threshold) * 10)));
        rho_inf_t  = WD.rho_inf_base * scale_factor;
        rho_soft_t = WD.rho_soft_base* scale_factor;
        rho_1_t    = WD.rho_1_base   * scale_factor;
    else
        rho_inf_t  = WD.rho_inf_base; 
        rho_soft_t = WD.rho_soft_base; 
        rho_1_t    = 1e6; 
        WDDBG.vol_idx(t) = 0; 
    end
    
    WDDBG.rho_profile(t) = rho_inf_t;
    WD_t = WD;
    WD_t.rho_inf_t  = rho_inf_t;
    WD_t.rho_soft_t = rho_soft_t;
    WD_t.rho_1_t    = rho_1_t;
    
    WDDBG.eps(:,t) = rho_inf_t * sc_vec; 
    WDDBG.sc(:,t)  = sc_vec(:);
    WDDBG.Xi{t}    = Xi;
    
    planes_next_active = {};
    if ~isempty(planes{idx_next})
        box_now = [Ebat2_box; Eh2_box; Pgrid2_box];
        for p = 1:size(planes{idx_next},1)
            n = planes{idx_next}{p,1}; c = planes{idx_next}{p,2};
            if plane_active_in_box(n, c, box_now, 5), planes_next_active(end+1,:) = {n,c}; end %#ok<AGROW>
        end
    end
    
    MAX_ITER = 50; iter = 0;
    while iter < MAX_ITER
        iter = iter + 1;
        fprintf('-- iter %-3d  |V|=%d\n', iter, size(Vcell{idx_prev},1));
        allFeasible = true;
        for v = 1:size(Vcell{idx_prev},1)
            xprev = Vcell{idx_prev}(v,:).';
            vio = dualFeas_vio_wdro(t, ...
                    xprev, w_nom, sc_vec, WD_t, DUAL_NORM_MODE, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, ...
                    Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt);
            
            if vio <= FEAS_TOL, continue; end
            
            [~, n, c, psl_here] = dualFeas_subgrad_wdro(t, ...
                    xprev, w_nom, sc_vec, WD_t, DUAL_NORM_MODE, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, ...
                    Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt);
            
            d_bad = n.'*xprev - c;
            fprintf('    ✘ v=%-3d xprev=%s  worst Psl=%.4g  (d_bad=%.4g)\n', ...
                     v, mat2str(xprev.',5), max(vio,psl_here), d_bad);
            
            c = c + CUT_DEEP * max(vio, psl_here);
            Vcell{idx_prev} = cutPoly(Vcell{idx_prev}, n, c, MERGE_TOL);
            
            if size(Vcell{idx_prev},1) >= 4
                try, K = qhull3(Vcell{idx_prev}); Vcell{idx_prev} = unique(Vcell{idx_prev}(unique(K),:),'rows'); catch, end
            end
            if size(Vcell{idx_prev},1) > V_CAP
                Vcell{idx_prev} = reconvexify_dir(Vcell{idx_prev}, V_CAP);
            end
            allFeasible = false;
            break; 
        end
        drawnow limitrate nocallbacks; pause(0);
        if allFeasible || size(Vcell{idx_prev},1)==0, break; end
        
        if ~allFeasible && size(Vcell{idx_prev},1)>0
             mx = -inf;
             for vv=1:size(Vcell{idx_prev},1)
                mx = max(mx, dualFeas_vio_wdro(t, ...
                    Vcell{idx_prev}(vv,:).', w_nom, sc_vec, WD_t, DUAL_NORM_MODE, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, ...
                    Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt));
             end
             if mx <= CUT_MIN, break; end
        end
    end
    
    if size(Vcell{idx_prev},1) >= 4
        planes{idx_prev} = hull_to_planes(Vcell{idx_prev}, MERGE_TOL);
    else
        planes{idx_prev} = {};
    end
    
    % [恢复] 之前遗漏的收敛信息输出语句
    fprintf('Converged at t=%d: |V|=%d, Rho_inf=%.3f, Rho_1=%.3f (Flag=%d)\n', ...
            t, size(Vcell{idx_prev},1), rho_inf_t, rho_1_t, ENABLE_INNOVATION);
end

%% ======================== 5) 导出 CSV ==================================
rows3d = {};
for tt = 1:N
    P = planes{tt}; 
    if isempty(P), continue; end
    for p = 1:size(P,1)
        n = P{p,1}; c = P{p,2};
        a = -n(:).';  b = -c;          
        rows3d(end+1,:) = {tt, a(1), a(2), a(3), b}; %#ok<AGROW>
    end
end
if ~isempty(rows3d)
    fname = 'WDRO_FOR.csv';
    T3 = cell2table(rows3d,'VariableNames',{'t','a_Ebat','a_Ehv','a_Pgrid','b'});
    writetable(T3, fullfile(scriptPath, fname));
    fprintf('CSV Saved: %s (Indexed 1 to %d)\n', fname, N);
end

%% ======================== 6) 可视化 =================
BG_FIG  = [0.94 0.94 0.94];   
BG_AXES = [1.00 1.00 1.00];   
LAV     = [0.72 0.70 0.96];   
EDG     = [0.40 0.40 0.65];   

figName = sprintf('Feasible Regions (Innovation=%d)', ENABLE_INNOVATION);
figure('Name',figName,'Position',[60 60 1400 860], 'Color', BG_FIG); 
tot = N; cols = ceil(sqrt(tot)); rows = ceil(tot/cols);
allPts = vertcat(Vcell{:}); if isempty(allPts), allPts = [0 0 0]; end
xlim_all = [min(allPts(:,1)) max(allPts(:,1))];
ylim_all = [min(allPts(:,2)) max(allPts(:,2))];
zlim_all = [min(allPts(:,3)) max(allPts(:,3))];

for tt = 0:(N-1)
    Vpoly = Vcell{tt+1}; 
    ax = subplot(rows, cols, tt+1); hold(ax,'on'); 
    set(ax, 'Color', BG_AXES, 'GridColor', [0 0 0], 'GridAlpha', 0.15);
    grid(ax,'on'); box(ax,'on'); view(ax,135,28);
    title(ax, sprintf('t=%d (\\rho_{\\infty}=%.2f)', tt+1, WDDBG.rho_profile(tt+1)), ...
          'Color','k', 'FontWeight','bold');
    axis(ax,'vis3d'); axis(ax,'tight');
    xlim(ax, xlim_all); ylim(ax, ylim_all); zlim(ax, zlim_all);
    
    if isempty(Vpoly)
        text(ax, 0.5, 0.5, 0.5, '∅', 'Units','normalized','FontSize',14, 'HorizontalAlignment','center');
        continue;
    end
    
    scale = max(1, max(abs(Vpoly),[],'all'));
    Vpoly = uniquetol(Vpoly, MERGE_TOL*scale, 'ByRows', true);
    
    if size(Vpoly,1) >= 4
        try, K = qhull3(Vpoly); catch, K = []; end
    else, K = []; end
    
    if ~isempty(K)
        patch('Faces',K, 'Vertices',Vpoly, 'FaceColor', LAV, 'EdgeColor', 'none', 'FaceAlpha', 0.50, 'Parent', ax);
        Eedges = planar_boundary_edges(Vpoly, K, 1e-2, 5e-3*scale);
        for e = 1:size(Eedges,1)
            idx = Eedges(e,:);
            plot3(ax, Vpoly(idx,1), Vpoly(idx,2), Vpoly(idx,3), '-', 'Color', EDG, 'LineWidth', 0.6, 'HandleVisibility','off');
        end
    end
end

%% ======================== 7) 数据保存 (核心修复) =================
WDDBG.params.dt = dt;
WDDBG.params.eta_c = eta_c; WDDBG.params.eta_d = eta_d;
WDDBG.params.rho_hv = rho_hv; WDDBG.params.eta_hv = eta_hv;
WDDBG.params.Ebat_box = Ebat_box; WDDBG.params.Eh_box = Eh_box;
WDDBG.params.Pgrid_box = Pgrid_box;
WDDBG.params.Pch_max = Pch_max; WDDBG.params.Pdis_max = Pdis_max;
WDDBG.params.Phv_max = Phv_max; WDDBG.params.Pev_sta = Pev_sta;
WDDBG.params.Rgrid = Rgrid;
WDDBG.params.alpha_pv = alpha_pv; WDDBG.params.alpha_wt = alpha_wt;

WDDBG.w_seq = w_seq; 

output_mat_name = 'WDRO_FOR.mat';
save(fullfile(scriptPath, output_mat_name),'WDDBG','Vcell','planes','ENABLE_INNOVATION','-v7');
fprintf('Data Saved: %s (With Params)\n', output_mat_name);
end

% ===================== 核心函数与工具函数 =====================
function m = wd_shrink(a, sc_vec, WD_t, mode, type)
    v = (sc_vec(:)'.*a(:)')'; 
    if strcmpi(type, 'soft'), rho_local = WD_t.rho_soft_t; else, rho_local = WD_t.rho_inf_t; end
    if strcmpi(mode, 'combined')
        rho_1 = WD_t.rho_1_t; v_abs = abs(v); [v_sorted, ~] = sort(v_abs, 'descend'); 
        penalty = 0; budget = rho_1;
        for k = 1:length(v_sorted)
            if budget <= 1e-9, break; end
            alloc = min(budget, rho_local); penalty = penalty + alloc * v_sorted(k); budget = budget - alloc;
        end
        m = penalty;
    elseif strcmpi(mode, 'l2'), m = rho_local * norm(v, 2);
    else, m = rho_local * norm(v, Inf); end
end

function vio = dualFeas_vio_wdro(current_t, xprev, w, sc_vec, WD_t, DUAL_NORM, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, planes_next, USE_WD_CTRL, opt)
    P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
    P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
    x    = sdpvar(3,1); Psl  = sdpvar(1);
    Ppv = max(0,w(1)); Pwt = max(0,w(2)); Ld = w(3); Ccap= max(0,w(4)); H = w(5); Lev = max(0,w(6));
    m_H   = wd_shrink([0 0 0 0 1 0],          sc_vec, WD_t, DUAL_NORM, 'soft');
    m_ce  = wd_shrink([0 0 0 -1 0 0],         sc_vec, WD_t, DUAL_NORM, 'soft');
    m_lev = wd_shrink([0 0 0 0 0 1],          sc_vec, WD_t, DUAL_NORM, 'soft');
    m_pv  = wd_shrink([-alpha_pv 0 0 0 0 0],  sc_vec, WD_t, DUAL_NORM, 'hard');
    m_wt  = wd_shrink([0 -alpha_wt 0 0 0 0],  sc_vec, WD_t, DUAL_NORM, 'hard');
    m_bess_reserve = wd_shrink([1 1 -1 0 0 0], sc_vec, WD_t, DUAL_NORM, 'hard');
    balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);
    F = [(x(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;
         (-x(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;
         (x(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H)) <= Psl;
         (-x(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H)) <= Psl;
         balance <= Psl; -balance <= Psl;
         (x(3)-xprev(3)-Rgrid) <= Psl; (-x(3)+xprev(3)-Rgrid) <= Psl;
         (x(1)-xprev(1)-eta_c*Pch_max*dt) <= Psl; (-x(1)+xprev(1)-(dt/eta_d)*Pdis_max) <= Psl;
         (x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt) + m_H) <= Psl;
         (-x(2)+rho_hv*xprev(2)+H                    - m_H) <= Psl;
         x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl;
         x(2)-Eh2_box(2)<=Psl;   -x(2)+Eh2_box(1)<=Psl;
         x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl;
         -P_ch<=Psl; -P_dis<=Psl; -P_hv<=Psl; P_hv-Phv_max<=Psl;
         P_ch - (Pch_max - m_bess_reserve) <= Psl; P_dis - (Pdis_max - m_bess_reserve) <= Psl;
         -P_ev<=Psl; P_ev-Pev_sta<=Psl; -P_cpv<=Psl; -P_cwt<=Psl;
         -u<=Psl; u-1<=Psl; Psl>=0; P_ch-u*Pch_max<=Psl; P_dis-(1-u)*Pdis_max<=Psl];
    if USE_WD_CTRL
        F = [F; P_ev - Ccap <= Psl - m_ce; -P_ev + Lev <= Psl - m_lev;
                P_cpv - alpha_pv*Ppv <= Psl - m_pv; P_cwt - alpha_wt*Pwt <= Psl - m_wt];
    else
        F = [F; P_ev-Ccap<=Psl; -P_ev+Lev<=Psl; P_cpv-alpha_pv*Ppv<=Psl; P_cwt-alpha_wt*Pwt<=Psl];
    end
    if ~isempty(planes_next)
        for p=1:size(planes_next,1), F=[F; planes_next{p,1}'*x >= planes_next{p,2}]; end
    end
    optimize(F,Psl,opt); vio = value(Psl);
end

function [ok,n,c,psl] = dualFeas_subgrad_wdro(current_t, xprev, w, sc_vec, WD_t, DUAL_NORM, ...
        eta_c, eta_d, rho_hv, eta_hv, dt, Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, alpha_pv, alpha_wt, ...
        Ebat2_box, Eh2_box, Pgrid2_box, planes_next, USE_WD_CTRL, opt)
    P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
    P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
    x    = sdpvar(3,1); Psl  = sdpvar(1);
    Ppv = max(0,w(1)); Pwt = max(0,w(2)); Ld = w(3); Ccap= max(0,w(4)); H = w(5); Lev = max(0,w(6));
    m_H   = wd_shrink([0 0 0 0 1 0],          sc_vec, WD_t, DUAL_NORM, 'soft');
    m_ce  = wd_shrink([0 0 0 -1 0 0],         sc_vec, WD_t, DUAL_NORM, 'soft');
    m_lev = wd_shrink([0 0 0 0 0 1],          sc_vec, WD_t, DUAL_NORM, 'soft');
    m_pv  = wd_shrink([-alpha_pv 0 0 0 0 0],  sc_vec, WD_t, DUAL_NORM, 'hard');
    m_wt  = wd_shrink([0 -alpha_wt 0 0 0 0],  sc_vec, WD_t, DUAL_NORM, 'hard');
    m_bess_reserve = wd_shrink([1 1 -1 0 0 0], sc_vec, WD_t, DUAL_NORM, 'hard');
    balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);
    g_eq = [x(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d); -x(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d);
            x(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H); -x(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H);
            balance; -balance];
    F_eq = (g_eq <= Psl);
    g_ramp = [x(3)-xprev(3)-Rgrid; -x(3)+xprev(3)-Rgrid];
    F_ramp = (g_ramp <= Psl);
    g_reach = [x(1)-xprev(1)-eta_c*Pch_max*dt; -x(1)+xprev(1)-(dt/eta_d)*Pdis_max;
               x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt) + m_H; -x(2)+rho_hv*xprev(2)+H - m_H];
    F_reach = (g_reach <= Psl);
    F_box = [x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl; x(2)-Eh2_box(2)<=Psl; -x(2)+Eh2_box(1)<=Psl;
             x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl];
    F_ctrl = [-P_ch<=Psl; -P_dis<=Psl; P_ch - (Pch_max - m_bess_reserve) <= Psl; P_dis - (Pdis_max - m_bess_reserve) <= Psl;
              -P_hv<=Psl; P_hv-Phv_max<=Psl; -P_ev<=Psl; P_ev-Pev_sta<=Psl; -P_cpv<=Psl; -P_cwt<=Psl;
              -u<=Psl; u-1<=Psl; Psl>=0; P_ch-u*Pch_max<=Psl; P_dis-(1-u)*Pdis_max<=Psl];
    if USE_WD_CTRL
        F_ctrl = [F_ctrl; P_ev - Ccap <= Psl - m_ce; -P_ev + Lev <= Psl - m_lev;
                P_cpv - alpha_pv*Ppv <= Psl - m_pv; P_cwt - alpha_wt*Pwt <= Psl - m_wt];
    else
        F_ctrl = [F_ctrl; P_ev-Ccap<=Psl; -P_ev+Lev<=Psl; P_cpv-alpha_pv*Ppv<=Psl; P_cwt-alpha_wt*Pwt<=Psl];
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
function E = planar_boundary_edges(V, K, tol_n, tol_c)
    if nargin < 3 || isempty(tol_n), tol_n = 1e-2; end
    if nargin < 4 || isempty(tol_c)
        max_val = max(abs(V),[],'all'); if isempty(max_val), max_val = 1; end
        tol_c = 1e-3 * max(1, max_val); 
    end
    ctr = mean(V, 1).'; F = size(K, 1);
    n_list = zeros(F, 3); c_list = zeros(F, 1); valid = true(F, 1);
    for i = 1:F
        tri = V(K(i, :), :); e1 = tri(2, :) - tri(1, :); e2 = tri(3, :) - tri(1, :);
        n = cross(e1, e2); nn = norm(n);
        if nn < 1e-12, valid(i) = false; continue; end
        n = (n ./ nn).'; c = n.' * tri(1, :).';
        if (n.' * ctr - c) > 0, end
        n_list(i, :) = n.'; c_list(i) = c;
    end
    K = K(valid, :); n_list = n_list(valid, :); c_list = c_list(valid);
    clusters = {}; n_ref = []; c_ref = [];
    for i = 1:size(K, 1)
        n = n_list(i, :).'; c = c_list(i); assigned = false;
        for g = 1:numel(clusters)
            if norm(n - n_ref(:, g)) < tol_n && abs(c - c_ref(g)) < tol_c, clusters{g}(end + 1) = i; assigned = true; break; end
            if norm(n + n_ref(:, g)) < tol_n && abs(c + c_ref(g)) < tol_c, clusters{g}(end + 1) = i; assigned = true; break; end
        end
        if ~assigned, clusters{end + 1} = i; n_ref(:, end + 1) = n; c_ref(end + 1) = c; end
    end
    E_all = [];
    for g = 1:numel(clusters)
        Kg = K(clusters{g}, :); edges_g = sort([Kg(:, [1 2]); Kg(:, [1 3]); Kg(:, [2 3])], 2);
        [edges_u, ~, ic] = unique(edges_g, 'rows', 'stable'); cnt = accumarray(ic, 1);
        boundary = edges_u(cnt == 1, :); E_all = [E_all; boundary]; 
    end
    if isempty(E_all), E = zeros(0, 2); else, E = unique(E_all, 'rows'); end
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
for a=B, for b=B, for c=B, if a==0 && b==0 && c==0, continue; end, d=[a b c]; d=d/norm(d); dirs=[dirs; d]; end, end, end
dirs=unique(round(dirs,6),'rows'); try Kh=qhull3(V); verts=unique(V(unique(Kh),:),'rows'); catch, verts=unique(V,'rows'); end
picks=zeros(0,3); for i=1:size(dirs,1), [~,idx]=max(verts*dirs(i,:)'); picks(end+1,:)=verts(idx,:); end
picks=unique(picks,'rows'); try Kh=qhull3(picks); V2=unique(picks(unique(Kh),:),'rows'); catch, V2=picks; end
if size(V2,1)>Kmax, rng(1); sel=randperm(size(V2,1),Kmax); V2=V2(sel,:); end
end
function Xi = wd_local_synth(w_nom, WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box)
Ns = WD.Nsamp; s_pv=max(1, w_nom(1))*WD.sig_rel_pv; s_wt=max(1, w_nom(2))*WD.sig_rel_wt;
s_ld=WD.sig_abs_ld; s_ce=WD.sig_abs_ce; s_h=WD.sig_abs_h; s_lev=WD.sig_abs_lev;
S = diag([s_pv, s_wt, s_ld, s_ce, s_h, s_lev]); R = WD.R; if size(R,1)~=6, R = blkdiag(R, 1); end
Sigma = S * R * S.'; A = (Sigma+Sigma.')/2 + 1e-12*eye(6);
[U,pd] = chol(A,'lower'); if pd>0, U = chol(diag(max(diag(A),1e-9)),'lower'); end
Z = randn(Ns,6) * U.'; Xi = w_nom(:).' + Z;
boxes = [Pv_box; Wt_box; Ld_box; Ce_box; H_box; Lev_box];
for k=1:6, Xi(:,k) = min(max(Xi(:,k), boxes(k,1)), boxes(k,2)); end
end
function sc = wd_scale_from_samples(Xi, w_nom, WD)
D = Xi - w_nom(:).';
switch lower(WD.scale)
    case 'mad', c = 1.4826; med = median(D,1); sc = c * median(abs(D - med), 1);
    case 'iqr', q75 = prc_local(D,75); q25 = prc_local(D,25); sc = (q75 - q25) / 1.349;
    otherwise, sc = std(D, 0, 1);
end
sc = max(sc, 1e-6);
end
function q = prc_local(X,pct)
[n,d]=size(X); q=zeros(1,d); alph=pct/100;
for j=1:d, x = sort(X(:,j)); k = max(1, min(n, ceil(alph*n))); q(j) = x(k); end
end
function M = allcomb(a,b,c)
[A,B,C]=ndgrid(a,b,c); M=[A(:) B(:) C(:)];
end