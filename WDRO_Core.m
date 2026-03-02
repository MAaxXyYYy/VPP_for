function [Vcell, WDDBG] = WDRO_Core(SIM_MODE)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  WDRO_Core.m (Verbose Version)
%  功能：生成运行域，支持三种模式，并输出详细的迭代日志
%  输入 SIM_MODE:
%     1 = 【自适应双范数】 (Adaptive Box + Cut)
%     2 = 【自适应纯半径】 (Adaptive Box Only)
%     3 = 【原始固定基准】 (Fixed Box Benchmark)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ======================== 0) 参数与初始化 =================
global DEBUG_T_PRINTED; 

% 模式名称映射
switch SIM_MODE
    case 1, mode_name = 'Method A: Adaptive Double-Norm (Size + Shape)';
    case 2, mode_name = 'Method B: Adaptive Rho-Inf Only (Size Only)';
    case 3, mode_name = 'Method C: Fixed Benchmark (Baseline)';
    otherwise, error('Unknown SIM_MODE');
end
fprintf('>>> Core启动: [%s]\n', mode_name);

% ---------- 基本参数 ----------
N=24; dt=1.0; hr=0:(N-1);       

% 1. PCC / Grid
Pimp_max=16000; Pexp_max=14000; Pgrid_box=[-Pexp_max, Pimp_max]; Rgrid=10000;    

% 2. BESS
eta_c=0.95; eta_d=0.95; Ebat_box=[500 10000]; Pch_max=5000; Pdis_max=5000;          

% 3. HVAC
rho_hv=0.94; eta_hv=3.50; Phv_max=5000; T_ref=30; C_th=6000;         
is_day=(hr>=8&hr<=18); is_even=(hr>=19&hr<=22); is_night=~is_day&~is_even; 
Tmin=zeros(1,N); Tmax=zeros(1,N);
Tmin(is_day)=24.0; Tmax(is_day)=26.0; Tmin(is_even)=24.0; Tmax(is_even)=28.0; Tmin(is_night)=25.0; Tmax(is_night)=29.0;  
Ehv_min=smoothdata(C_th*(T_ref-Tmax),'movmean',3); Ehv_max=smoothdata(C_th*(T_ref-Tmin),'movmean',3);
Eh_box=[max(0,floor(min(Ehv_min)-200)), ceil(max(Ehv_max)+200)]; 
H_day=-350*exp(-0.5*((hr-15)/3).^2); H_morn=50*exp(-0.5*((hr-6)/2.5).^2); H_tail=-40*exp(-0.5*((hr-19)/1.5).^2); 
H_seq=H_morn+H_day+H_tail;

% 4. EV
Cev_box=[0 4500]; Pev_sta=4000; Cev_cap=(1500+2500*sin(pi/15*(hr-7).*(hr>=7&hr<=22))).*(1+0.15*(hr>=11&hr<=16));
Cev_cap=min(max(Cev_cap,Cev_box(1)),Cev_box(2)); Lev_seq=(0.08+0.34*is_day+0.04*is_even).*Cev_cap; 

% 5. 源荷数据
alpha_pv = 0.35; alpha_wt = 0.35;  
pv_peak=14500; Pv_seq=pv_peak*exp(-0.5*((hr-12.3)/3.1).^2).*(hr>=6&hr<=19);
Wt_seq=max(2000, 5000+1500*sin(2*pi*(hr-3)/24)+1500*exp(-0.5*((hr-21)/1.3).^2));
Ld_seq=7500+3000*exp(-0.5*((hr-8)/2.1).^2)+4000*exp(-0.5*((hr-19.2)/2.3).^2)-500*exp(-0.5*((hr-13)/2).^2);
w_seq=[Pv_seq; Wt_seq; Ld_seq; Cev_cap; H_seq; Lev_seq];

% ---------- 6. WDRO 参数 ----------
WD.Nsamp = 5000;       
WD.scale = 'mad';      
WD.rho_inf_base = 0.70;    
WD.rho_soft_base = 0.525;  
WD.rho_1_base   =1;      

% 自适应参数
WD.rho_min_scale   = 0.6;  
WD.rho_max_scale   = 1.25;  
WD.vol_threshold   = 0.09;  
WD.sensitivity     = 3.0;   

% 噪声参数
WD.sig_rel_pv = 0.15; WD.sig_rel_wt = 0.15; WD.sig_abs_ld = 500;  
WD.sig_abs_ce = 800; WD.sig_abs_h = 80; WD.sig_abs_lev= 1000;   
WD.R = eye(6); WD.R(1,2)=0.25; WD.R(2,1)=0.25; 

DUAL_NORM_MODE = 'combined'; 
USE_WD_CTRL = true;     

%% ======================== 1) 求解器 =============================
FEAS_TOL=5e-3; CUT_DEEP=0.35; MERGE_TOL=1e-6; V_CAP=64;
opt=sdpsettings('solver','cplex','verbose',0,'cachesolvers',1);
opt.cplex.display=0; opt.cplex.timelimit=3;

%% ======================== 2) 容器 ======================================
Vcell=cell(N+1,1); planes=cell(N+1,1);
WDDBG.eps=nan(6,N); WDDBG.sc=nan(6,N); WDDBG.rho_profile=nan(1,N); WDDBG.vol_idx=nan(1,N); 

%% ======================== 3) 初始化 ====================
Vcell{N+1} = allcomb(Ebat_box, [min(Ehv_min) max(Ehv_max)], Pgrid_box);
planes{N+1} = hull_to_planes(Vcell{N+1}, MERGE_TOL);

%% ======================== 4) 回溯计算 ============================
for t = N:-1:1
    fprintf('\n========== Step t = %d [%s] ==========\n', t, mode_name);
    idx_next=t+1; idx_prev=t;
    if isempty(Vcell{idx_next}), for tau=1:idx_prev, Vcell{tau}=[]; end; break; end
    
    Ebat2_box=Ebat_box; Eh2_box=[Ehv_min(t), Ehv_max(t)]; Pgrid2_box=Pgrid_box;
    Vcell{idx_prev} = allcomb(Ebat2_box, Eh2_box, Pgrid_box);
    w_nom = w_seq(:,t);
    
    % --- 样本生成 ---
    Pv_box = [0, max(Pv_seq)*1.2]; Wt_box = [0, max(Wt_seq)*1.2];
    Ld_box = [min(Ld_seq)*0.8, max(Ld_seq)*1.2]; Ce_box = Cev_box;
    H_box = [min(H_seq)-50, max(H_seq)+50]; Lev_box = [0, Pev_sta];
    
    Xi = wd_local_synth(w_nom.', WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box); 
    sc_vec = wd_scale_from_samples(Xi, w_nom.', WD);  
    
    % --- 计算波动率指数 ---
    cap_vec = [16500, 7000, 10000, 4500, 200, 2500]; 
    if length(sc_vec) > length(cap_vec), cap_vec=[cap_vec, ones(1,length(sc_vec)-length(cap_vec))*1000]; end
    rel_var = sc_vec(:).' ./ cap_vec(1:length(sc_vec)); 
    w_vol = [0.4; 0.3; 0.3; 0; 0; 0]; 
    vol_idx_t = max(0.02, sum(w_vol(1:length(sc_vec))' .* rel_var)); 
    WDDBG.vol_idx(t) = vol_idx_t;

    % --- 参数计算 ---
    sigmoid = 1 ./ (1 + exp(-WD.sensitivity * 20.0 * (vol_idx_t - WD.vol_threshold)));
    scale_factor = WD.rho_min_scale + (WD.rho_max_scale - WD.rho_min_scale) * sigmoid;
    
    switch SIM_MODE
        case 1 % Adaptive Double-Norm
            rho_inf_t  = WD.rho_inf_base * scale_factor;
            rho_1_t    = WD.rho_1_base   * scale_factor; 
            rho_soft_t = WD.rho_soft_base* scale_factor;
        case 2 % Adaptive Rho Only
            rho_inf_t  = WD.rho_inf_base * scale_factor;
            rho_1_t    = 1e6; 
            rho_soft_t = WD.rho_soft_base* scale_factor;
        case 3 % Fixed
            rho_inf_t  = WD.rho_inf_base;
            rho_1_t    = 1e6;
            rho_soft_t = WD.rho_soft_base;
    end
    
    WDDBG.rho_profile(t) = rho_inf_t;
    WD_t=WD; WD_t.rho_inf_t=rho_inf_t; WD_t.rho_1_t=rho_1_t; WD_t.rho_soft_t=rho_soft_t;
    
    % --- 平面筛选 ---
    planes_next_active = {};
    if ~isempty(planes{idx_next})
        box_now = [Ebat2_box; Eh2_box; Pgrid2_box];
        for p = 1:size(planes{idx_next},1)
            n = planes{idx_next}{p,1}; c = planes{idx_next}{p,2};
            if plane_active_in_box(n, c, box_now, 5), planes_next_active(end+1,:) = {n,c}; end %#ok<AGROW>
        end
    end
    
    % --- 切平面主循环 (详细打印版) ---
    MAX_ITER = 50; iter = 0;
    fprintf('  Starting Iterations (Vol=%.3f, Rho=%.3f)...\n', vol_idx_t, rho_inf_t);
    
    while iter < MAX_ITER
        iter = iter + 1;
        % 【修改点】: 恢复每一轮的详细头部打印
        fprintf('  -- Iter %-2d |V|=%-3d ', iter, size(Vcell{idx_prev},1));
        
        allFeasible = true;
        for v = 1:size(Vcell{idx_prev},1)
            xprev = Vcell{idx_prev}(v,:).';
            vio = dualFeas_vio_wdro(t, xprev, w_nom, sc_vec, WD_t, DUAL_NORM_MODE, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt);
            if vio <= FEAS_TOL, continue; end
            
            [~, n, c, psl_here] = dualFeas_subgrad_wdro(t, xprev, w_nom, sc_vec, WD_t, DUAL_NORM_MODE, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt);
            
            % 【修改点】: 打印具体的违约信息
            d_bad = n.'*xprev - c;
            fprintf('=> CUT! v=%-3d vio=%.4f (dist=%.4f)\n', v, max(vio,psl_here), d_bad);

            c = c + CUT_DEEP * max(vio, psl_here);
            Vcell{idx_prev} = cutPoly(Vcell{idx_prev}, n, c, MERGE_TOL);
            if size(Vcell{idx_prev},1)>=4, try K=qhull3(Vcell{idx_prev}); Vcell{idx_prev}=unique(Vcell{idx_prev}(unique(K),:),'rows'); catch, end; end
            if size(Vcell{idx_prev},1)>V_CAP, Vcell{idx_prev}=reconvexify_dir(Vcell{idx_prev}, V_CAP); end
            allFeasible = false; break; 
        end
        
        if allFeasible
            fprintf('=> FEASIBLE. Converged.\n');
            break; 
        end
        
        if isempty(Vcell{idx_prev})
            fprintf('=> EMPTY SET! Region collapsed.\n');
            break; 
        end
        
        % 检查最大残留违约量
        if ~allFeasible && size(Vcell{idx_prev},1)>0
             mx = -inf;
             for vv=1:size(Vcell{idx_prev},1)
                mx = max(mx, dualFeas_vio_wdro(t, Vcell{idx_prev}(vv,:).', w_nom, sc_vec, WD_t, DUAL_NORM_MODE, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt));
             end
             if mx <= 1e-2
                 fprintf('=> MaxVio=%.4f (Within Tol). Force Break.\n', mx);
                 break; 
             end
        end
    end
    if size(Vcell{idx_prev},1) >= 4, planes{idx_prev} = hull_to_planes(Vcell{idx_prev}, MERGE_TOL); else, planes{idx_prev} = {}; end
    fprintf('  >> Done t=%d. Final |V|=%d\n', t, size(Vcell{idx_prev},1));
end
end

% ===================== 核心算法与辅助函数 =====================
function m = wd_shrink(a, sc_vec, WD_t, mode, type)
    v = (sc_vec(:)'.*a(:)')'; 
    if strcmpi(type, 'soft'), rho_local = WD_t.rho_soft_t; else, rho_local = WD_t.rho_inf_t; end
    v_abs = abs(v); [v_sorted, ~] = sort(v_abs, 'descend'); 
    penalty = 0; budget = WD_t.rho_1_t; 
    for k = 1:length(v_sorted)
        if budget <= 1e-9, break; end
        alloc = min(budget, rho_local);
        penalty = penalty + alloc * v_sorted(k);
        budget = budget - alloc;
    end
    m = penalty;
end
function vio = dualFeas_vio_wdro(current_t, xprev, w, sc_vec, WD_t, DUAL_NORM, varargin)
    [eta_c,eta_d,rho_hv,eta_hv,dt,Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid,alpha_pv,alpha_wt,Ebat2_box,Eh2_box,Pgrid2_box,planes_next,USE_WD_CTRL,opt] = deal(varargin{:});
    P_ch=sdpvar(1); P_dis=sdpvar(1); P_hv=sdpvar(1); P_ev=sdpvar(1); P_cpv=sdpvar(1); P_cwt=sdpvar(1); u=sdpvar(1); x=sdpvar(3,1); Psl=sdpvar(1);
    Ppv=max(0,w(1)); Pwt=max(0,w(2)); Ld=w(3); Ccap=max(0,w(4)); H=w(5); Lev=max(0,w(6));
    m_H=wd_shrink([0 0 0 0 1 0],sc_vec,WD_t,DUAL_NORM,'soft'); m_ce=wd_shrink([0 0 0 -1 0 0],sc_vec,WD_t,DUAL_NORM,'soft'); m_lev=wd_shrink([0 0 0 0 0 1],sc_vec,WD_t,DUAL_NORM,'soft');
    m_pv=wd_shrink([-alpha_pv 0 0 0 0 0],sc_vec,WD_t,DUAL_NORM,'hard'); m_wt=wd_shrink([0 -alpha_wt 0 0 0 0],sc_vec,WD_t,DUAL_NORM,'hard'); m_bess_reserve=wd_shrink([1 1 -1 0 0 0],sc_vec,WD_t,DUAL_NORM,'hard');
    balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);
    F=[]; F=[F; (x(1)-xprev(1)-(eta_c*P_ch*dt-P_dis*dt/eta_d))<=Psl]; F=[F; (-x(1)+xprev(1)+(eta_c*P_ch*dt-P_dis*dt/eta_d))<=Psl]; F=[F; (x(2)-rho_hv*xprev(2)-(eta_hv*P_hv*dt+H))<=Psl]; F=[F; (-x(2)+rho_hv*xprev(2)+(eta_hv*P_hv*dt+H))<=Psl]; F=[F; balance<=Psl; -balance<=Psl]; F=[F; (x(3)-xprev(3)-Rgrid)<=Psl; (-x(3)+xprev(3)-Rgrid)<=Psl];
    F=[F; (x(1)-xprev(1)-eta_c*Pch_max*dt)<=Psl; (-x(1)+xprev(1)-(dt/eta_d)*Pdis_max)<=Psl]; F=[F; (x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt)+m_H)<=Psl]; F=[F; (-x(2)+rho_hv*xprev(2)+H-m_H)<=Psl];
    F=[F; x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl; x(2)-Eh2_box(2)<=Psl; -x(2)+Eh2_box(1)<=Psl; x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl];
    F=[F; -P_ch<=Psl; -P_dis<=Psl; -P_hv<=Psl; P_hv-Phv_max<=Psl]; F=[F; P_ch-(Pch_max-m_bess_reserve)<=Psl; P_dis-(Pdis_max-m_bess_reserve)<=Psl];
    F=[F; -P_ev<=Psl; P_ev-Pev_sta<=Psl; -P_cpv<=Psl; -P_cwt<=Psl; -u<=Psl; u-1<=Psl; Psl>=0; P_ch-u*Pch_max<=Psl; P_dis-(1-u)*Pdis_max<=Psl];
    if USE_WD_CTRL, F=[F; P_ev-Ccap<=Psl-m_ce; -P_ev+Lev<=Psl-m_lev; P_cpv-alpha_pv*Ppv<=Psl-m_pv; P_cwt-alpha_wt*Pwt<=Psl-m_wt]; else, F=[F; P_ev-Ccap<=Psl; -P_ev+Lev<=Psl; P_cpv-alpha_pv*Ppv<=Psl; P_cwt-alpha_wt*Pwt<=Psl]; end
    if ~isempty(planes_next), for p=1:size(planes_next,1), F=[F; planes_next{p,1}'*x>=planes_next{p,2}]; end; end
    optimize(F,Psl,opt); vio=value(Psl);
end
function [ok,n,c,psl] = dualFeas_subgrad_wdro(current_t, xprev, w, sc_vec, WD_t, DUAL_NORM, varargin)
    [eta_c,eta_d,rho_hv,eta_hv,dt,Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid,alpha_pv,alpha_wt,Ebat2_box,Eh2_box,Pgrid2_box,planes_next,USE_WD_CTRL,opt] = deal(varargin{:});
    P_ch=sdpvar(1); P_dis=sdpvar(1); P_hv=sdpvar(1); P_ev=sdpvar(1); P_cpv=sdpvar(1); P_cwt=sdpvar(1); u=sdpvar(1); x=sdpvar(3,1); Psl=sdpvar(1);
    Ppv=max(0,w(1)); Pwt=max(0,w(2)); Ld=w(3); Ccap=max(0,w(4)); H=w(5); Lev=max(0,w(6));
    m_H=wd_shrink([0 0 0 0 1 0],sc_vec,WD_t,DUAL_NORM,'soft'); m_ce=wd_shrink([0 0 0 -1 0 0],sc_vec,WD_t,DUAL_NORM,'soft'); m_lev=wd_shrink([0 0 0 0 0 1],sc_vec,WD_t,DUAL_NORM,'soft');
    m_pv=wd_shrink([-alpha_pv 0 0 0 0 0],sc_vec,WD_t,DUAL_NORM,'hard'); m_wt=wd_shrink([0 -alpha_wt 0 0 0 0],sc_vec,WD_t,DUAL_NORM,'hard'); m_bess_reserve=wd_shrink([1 1 -1 0 0 0],sc_vec,WD_t,DUAL_NORM,'hard');
    balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);
    g_eq=[x(1)-xprev(1)-(eta_c*P_ch*dt-P_dis*dt/eta_d); -x(1)+xprev(1)+(eta_c*P_ch*dt-P_dis*dt/eta_d); x(2)-rho_hv*xprev(2)-(eta_hv*P_hv*dt+H); -x(2)+rho_hv*xprev(2)+(eta_hv*P_hv*dt+H); balance; -balance]; F_eq=(g_eq<=Psl);
    g_ramp=[x(3)-xprev(3)-Rgrid; -x(3)+xprev(3)-Rgrid]; F_ramp=(g_ramp<=Psl);
    g_reach=[x(1)-xprev(1)-eta_c*Pch_max*dt; -x(1)+xprev(1)-(dt/eta_d)*Pdis_max; x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt)+m_H; -x(2)+rho_hv*xprev(2)+H-m_H]; F_reach=(g_reach<=Psl);
    F_box=[x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl; x(2)-Eh2_box(2)<=Psl; -x(2)+Eh2_box(1)<=Psl; x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl];
    F_ctrl=[-P_ch<=Psl; -P_dis<=Psl; P_ch-(Pch_max-m_bess_reserve)<=Psl; P_dis-(Pdis_max-m_bess_reserve)<=Psl; -P_hv<=Psl; P_hv-Phv_max<=Psl; -P_ev<=Psl; P_ev-Pev_sta<=Psl; -P_cpv<=Psl; -P_cwt<=Psl; -u<=Psl; u-1<=Psl; Psl>=0; P_ch-u*Pch_max<=Psl; P_dis-(1-u)*Pdis_max<=Psl];
    if USE_WD_CTRL, F_ctrl=[F_ctrl; P_ev-Ccap<=Psl-m_ce; -P_ev+Lev<=Psl-m_lev; P_cpv-alpha_pv*Ppv<=Psl-m_pv; P_cwt-alpha_wt*Pwt<=Psl-m_wt]; else, F_ctrl=[F_ctrl; P_ev-Ccap<=Psl; -P_ev+Lev<=Psl; P_cpv-alpha_pv*Ppv<=Psl; P_cwt-alpha_wt*Pwt<=Psl]; end
    F_plane=[]; if ~isempty(planes_next), for p=1:size(planes_next,1), F_plane=[F_plane; planes_next{p,1}'*x>=planes_next{p,2}]; end; end
    F=[F_eq; F_ramp; F_reach; F_box; F_ctrl; F_plane];
    optimize(F,Psl,opt); psl=value(Psl); ok=(psl<=1e-6); if ok, n=[]; c=[]; return; end
    gamma_eq=max(value(dual(F_eq)),0); gamma_ramp=max(value(dual(F_ramp)),0); gamma_reach=max(value(dual(F_reach)),0);
    Cprev_eq=[-1 0 0; 1 0 0; 0 -rho_hv 0; 0 rho_hv 0; 0 0 1; 0 0 -1]; Cprev_ramp=[0 0 -1; 0 0 1]; Cprev_reach=[-1 0 0; 1 0 0; 0 -rho_hv 0; 0 rho_hv 0];
    gsub=Cprev_eq.'*gamma_eq + Cprev_ramp.'*gamma_ramp + Cprev_reach.'*gamma_reach; n=-gsub; c=-gsub.'*xprev + psl;
end
function Xi=wd_local_synth(w_nom, WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box), Ns=WD.Nsamp; S=diag([max(1,w_nom(1))*WD.sig_rel_pv, max(1,w_nom(2))*WD.sig_rel_wt, WD.sig_abs_ld, WD.sig_abs_ce, WD.sig_abs_h, WD.sig_abs_lev]); Z=randn(Ns,6)*chol(S*WD.R*S.'+1e-12*eye(6),'lower').'; Xi=w_nom(:).'+Z; boxes=[Pv_box; Wt_box; Ld_box; Ce_box; H_box; Lev_box]; for k=1:6, Xi(:,k)=min(max(Xi(:,k),boxes(k,1)),boxes(k,2)); end; end
function sc=wd_scale_from_samples(Xi, w_nom, WD), D=Xi-w_nom(:).'; sc=1.4826*median(abs(D-median(D,1)),1); sc=max(sc,1e-6); end
function Vnew = cutPoly(V, n, c, MERGE_TOL), d=V*n-c; scale=max(1,max(abs(V),[],'all')); tol=1e-9*scale; if all(d>=-tol), Vnew=V; return; end; if all(d<=tol), Vnew=[]; return; end; V_keep=V(d>=-tol,:); try K=qhull3(V); edges=unique(sort([K(:,[1 2]);K(:,[1 3]);K(:,[2 3])],2),'rows'); catch, edges=nchoosek(1:size(V,1),2); end; inters=[]; for k=1:size(edges,1), i=edges(k,1); j=edges(k,2); di=d(i); dj=d(j); if di*dj<-tol^2, inters=[inters; V(i,:)+di/(di-dj)*(V(j,:)-V(i,:))]; end; end; Vcand=uniquetol([V_keep; inters], MERGE_TOL*scale, 'ByRows', true); if size(Vcand,1)>=4, try K=qhull3(Vcand); Vnew=unique(Vcand(unique(K),:),'rows'); catch, Vnew=Vcand; end; else, Vnew=Vcand; end; end
function K = qhull3(V), try K=convhulln(V,{'QJ','Qx'}); catch, try K=convhulln(V); catch, K=[]; end, end, end
function keep=plane_active_in_box(n,c,box,thr), xbest=[(n(1)>=0)*box(1,2)+(n(1)<0)*box(1,1); (n(2)>=0)*box(2,2)+(n(2)<0)*box(2,1); (n(3)>=0)*box(3,2)+(n(3)<0)*box(3,1)]; keep=(n.'*xbest-c<thr); end
function V2=reconvexify_dir(V,Kmax), try K=qhull3(V); V=unique(V(unique(K),:),'rows'); catch, end; if size(V,1)<=Kmax, V2=V; return; end; dirs=unique(round(nchoosek([-1 0 1 -1 0 1],3),6),'rows'); dirs(all(dirs==0,2),:)=[]; picks=[]; for i=1:size(dirs,1), [~,idx]=max(V*dirs(i,:)'); picks=[picks; V(idx,:)]; end; V2=unique(picks,'rows'); end
function planes = hull_to_planes(V, MERGE_TOL), planes={}; if size(V,1)<4, return; end; try K=qhull3(V); catch, return; end; ctr=mean(V,1).'; tol=max(1,max(abs(V),[],'all'))*MERGE_TOL; for i=1:size(K,1), tri=V(K(i,:),:); n=cross(tri(2,:)-tri(1,:),tri(3,:)-tri(1,:)); nn=norm(n); if nn<1e-12, continue; end; n=(n/nn).'; c=n.'*tri(1,:).'; if n.'*ctr-c<0, n=-n; c=-c; end; merged=false; for j=1:size(planes,1), if norm(n-planes{j,1})<1e-9 && abs(c-planes{j,2})<tol, merged=true; break; end; end; if ~merged, planes(end+1,:)={n,c}; end; end; end
function M = allcomb(a,b,c), [A,B,C]=ndgrid(a,b,c); M=[A(:) B(:) C(:)]; end