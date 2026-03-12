function WDRO_FOR(user_opt)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% WDRO_FOR.m
%
% 根源修正版 + 安全加速版（支持多资源缩放场景）
%
% 新增：
%   user_opt.k_bat   - 储能缩放系数
%   user_opt.k_hvac  - HVAC 柔性缩放系数
%   user_opt.k_ev    - EV 灵活性缩放系数
%   user_opt.k_res   - 可再生出力缩放系数
%
% 兼容：
%   仍支持直接传入绝对参数，如 Ebat_box / Pch_max / Pdis_max / Phv_max / Pev_sta
%
% 加速原则：
%   1) 高频调用的 vio oracle 用 optimizer 复用模型
%   2) 低频调用的 subgrad oracle 保持原版 optimize + dual 口径
%   3) 不改 cut / hull / reconvexify / WDRO 建模逻辑
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if nargin < 1, user_opt = struct(); end
clearvars -except user_opt;
clc; rng(1);

t_total_all = tic;

%% ======================== 0) 模式与参数 ========================
ENABLE_INNOVATION = get_opt_local(user_opt,'ENABLE_INNOVATION',true);

if ENABLE_INNOVATION
    fprintf('>>> 当前模式：【双范数 + 自适应收缩】\n');
else
    fprintf('>>> 当前模式：【原始单范数固定收缩】\n');
end

N    = get_opt_local(user_opt,'N',24);
dt   = get_opt_local(user_opt,'dt',1.0);
hr   = 0:(N-1);

% ---------- 多资源缩放系数 ----------
k_bat  = get_opt_local(user_opt,'k_bat',  1.0);
k_hvac = get_opt_local(user_opt,'k_hvac', 1.0);
k_ev   = get_opt_local(user_opt,'k_ev',   1.0);
k_res  = get_opt_local(user_opt,'k_res',  1.0);

%% ======================== 1) PCC ========================
Pimp_max  = get_opt_local(user_opt,'Pimp_max',16000);
Pexp_max  = get_opt_local(user_opt,'Pexp_max',14000);
Pgrid_box = get_opt_local(user_opt,'Pgrid_box',[-Pexp_max, Pimp_max]);
Rgrid     = get_opt_local(user_opt,'Rgrid',10000);

%% ======================== 2) BESS ========================
eta_c = get_opt_local(user_opt,'eta_c',0.95);
eta_d = get_opt_local(user_opt,'eta_d',0.95);

base_Ebat_box = get_opt_local(user_opt,'base_Ebat_box',[500 20000]);
base_Pch_max  = get_opt_local(user_opt,'base_Pch_max',5000);
base_Pdis_max = get_opt_local(user_opt,'base_Pdis_max',5000);

Ebat_box = k_bat * base_Ebat_box;
Pch_max  = k_bat * base_Pch_max;
Pdis_max = k_bat * base_Pdis_max;

% 兼容绝对值覆写
Ebat_box = get_opt_local(user_opt,'Ebat_box',Ebat_box);
Pch_max  = get_opt_local(user_opt,'Pch_max',Pch_max);
Pdis_max = get_opt_local(user_opt,'Pdis_max',Pdis_max);

%% ======================== 3) HVAC ========================
rho_hv = get_opt_local(user_opt,'rho_hv',0.94);
eta_hv = get_opt_local(user_opt,'eta_hv',3.50);

base_Phv_max = get_opt_local(user_opt,'base_Phv_max',5000);
base_C_th    = get_opt_local(user_opt,'base_C_th',6000);
base_T_ref   = get_opt_local(user_opt,'base_T_ref',30);

Phv_max = k_hvac * base_Phv_max;
C_th    = k_hvac * base_C_th;
T_ref   = base_T_ref;

% 兼容绝对值覆写
Phv_max = get_opt_local(user_opt,'Phv_max',Phv_max);
C_th    = get_opt_local(user_opt,'C_th',C_th);
T_ref   = get_opt_local(user_opt,'T_ref',T_ref);

is_day   = (hr>=8 & hr<=18);
is_even  = (hr>=19 & hr<=22);
is_night = ~is_day & ~is_even;

Tmin = zeros(1,N); Tmax = zeros(1,N);
Tmin(is_day)   = 24.0;  Tmax(is_day)   = 28.0;
Tmin(is_even)  = 24.0;  Tmax(is_even)  = 28.0;
Tmin(is_night) = 25.0;  Tmax(is_night) = 29.0;

Tmin = get_opt_local(user_opt,'Tmin',Tmin);
Tmax = get_opt_local(user_opt,'Tmax',Tmax);

Ehv_min = C_th * (T_ref - Tmax);
Ehv_max = C_th * (T_ref - Tmin);
Ehv_min = smoothdata(Ehv_min,'movmean',3);
Ehv_max = smoothdata(Ehv_max,'movmean',3);

Eh_box = [ max(0, floor(min(Ehv_min)-200)), ceil(max(Ehv_max)+200) ];
Eh_box = get_opt_local(user_opt,'Eh_box',Eh_box);

% HVAC 聚合扰动项（随规模同步缩放）
H_day_amp  = get_opt_local(user_opt,'H_day_amp', -350);
H_morn_amp = get_opt_local(user_opt,'H_morn_amp', +50);
H_tail_amp = get_opt_local(user_opt,'H_tail_amp', -40);

H_day  = k_hvac * H_day_amp  * exp(-0.5*((hr-15)./3.0).^2);
H_morn = k_hvac * H_morn_amp * exp(-0.5*((hr-6 )./2.5).^2);
H_tail = k_hvac * H_tail_amp * exp(-0.5*((hr-19)./1.5).^2);

H_seq = H_morn + H_day + H_tail;
H_seq = get_opt_local(user_opt,'H_seq',H_seq);

%% ======================== 4) EV ========================
base_Cev_box   = get_opt_local(user_opt,'base_Cev_box',[0 4500]);
base_Pev_sta   = get_opt_local(user_opt,'base_Pev_sta',4000);
base_Cev_floor = get_opt_local(user_opt,'base_Cev_floor',1500);
base_Cev_amp   = get_opt_local(user_opt,'base_Cev_amp',2500);

Cev_box   = k_ev * base_Cev_box;
Pev_sta   = k_ev * base_Pev_sta;
Cev_floor = k_ev * base_Cev_floor;
Cev_amp   = k_ev * base_Cev_amp;

% 兼容绝对值覆写
Cev_box = get_opt_local(user_opt,'Cev_box',Cev_box);
Pev_sta = get_opt_local(user_opt,'Pev_sta',Pev_sta);

shape = zeros(size(hr));
mask = (hr>=7 & hr<=22);
shape(mask) = sin((pi/(22-7))*(hr(mask)-7));

boost = ones(size(hr));
boost(hr>=11 & hr<=16) = 1.15;

Cev_cap = (Cev_floor + Cev_amp .* shape) .* boost;
Cev_cap = min(max(Cev_cap, Cev_box(1)), Cev_box(2));
Cev_cap = get_opt_local(user_opt,'Cev_cap',Cev_cap);

beta_ev = 0.08*ones(1,N);
beta_ev(is_day)  = 0.42;
beta_ev(is_even) = 0.12;
beta_ev = get_opt_local(user_opt,'beta_ev',beta_ev);

Lev_seq = beta_ev .* Cev_cap;
Lev_seq = get_opt_local(user_opt,'Lev_seq',Lev_seq);

%% ======================== 5) PV / WT / Load ========================
alpha_pv = get_opt_local(user_opt,'alpha_pv',0.35);
alpha_wt = get_opt_local(user_opt,'alpha_wt',0.35);

base_pv_peak = get_opt_local(user_opt,'base_pv_peak',16500);
mu           = get_opt_local(user_opt,'pv_mu',12.3);
sig          = get_opt_local(user_opt,'pv_sig',3.1);

pv_peak = k_res * base_pv_peak;
Pv_seq  = pv_peak * exp(-0.5*((hr-mu)/sig).^2);
Pv_seq(hr<6 | hr>19) = 0;
Pv_seq = get_opt_local(user_opt,'Pv_seq',Pv_seq);

base_wt_base = get_opt_local(user_opt,'base_wt_base',5000);
base_wt_amp  = get_opt_local(user_opt,'base_wt_amp',1500);
base_wt_bump = get_opt_local(user_opt,'base_wt_bump',1500);

wt_base = k_res * base_wt_base;
wt_amp  = k_res * base_wt_amp;
wt_bump = k_res * base_wt_bump;

Wt_seq = wt_base + wt_amp * sin(2*pi*(hr-3)/24);
Wt_seq = Wt_seq + wt_bump * exp(-0.5*((hr-21)/1.3).^2);
Wt_seq = max(Wt_seq, 2000*k_res);
Wt_seq = get_opt_local(user_opt,'Wt_seq',Wt_seq);

% 负荷默认不缩放
ld_base     = get_opt_local(user_opt,'ld_base',7500);
ld_morn_amp = get_opt_local(user_opt,'ld_morn_amp',3000);
ld_morn_mu  = get_opt_local(user_opt,'ld_morn_mu',8);
ld_morn_sig = get_opt_local(user_opt,'ld_morn_sig',2.1);
ld_even_amp = get_opt_local(user_opt,'ld_even_amp',4000);
ld_even_mu  = get_opt_local(user_opt,'ld_even_mu',19.2);
ld_even_sig = get_opt_local(user_opt,'ld_even_sig',2.3);
ld_mid_val  = get_opt_local(user_opt,'ld_mid_val',-500);
ld_mid_mu   = get_opt_local(user_opt,'ld_mid_mu',13);
ld_mid_sig  = get_opt_local(user_opt,'ld_mid_sig',2.0);

Ld_seq = ld_base ...
       + ld_morn_amp * exp(-0.5*((hr-ld_morn_mu)./ld_morn_sig).^2) ...
       + ld_even_amp * exp(-0.5*((hr-ld_even_mu)./ld_even_sig).^2) ...
       + ld_mid_val  * exp(-0.5*((hr-ld_mid_mu )./ld_mid_sig ).^2);
Ld_seq = get_opt_local(user_opt,'Ld_seq',Ld_seq);

%% ======================== 6) WDRO 参数 ========================
WD.Nsamp = get_opt_local(user_opt,'Nsamp',120);
WD.scale = get_opt_local(user_opt,'scale','mad');

WD.rho_inf_base  = get_opt_local(user_opt,'rho_inf_base',0.75);
WD.rho_1_base    = get_opt_local(user_opt,'rho_1_base',2.50);
WD.rho_soft_base = get_opt_local(user_opt,'rho_soft_base',0.45);

WD.rho_min_scale = get_opt_local(user_opt,'rho_min_scale',0.6);
WD.rho_max_scale = get_opt_local(user_opt,'rho_max_scale',1.4);
WD.sensitivity   = get_opt_local(user_opt,'sensitivity',2.0);
WD.vol_threshold = get_opt_local(user_opt,'vol_threshold',0.12);

WD.sig_rel_pv  = 0.15;
WD.sig_rel_wt  = 0.15;
WD.sig_abs_ld  = 500;
WD.sig_abs_ce  = 800;
WD.sig_abs_h   = 80;
WD.sig_abs_lev = 1000;

WD.R = [ 1.00  0.25 -0.40  0.10  0.00  0.00;
         0.25  1.00 -0.25  0.05  0.00  0.00;
        -0.40 -0.25  1.00  0.25 -0.20  0.00;
         0.10  0.05  0.25  1.00  0.00  0.00;
         0.00  0.00 -0.20  0.00  1.00  0.00;
         0.00  0.00  0.00  0.00  0.00  1.00 ];

if ENABLE_INNOVATION
    DUAL_NORM_MODE = 'combined';
else
    DUAL_NORM_MODE = 'linf';
end

USE_WD_CTRL = true;
w_seq = [Pv_seq; Wt_seq; Ld_seq; Cev_cap; H_seq; Lev_seq];

[scriptPath,~,~] = fileparts(mfilename('fullpath'));
if isempty(scriptPath), scriptPath = pwd; end

%% ======================== 7) 求解器与开关 ========================
FEAS_TOL  = get_opt_local(user_opt,'FEAS_TOL',5e-3);
CUT_MIN   = get_opt_local(user_opt,'CUT_MIN',1e-2);
CUT_DEEP  = get_opt_local(user_opt,'CUT_DEEP',0.10);
MERGE_TOL = get_opt_local(user_opt,'MERGE_TOL',1e-6);
V_CAP     = get_opt_local(user_opt,'V_CAP',256);
MAX_ITER  = get_opt_local(user_opt,'MAX_ITER',50);

DROP_PURE_PGRID_LOWER = get_opt_local(user_opt,'DROP_PURE_PGRID_LOWER', true);

ENABLE_POSTCHECK = get_opt_local(user_opt,'ENABLE_POSTCHECK', true);
POSTCHECK_EVERY  = get_opt_local(user_opt,'POSTCHECK_EVERY', 1);

SOLVER = get_opt_local(user_opt,'solver','cplex');

% ---- 给普通 optimize(...) 用 ----
opt = sdpsettings('solver',SOLVER,'verbose',0,'cachesolvers',1);
switch lower(SOLVER)
    case 'cplex'
        opt.cplex.display   = 0;
        opt.cplex.timelimit = 3;
    case 'gurobi'
        opt.gurobi.OutputFlag = 0;
        opt.gurobi.TimeLimit  = 3;
end

% ---- 给 optimizer(...) 用：不要带会触发 pruneOptions 报错的嵌套字段 ----
opt_vio = sdpsettings('solver',SOLVER,'verbose',0,'cachesolvers',1);

%% ======================== 8) 容器 ========================
Vcell  = cell(N+1,1);
planes = cell(N+1,1);

WDDBG = struct();
WDDBG.eps              = nan(6,N);
WDDBG.sc               = nan(6,N);
WDDBG.Xi               = cell(1,N);
WDDBG.vol_idx          = nan(1,N);
WDDBG.rho_inf_profile  = nan(1,N);
WDDBG.rho_soft_profile = nan(1,N);
WDDBG.rho_1_profile    = nan(1,N);
WDDBG.rho_profile      = nan(1,N);
WDDBG.pure_pg_stat     = table();

WDDBG.time_total_all     = nan;
WDDBG.time_step_total    = nan(1,N);
WDDBG.time_wd            = nan(1,N);
WDDBG.time_plane_filter  = nan(1,N);
WDDBG.time_model_build   = nan(1,N);
WDDBG.time_vio           = nan(1,N);
WDDBG.time_subgrad       = nan(1,N);
WDDBG.time_cut           = nan(1,N);
WDDBG.time_rehull        = nan(1,N);
WDDBG.time_postcheck     = nan(1,N);
WDDBG.time_finalize      = nan(1,N);

WDDBG.n_iter             = zeros(1,N);
WDDBG.n_vio_eval         = zeros(1,N);
WDDBG.n_subgrad_eval     = zeros(1,N);
WDDBG.n_vertex_final     = zeros(1,N);

%% ======================== 9) 终端集合 ========================
Vcell{N+1} = allcomb(Ebat_box, [min(Ehv_min) max(Ehv_max)], Pgrid_box);
Vcell{N+1} = sanitize_points_for_hull(Vcell{N+1}, MERGE_TOL);
planes{N+1}= hull_to_planes(Vcell{N+1}, MERGE_TOL);

%% ======================== 10) 回溯 ========================
for t = N:-1:1
    t_step = tic;

    time_wd_t           = 0;
    time_plane_filter_t = 0;
    time_model_build_t  = 0;
    time_vio_t          = 0;
    time_subgrad_t      = 0;
    time_cut_t          = 0;
    time_rehull_t       = 0;
    time_postcheck_t    = 0;
    time_finalize_t     = 0;

    n_vio_eval_t        = 0;
    n_subgrad_eval_t    = 0;

    fprintf('\n================ Backward step t = %d ================\n', t);

    idx_next = t + 1;
    idx_prev = t;

    if isempty(Vcell{idx_next})
        for tau = 1:idx_prev
            Vcell{tau}  = [];
            planes{tau} = {};
        end
        break;
    end

    Ebat2_box  = Ebat_box;

    m_soft = get_opt_local(user_opt,'softE_margin_default',6000);
    if t>=10 && t<=14
        m_soft = get_opt_local(user_opt,'softE_margin_midday',9000);
    end
    Eh2_box = [max(0, Ehv_min(t)-m_soft), Ehv_max(t)];

    Pgrid2_box = Pgrid_box;

    Ebat_grid  = [Ebat2_box(1), mean(Ebat2_box), Ebat2_box(2)];
    Ehv_grid   = [Eh2_box(1),   mean(Eh2_box),   Eh2_box(2)];
    Pgrid_grid = [Pgrid_box(1), 0, Pgrid_box(2)];
    Vcell{idx_prev} = allcomb(Ebat_grid, Ehv_grid, Pgrid_grid);

    %% ---- WD prep ----
    t_wd = tic;

    w_nom = w_seq(:,t);

    Pv_box  = [0, max(Pv_seq)*1.2];
    Wt_box  = [0, max(Wt_seq)*1.2];
    Ld_box  = [min(Ld_seq)*0.8, max(Ld_seq)*1.2];
    Ce_box  = Cev_box;
    H_box   = [min(H_seq)-50, max(H_seq)+50];
    Lev_box = [0, Pev_sta];

    Xi     = wd_local_synth(w_nom.', WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box);
    sc_vec = wd_scale_from_samples(Xi, w_nom.', WD);

    if ENABLE_INNOVATION
        rel_var = sc_vec ./ (abs(w_nom.') + 100);
        vol_idx_t = 0.45*rel_var(1) + 0.45*rel_var(2) + 0.10*rel_var(3);
        scale_factor = WD.rho_min_scale + (WD.rho_max_scale - WD.rho_min_scale) * ...
            (1 ./ (1 + exp(-WD.sensitivity * (vol_idx_t - WD.vol_threshold) * 10)));

        rho_inf_t  = WD.rho_inf_base  * scale_factor;
        rho_soft_t = WD.rho_soft_base * scale_factor;
        rho_1_t    = WD.rho_1_base    * scale_factor;
    else
        vol_idx_t  = 0;
        rho_inf_t  = WD.rho_inf_base;
        rho_soft_t = WD.rho_soft_base;
        rho_1_t    = 1e6;
    end

    time_wd_t = toc(t_wd);

    WDDBG.vol_idx(t)          = vol_idx_t;
    WDDBG.rho_inf_profile(t)  = rho_inf_t;
    WDDBG.rho_soft_profile(t) = rho_soft_t;
    WDDBG.rho_1_profile(t)    = rho_1_t;
    WDDBG.rho_profile(t)      = rho_inf_t;
    WDDBG.eps(:,t)            = rho_inf_t * sc_vec(:);
    WDDBG.sc(:,t)             = sc_vec(:);
    WDDBG.Xi{t}               = Xi;

    WD_t = WD;
    WD_t.rho_inf_t  = rho_inf_t;
    WD_t.rho_soft_t = rho_soft_t;
    WD_t.rho_1_t    = rho_1_t;

    %% ---- 活跃平面筛选 ----
    t_plane = tic;

    planes_next_active = {};
    if ~isempty(planes{idx_next})
        box_now = [Ebat2_box; Eh2_box; Pgrid2_box];
        for p = 1:size(planes{idx_next},1)
            n = planes{idx_next}{p,1};
            c = planes{idx_next}{p,2};

            if ~plane_active_in_box(n, c, box_now, 5)
                continue;
            end

            a = -n(:).';
            den = norm(a,2);
            if den > 1e-12
                ratio_pg = abs(a(3)) / den;
                is_pure_pg = (ratio_pg > 0.995);
                is_pg_lower = (a(3) < 0);

                if DROP_PURE_PGRID_LOWER && is_pure_pg && is_pg_lower
                    continue;
                end
            end

            planes_next_active(end+1,:) = {n,c}; %#ok<AGROW>
        end
    end

    time_plane_filter_t = toc(t_plane);

    %% ---- 本时段一次性建 vio-optimizer ----
    t_build = tic;
    VIO = build_vio_optimizer_rootclean( ...
        w_nom, sc_vec, WD_t, DUAL_NORM_MODE, ...
        eta_c, eta_d, rho_hv, eta_hv, dt, ...
        Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
        alpha_pv, alpha_wt, ...
        Ebat2_box, Eh2_box, Pgrid2_box, ...
        planes_next_active, USE_WD_CTRL, opt_vio);
    time_model_build_t = toc(t_build);

    iter = 0;
    while iter < MAX_ITER
        iter = iter + 1;
        fprintf('-- iter %-3d |V|=%d\n', iter, size(Vcell{idx_prev},1));

        allFeasible = true;

        for v = 1:size(Vcell{idx_prev},1)
            xprev = Vcell{idx_prev}(v,:).';

            t_vio = tic;
            vio = oracle_vio_optimizer(xprev, VIO);
            time_vio_t   = time_vio_t + toc(t_vio);
            n_vio_eval_t = n_vio_eval_t + 1;

            if vio <= FEAS_TOL
                continue;
            end

            % subgrad 保持原版求解口径
            t_subg = tic;
            [~, n, c, psl_here] = dualFeas_subgrad_wdro_rootclean(t, ...
                xprev, w_nom, sc_vec, WD_t, DUAL_NORM_MODE, ...
                eta_c, eta_d, rho_hv, eta_hv, dt, ...
                Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                alpha_pv, alpha_wt, ...
                Ebat2_box, Eh2_box, Pgrid2_box, ...
                planes_next_active, USE_WD_CTRL, opt);
            time_subgrad_t   = time_subgrad_t + toc(t_subg);
            n_subgrad_eval_t = n_subgrad_eval_t + 1;

            d_bad = n.'*xprev - c;
            fprintf('    ✘ v=%-3d xprev=%s worst Psl=%.4g (d_bad=%.4g)\n', ...
                v, mat2str(xprev.',5), max(vio,psl_here), d_bad);

            t_cut = tic;
            c = c + CUT_DEEP * max(vio, psl_here);
            Vcell{idx_prev} = cutPoly(Vcell{idx_prev}, n, c, MERGE_TOL);
            time_cut_t = time_cut_t + toc(t_cut);

            t_reh = tic;
            if size(Vcell{idx_prev},1) >= 4
                try
                    Vtmp = sanitize_points_for_hull(Vcell{idx_prev}, MERGE_TOL);
                    K = qhull3(Vtmp);
                    if ~isempty(K)
                        Vcell{idx_prev} = unique(Vtmp(unique(K),:),'rows');
                    else
                        Vcell{idx_prev} = Vtmp;
                    end
                catch
                end
            end

            if size(Vcell{idx_prev},1) > V_CAP
                Vcell{idx_prev} = reconvexify_dir(Vcell{idx_prev}, V_CAP);
            end
            time_rehull_t = time_rehull_t + toc(t_reh);

            allFeasible = false;
            break;
        end

        drawnow limitrate nocallbacks; pause(0);

        if allFeasible || size(Vcell{idx_prev},1)==0
            break;
        end

        if ENABLE_POSTCHECK && ~allFeasible && size(Vcell{idx_prev},1)>0 && mod(iter,POSTCHECK_EVERY)==0
            t_post = tic;
            mx = -inf;
            for vv = 1:size(Vcell{idx_prev},1)
                t_vio = tic;
                vio_vv = oracle_vio_optimizer(Vcell{idx_prev}(vv,:).', VIO);
                time_vio_t   = time_vio_t + toc(t_vio);
                n_vio_eval_t = n_vio_eval_t + 1;
                mx = max(mx, vio_vv);
            end
            time_postcheck_t = time_postcheck_t + toc(t_post);

            if mx <= CUT_MIN
                break;
            end
        end
    end

    t_fin = tic;
    if size(Vcell{idx_prev},1) >= 4
        Vcell{idx_prev} = sanitize_points_for_hull(Vcell{idx_prev}, MERGE_TOL);
        planes{idx_prev} = hull_to_planes(Vcell{idx_prev}, MERGE_TOL);
    else
        planes{idx_prev} = {};
    end
    time_finalize_t = toc(t_fin);

    WDDBG.time_step_total(t)   = toc(t_step);
    WDDBG.time_wd(t)           = time_wd_t;
    WDDBG.time_plane_filter(t) = time_plane_filter_t;
    WDDBG.time_model_build(t)  = time_model_build_t;
    WDDBG.time_vio(t)          = time_vio_t;
    WDDBG.time_subgrad(t)      = time_subgrad_t;
    WDDBG.time_cut(t)          = time_cut_t;
    WDDBG.time_rehull(t)       = time_rehull_t;
    WDDBG.time_postcheck(t)    = time_postcheck_t;
    WDDBG.time_finalize(t)     = time_finalize_t;

    WDDBG.n_iter(t)            = iter;
    WDDBG.n_vio_eval(t)        = n_vio_eval_t;
    WDDBG.n_subgrad_eval(t)    = n_subgrad_eval_t;
    WDDBG.n_vertex_final(t)    = size(Vcell{idx_prev},1);

    fprintf(['Converged at t=%d: |V|=%d, rho_inf=%.3f, rho_soft=%.3f, rho_1=%.3f' ...
             ' | iter=%d, vio=%d, subg=%d, step_time=%.2fs\n'], ...
        t, size(Vcell{idx_prev},1), rho_inf_t, rho_soft_t, rho_1_t, ...
        iter, n_vio_eval_t, n_subgrad_eval_t, WDDBG.time_step_total(t));
end

%% ======================== 11) 诊断：近纯 Pgrid 面 ========================
pure_pg_stat = table('Size',[0 6], ...
    'VariableTypes',{'double','double','double','double','double','double'}, ...
    'VariableNames',{'t','ratio_pg','aEbat','aEhv','aPgrid','b'});

for tt = 1:N
    P = planes{tt};
    if isempty(P), continue; end
    for p = 1:size(P,1)
        n = P{p,1};
        c = P{p,2};
        a = -n(:).';
        b = -c;
        denom = norm(a,2);
        if denom < 1e-12, continue; end
        ratio_pg = abs(a(3))/denom;
        if ratio_pg > 0.98
            pure_pg_stat = [pure_pg_stat; {tt, ratio_pg, a(1), a(2), a(3), b}]; %#ok<AGROW>
        end
    end
end
WDDBG.pure_pg_stat = pure_pg_stat;

%% ======================== 12) 导出 CSV ========================
rows3d = {};
for tt = 1:N
    P = planes{tt};
    if isempty(P), continue; end
    for p = 1:size(P,1)
        n = P{p,1};
        c = P{p,2};
        a = -n(:).';
        b = -c;

        den = norm(a,2);
        if den > 1e-12
            ratio_pg = abs(a(3)) / den;
            is_pure_pg = (ratio_pg > 0.995);
            is_pg_lower = (a(3) < 0);

            if DROP_PURE_PGRID_LOWER && is_pure_pg && is_pg_lower
                continue;
            end
        end

        rows3d(end+1,:) = {tt, a(1), a(2), a(3), b}; %#ok<AGROW>
    end
end

if ~isempty(rows3d)
    fname = get_opt_local(user_opt,'csv_name','WDRO_FOR.csv');
    T3 = cell2table(rows3d,'VariableNames',{'t','a_Ebat','a_Ehv','a_Pgrid','b'});
    writetable(T3, fullfile(scriptPath, fname));
    fprintf('CSV Saved: %s (Indexed 1 to %d)\n', fname, N);
end

%% ======================== 13) 可视化 ========================
if get_opt_local(user_opt,'do_plot',true)
    BG_FIG  = [0.94 0.94 0.94];
    BG_AXES = [1.00 1.00 1.00];
    LAV     = [0.72 0.70 0.96];
    EDG     = [0.40 0.40 0.65];

    figName = sprintf('Feasible Regions (Innovation=%d)', ENABLE_INNOVATION);
    figure('Name',figName,'Position',[60 60 1400 860],'Color',BG_FIG);

    tot  = N;
    cols = ceil(sqrt(tot));
    rows = ceil(tot/cols);

    allPts = vertcat(Vcell{:});
    if isempty(allPts), allPts = [0 0 0]; end
    xlim_all = [min(allPts(:,1)) max(allPts(:,1))];
    ylim_all = [min(allPts(:,2)) max(allPts(:,2))];
    zlim_all = [min(allPts(:,3)) max(allPts(:,3))];

    for tt = 0:(N-1)
        Vpoly = Vcell{tt+1};
        ax = subplot(rows, cols, tt+1); hold(ax,'on');
        set(ax,'Color',BG_AXES,'GridColor',[0 0 0],'GridAlpha',0.15);
        grid(ax,'on'); box(ax,'on'); view(ax,135,28);

        title(ax, sprintf('t=%d (\\rho_{soft}=%.2f)', tt+1, WDDBG.rho_soft_profile(tt+1)), ...
            'Color','k','FontWeight','bold');

        axis(ax,'vis3d'); axis(ax,'tight');
        xlim(ax,xlim_all); ylim(ax,ylim_all); zlim(ax,zlim_all);

        if isempty(Vpoly)
            text(ax,0.5,0.5,0.5,'∅','Units','normalized','FontSize',14,'HorizontalAlignment','center');
            continue;
        end

        scale = max(1, max(abs(Vpoly),[],'all'));
        Vpoly = uniquetol(Vpoly, MERGE_TOL*scale, 'ByRows', true);

        if size(Vpoly,1) >= 4
            try
                K = qhull3(Vpoly);
            catch
                K = [];
            end
        else
            K = [];
        end

        if ~isempty(K)
            patch('Faces',K,'Vertices',Vpoly,'FaceColor',LAV,'EdgeColor','none', ...
                  'FaceAlpha',0.50,'Parent',ax);
            Eedges = planar_boundary_edges(Vpoly, K, 1e-2, 5e-3*scale);
            for e = 1:size(Eedges,1)
                idx = Eedges(e,:);
                plot3(ax, Vpoly(idx,1), Vpoly(idx,2), Vpoly(idx,3), '-', ...
                    'Color',EDG,'LineWidth',0.6,'HandleVisibility','off');
            end
        end
    end
end

%% ======================== 14) 保存数据 ========================
WDDBG.params = struct();
WDDBG.params.dt        = dt;
WDDBG.params.eta_c     = eta_c;
WDDBG.params.eta_d     = eta_d;
WDDBG.params.rho_hv    = rho_hv;
WDDBG.params.eta_hv    = eta_hv;

WDDBG.params.Ebat_box  = Ebat_box;
WDDBG.params.Eh_box    = Eh_box;
WDDBG.params.Pgrid_box = Pgrid_box;
WDDBG.params.Pch_max   = Pch_max;
WDDBG.params.Pdis_max  = Pdis_max;
WDDBG.params.Phv_max   = Phv_max;
WDDBG.params.Pev_sta   = Pev_sta;
WDDBG.params.Rgrid     = Rgrid;
WDDBG.params.alpha_pv  = alpha_pv;
WDDBG.params.alpha_wt  = alpha_wt;

% 新增：多资源场景参数
WDDBG.params.k_bat     = k_bat;
WDDBG.params.k_hvac    = k_hvac;
WDDBG.params.k_ev      = k_ev;
WDDBG.params.k_res     = k_res;

WDDBG.params.base_Ebat_box = base_Ebat_box;
WDDBG.params.base_Pch_max  = base_Pch_max;
WDDBG.params.base_Pdis_max = base_Pdis_max;

WDDBG.params.base_Phv_max  = base_Phv_max;
WDDBG.params.base_C_th     = base_C_th;
WDDBG.params.base_T_ref    = base_T_ref;

WDDBG.params.base_Cev_box   = base_Cev_box;
WDDBG.params.base_Pev_sta   = base_Pev_sta;
WDDBG.params.base_Cev_floor = base_Cev_floor;
WDDBG.params.base_Cev_amp   = base_Cev_amp;

WDDBG.params.base_pv_peak = base_pv_peak;
WDDBG.params.base_wt_base = base_wt_base;
WDDBG.params.base_wt_amp  = base_wt_amp;
WDDBG.params.base_wt_bump = base_wt_bump;

WDDBG.params.Cev_box     = Cev_box;
WDDBG.params.Cev_cap     = Cev_cap;
WDDBG.params.Lev_seq     = Lev_seq;
WDDBG.params.Pv_seq      = Pv_seq;
WDDBG.params.Wt_seq      = Wt_seq;
WDDBG.params.Ld_seq      = Ld_seq;
WDDBG.params.H_seq       = H_seq;

WDDBG.params.WD        = WD;
WDDBG.params.ENABLE_INNOVATION = ENABLE_INNOVATION;
WDDBG.params.DROP_PURE_PGRID_LOWER = DROP_PURE_PGRID_LOWER;
WDDBG.params.ENABLE_POSTCHECK = ENABLE_POSTCHECK;
WDDBG.params.POSTCHECK_EVERY  = POSTCHECK_EVERY;
WDDBG.params.ORACLE_MODE = 'vio-optimizer_subgrad-original';

WDDBG.w_seq = w_seq;
WDDBG.time_total_all = toc(t_total_all);

output_mat_name = get_opt_local(user_opt,'mat_name','WDRO_FOR.mat');
save(fullfile(scriptPath, output_mat_name), 'WDDBG', 'Vcell', 'planes', 'ENABLE_INNOVATION', '-v7');
fprintf('Data Saved: %s\n', output_mat_name);

valid_step = ~isnan(WDDBG.time_step_total);
fprintf('\n================ Timing Summary ================\n');
fprintf('Total time               = %.2f s\n', WDDBG.time_total_all);
fprintf('Mean step time           = %.2f s\n', mean(WDDBG.time_step_total(valid_step)));
fprintf('Mean WD prep time        = %.2f s\n', mean(WDDBG.time_wd(valid_step)));
fprintf('Mean plane-filter time   = %.2f s\n', mean(WDDBG.time_plane_filter(valid_step)));
fprintf('Mean model-build time    = %.2f s\n', mean(WDDBG.time_model_build(valid_step)));
fprintf('Mean vio time            = %.2f s\n', mean(WDDBG.time_vio(valid_step)));
fprintf('Mean subgrad time        = %.2f s\n', mean(WDDBG.time_subgrad(valid_step)));
fprintf('Mean cut time            = %.2f s\n', mean(WDDBG.time_cut(valid_step)));
fprintf('Mean rehull time         = %.2f s\n', mean(WDDBG.time_rehull(valid_step)));
fprintf('Mean postcheck time      = %.2f s\n', mean(WDDBG.time_postcheck(valid_step)));
fprintf('Mean finalize time       = %.2f s\n', mean(WDDBG.time_finalize(valid_step)));
fprintf('Mean vio calls / step    = %.2f\n', mean(WDDBG.n_vio_eval(valid_step)));
fprintf('Mean subgrad calls/ step = %.2f\n', mean(WDDBG.n_subgrad_eval(valid_step)));
fprintf('================================================\n');

end

%% =======================================================================
%% vio optimizer：高频调用单独复用
function VIO = build_vio_optimizer_rootclean( ...
    w, sc_vec, WD_t, DUAL_NORM, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, ...
    planes_next, USE_WD_CTRL, opt)

xprev_p = sdpvar(3,1);

P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
x    = sdpvar(3,1); Psl  = sdpvar(1);

Ppv  = max(0,w(1));
Pwt  = max(0,w(2));
Ld   = w(3);
Ccap = max(0,w(4));
H    = w(5);
Lev  = max(0,w(6));

m_H   = wd_shrink([0 0 0 0 1 0],         sc_vec, WD_t, DUAL_NORM, 'soft');
m_ce  = wd_shrink([0 0 0 -1 0 0],        sc_vec, WD_t, DUAL_NORM, 'soft');
m_lev = wd_shrink([0 0 0 0 0 1],         sc_vec, WD_t, DUAL_NORM, 'soft');
m_pv  = wd_shrink([-alpha_pv 0 0 0 0 0], sc_vec, WD_t, DUAL_NORM, 'hard');
m_wt  = wd_shrink([0 -alpha_wt 0 0 0 0], sc_vec, WD_t, DUAL_NORM, 'hard');

balance = xprev_p(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);

F = [ ...
    (x(1)-xprev_p(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;
    (-x(1)+xprev_p(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;
    (x(2)-rho_hv*xprev_p(2) - (eta_hv*P_hv*dt + H)) <= Psl;
    (-x(2)+rho_hv*xprev_p(2) + (eta_hv*P_hv*dt + H)) <= Psl;
    balance <= Psl;
    -balance <= Psl;
    (x(3)-xprev_p(3)-Rgrid) <= Psl;
    (-x(3)+xprev_p(3)-Rgrid) <= Psl;

    (x(1)-xprev_p(1)-eta_c*Pch_max*dt) <= Psl;
    (-x(1)+xprev_p(1)-(dt/eta_d)*Pdis_max) <= Psl;
    (x(2)-rho_hv*xprev_p(2)-(H+eta_hv*Phv_max*dt) + m_H) <= Psl;
    (-x(2)+rho_hv*xprev_p(2)+H - m_H) <= Psl;

    x(1)-Ebat2_box(2) <= Psl;
    -x(1)+Ebat2_box(1) <= Psl;
    x(2)-Eh2_box(2) <= Psl;
    -x(2)+Eh2_box(1) <= Psl;
    x(3)-Pgrid2_box(2) <= Psl;
    -x(3)+Pgrid2_box(1) <= Psl;

    -P_ch <= Psl;
    -P_dis <= Psl;
    -P_hv <= Psl;
    P_hv-Phv_max <= Psl;
    -P_ev <= Psl;
    P_ev-Pev_sta <= Psl;
    -P_cpv <= Psl;
    -P_cwt <= Psl;
    -u <= Psl;
    u-1 <= Psl;
    Psl >= 0;
    P_ch-u*Pch_max <= Psl;
    P_dis-(1-u)*Pdis_max <= Psl ];

if USE_WD_CTRL
    F = [F;
        P_ev - Ccap <= Psl - m_ce;
        -P_ev + Lev <= Psl - m_lev;
        P_cpv - alpha_pv*Ppv <= Psl - m_pv;
        P_cwt - alpha_wt*Pwt <= Psl - m_wt];
else
    F = [F;
        P_ev - Ccap <= Psl;
        -P_ev + Lev <= Psl;
        P_cpv - alpha_pv*Ppv <= Psl;
        P_cwt - alpha_wt*Pwt <= Psl];
end

if ~isempty(planes_next)
    for p = 1:size(planes_next,1)
        F = [F; planes_next{p,1}'*x >= planes_next{p,2}];
    end
end

VIO = optimizer(F, Psl, opt, xprev_p, Psl);
end

function vio = oracle_vio_optimizer(xprev, VIO)
try
    out = VIO{xprev};
    vio = out;
    if isempty(vio) || ~isfinite(vio)
        vio = inf;
    end
catch
    vio = inf;
end
end

%% =======================================================================
function v = get_opt_local(s, name, default)
if isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

function m = wd_shrink(a, sc_vec, WD_t, mode, type)
v = (sc_vec(:)'.*a(:)')';

if strcmpi(type, 'soft')
    rho_local = WD_t.rho_soft_t;
else
    rho_local = WD_t.rho_inf_t;
end

if strcmpi(mode, 'combined')
    rho_1 = WD_t.rho_1_t;
    v_abs = abs(v);
    [v_sorted,~] = sort(v_abs,'descend');
    penalty = 0;
    budget = rho_1;
    for k = 1:length(v_sorted)
        if budget <= 1e-9, break; end
        alloc = min(budget, rho_local);
        penalty = penalty + alloc * v_sorted(k);
        budget = budget - alloc;
    end
    m = penalty;
elseif strcmpi(mode, 'l2')
    m = rho_local * norm(v,2);
else
    m = rho_local * norm(v,Inf);
end
end

function [ok,n,c,psl] = dualFeas_subgrad_wdro_rootclean(~, xprev, w, sc_vec, WD_t, DUAL_NORM, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, planes_next, USE_WD_CTRL, opt)

P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
x    = sdpvar(3,1); Psl  = sdpvar(1);

Ppv  = max(0,w(1));
Pwt  = max(0,w(2));
Ld   = w(3);
Ccap = max(0,w(4));
H    = w(5);
Lev  = max(0,w(6));

m_H   = wd_shrink([0 0 0 0 1 0],         sc_vec, WD_t, DUAL_NORM, 'soft');
m_ce  = wd_shrink([0 0 0 -1 0 0],        sc_vec, WD_t, DUAL_NORM, 'soft');
m_lev = wd_shrink([0 0 0 0 0 1],         sc_vec, WD_t, DUAL_NORM, 'soft');
m_pv  = wd_shrink([-alpha_pv 0 0 0 0 0], sc_vec, WD_t, DUAL_NORM, 'hard');
m_wt  = wd_shrink([0 -alpha_wt 0 0 0 0], sc_vec, WD_t, DUAL_NORM, 'hard');

balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);

g_eq = [ ...
    x(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d);
   -x(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d);
    x(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H);
   -x(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H);
    balance;
   -balance];

F_eq = (g_eq <= Psl);

g_ramp = [ ...
    x(3)-xprev(3)-Rgrid;
   -x(3)+xprev(3)-Rgrid];
F_ramp = (g_ramp <= Psl);

g_reach = [ ...
    x(1)-xprev(1)-eta_c*Pch_max*dt;
   -x(1)+xprev(1)-(dt/eta_d)*Pdis_max;
    x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt) + m_H;
   -x(2)+rho_hv*xprev(2)+H - m_H];
F_reach = (g_reach <= Psl);

F_box = [ ...
    x(1)-Ebat2_box(2) <= Psl;
   -x(1)+Ebat2_box(1) <= Psl;
    x(2)-Eh2_box(2) <= Psl;
   -x(2)+Eh2_box(1) <= Psl;
    x(3)-Pgrid2_box(2) <= Psl;
   -x(3)+Pgrid2_box(1) <= Psl ];

F_ctrl = [ ...
   -P_ch <= Psl;
   -P_dis <= Psl;
   -P_hv <= Psl;
    P_hv-Phv_max <= Psl;
   -P_ev <= Psl;
    P_ev-Pev_sta <= Psl;
   -P_cpv <= Psl;
   -P_cwt <= Psl;
   -u <= Psl;
    u-1 <= Psl;
    Psl >= 0;
    P_ch-u*Pch_max <= Psl;
    P_dis-(1-u)*Pdis_max <= Psl ];

if USE_WD_CTRL
    F_ctrl = [F_ctrl;
        P_ev - Ccap <= Psl - m_ce;
       -P_ev + Lev  <= Psl - m_lev;
        P_cpv - alpha_pv*Ppv <= Psl - m_pv;
        P_cwt - alpha_wt*Pwt <= Psl - m_wt];
else
    F_ctrl = [F_ctrl;
        P_ev - Ccap <= Psl;
       -P_ev + Lev  <= Psl;
        P_cpv - alpha_pv*Ppv <= Psl;
        P_cwt - alpha_wt*Pwt <= Psl];
end

F_plane = [];
if ~isempty(planes_next)
    for p = 1:size(planes_next,1)
        F_plane = [F_plane; planes_next{p,1}'*x >= planes_next{p,2}];
    end
end

F = [F_eq; F_ramp; F_reach; F_box; F_ctrl; F_plane];
optimize(F, Psl, opt);

psl = value(Psl);
if isempty(psl) || ~isfinite(psl)
    ok = false; n = [0;0;1]; c = inf; psl = inf; return;
end

ok = (psl <= 1e-6);
if ok
    n = []; c = []; return;
end

gamma_eq    = max(value(dual(F_eq)),0);
gamma_ramp  = max(value(dual(F_ramp)),0);
gamma_reach = max(value(dual(F_reach)),0);

Cprev_eq = [ ...
   -1 0 0;
    1 0 0;
    0 -rho_hv 0;
    0  rho_hv 0;
    0 0 1;
    0 0 -1 ];

Cprev_ramp = [ ...
    0 0 -1;
    0 0  1 ];

Cprev_reach = [ ...
   -1 0 0;
    1 0 0;
    0 -rho_hv 0;
    0  rho_hv 0 ];

gsub = Cprev_eq.'*gamma_eq + Cprev_ramp.'*gamma_ramp + Cprev_reach.'*gamma_reach;
n = -gsub;
c = -gsub.'*xprev + psl;
end

function planes = hull_to_planes(V, MERGE_TOL)
planes = {};
if size(V,1) < 4, return; end

V = sanitize_points_for_hull(V, MERGE_TOL);
if size(V,1) < 4, return; end

try
    K = qhull3(V);
catch
    return;
end
if isempty(K), return; end

ctr = mean(V,1).';
tol_c = max(1,max(abs(V),[],'all')) * MERGE_TOL;

for i = 1:size(K,1)
    tri = V(K(i,:),:);
    e1  = tri(2,:)-tri(1,:);
    e2  = tri(3,:)-tri(1,:);
    e3  = tri(3,:)-tri(2,:);
    n0  = cross(e1,e2);
    nn  = norm(n0);

    edge_scale = max([norm(e1), norm(e2), norm(e3), 1]);
    if nn < 1e-10 * edge_scale^2
        continue;
    end

    n = (n0./nn).';
    c = n.'*tri(1,:).';

    if (n.'*ctr - c) < 0
        n = -n; c = -c;
    end

    merged = false;
    for j = 1:size(planes,1)
        nj = planes{j,1};
        cj = planes{j,2};
        if norm(n-nj) < 1e-9 && abs(c-cj) < tol_c
            merged = true; break;
        end
        if norm(n+nj) < 1e-9 && abs(c+cj) < tol_c
            merged = true; break;
        end
    end

    if ~merged
        planes(end+1,:) = {n,c}; %#ok<AGROW>
    end
end
end

function Vnew = cutPoly(V, n, c, MERGE_TOL)
if isempty(V), Vnew = V; return; end

scale = max(1,max(abs(V),[],'all'));
tol = 1e-9 * scale;
d = V*n - c;

if all(d >= -tol)
    Vnew = V; return;
end
if all(d <= tol)
    Vnew = []; return;
end

V_keep = V(d >= -tol,:);

try
    K = qhull3(V);
    edges = sort([K(:,[1 2]); K(:,[1 3]); K(:,[2 3])],2);
    edges = unique(edges,'rows');
catch
    edges = nchoosek(1:size(V,1),2);
end

inters = [];
for k = 1:size(edges,1)
    i = edges(k,1); j = edges(k,2);
    di = d(i); dj = d(j);
    if di*dj < -tol^2
        tau = di / (di - dj);
        P = V(i,:) + tau*(V(j,:)-V(i,:));
        inters = [inters; P]; %#ok<AGROW>
    end
end

Vcand = uniquetol([V_keep; inters], MERGE_TOL*scale, 'ByRows', true);
Vcand = sanitize_points_for_hull(Vcand, MERGE_TOL);

if size(Vcand,1) >= 4
    try
        Kh = qhull3(Vcand);
        if ~isempty(Kh)
            Vnew = unique(Vcand(unique(Kh),:),'rows');
        else
            Vnew = Vcand;
        end
    catch
        Vnew = Vcand;
    end
else
    Vnew = Vcand;
end
end

function E = planar_boundary_edges(V, K, tol_n, tol_c)
if nargin < 3 || isempty(tol_n), tol_n = 1e-2; end
if nargin < 4 || isempty(tol_c)
    max_val = max(abs(V),[],'all');
    if isempty(max_val), max_val = 1; end
    tol_c = 1e-3 * max(1, max_val);
end

ctr = mean(V,1).';
F = size(K,1);

n_list = zeros(F,3);
c_list = zeros(F,1);
valid  = true(F,1);

for i = 1:F
    tri = V(K(i,:),:);
    e1 = tri(2,:) - tri(1,:);
    e2 = tri(3,:) - tri(1,:);
    n  = cross(e1,e2);
    nn = norm(n);
    if nn < 1e-12
        valid(i) = false;
        continue;
    end
    n = (n ./ nn).';
    c = n.' * tri(1,:).';
    if (n.'*ctr - c) < 0
        n = -n; c = -c;
    end
    n_list(i,:) = n.';
    c_list(i)   = c;
end

K = K(valid,:);
n_list = n_list(valid,:);
c_list = c_list(valid);

clusters = {};
n_ref = [];
c_ref = [];

for i = 1:size(K,1)
    n = n_list(i,:).';
    c = c_list(i);
    assigned = false;
    for g = 1:numel(clusters)
        if norm(n - n_ref(:,g)) < tol_n && abs(c - c_ref(g)) < tol_c
            clusters{g}(end+1) = i; assigned = true; break;
        end
        if norm(n + n_ref(:,g)) < tol_n && abs(c + c_ref(g)) < tol_c
            clusters{g}(end+1) = i; assigned = true; break;
        end
    end
    if ~assigned
        clusters{end+1} = i; %#ok<AGROW>
        n_ref(:,end+1) = n; %#ok<AGROW>
        c_ref(end+1)   = c; %#ok<AGROW>
    end
end

E_all = [];
for g = 1:numel(clusters)
    Kg = K(clusters{g},:);
    edges_g = sort([Kg(:,[1 2]); Kg(:,[1 3]); Kg(:,[2 3])],2);
    [edges_u,~,ic] = unique(edges_g,'rows','stable');
    cnt = accumarray(ic,1);
    boundary = edges_u(cnt==1,:);
    E_all = [E_all; boundary]; %#ok<AGROW>
end

if isempty(E_all)
    E = zeros(0,2);
else
    E = unique(E_all,'rows');
end
end

function K = qhull3(V)
V = double(V);
if size(V,1) < 4
    K = [];
    return;
end
V = unique(V,'rows');

try
    K = convhulln(V, {'QJ','QbB','Qx'});
catch
    try
        K = convhulln(V, {'QJ','QbB'});
    catch
        try
            K = convhulln(V, {'QJ'});
        catch
            try
                K = convhulln(V);
            catch
                K = [];
            end
        end
    end
end
end

function keep = plane_active_in_box(n,c,box,slack_thr)
xbest = [ ...
    (n(1)>=0)*box(1,2) + (n(1)<0)*box(1,1);
    (n(2)>=0)*box(2,2) + (n(2)<0)*box(2,1);
    (n(3)>=0)*box(3,2) + (n(3)<0)*box(3,1) ];
slack = n.'*xbest - c;
keep  = slack < slack_thr;
end

function V2 = reconvexify_dir(V, Kmax)
dirs = [];
B = [-1 0 1];
for a = B
    for b = B
        for c = B
            if a==0 && b==0 && c==0, continue; end
            d = [a b c];
            d = d / norm(d);
            dirs = [dirs; d]; %#ok<AGROW>
        end
    end
end
dirs = unique(round(dirs,6),'rows');

try
    Kh = qhull3(V);
    if ~isempty(Kh)
        verts = unique(V(unique(Kh),:),'rows');
    else
        verts = unique(V,'rows');
    end
catch
    verts = unique(V,'rows');
end

picks = zeros(0,3);
for i = 1:size(dirs,1)
    [~,idx] = max(verts*dirs(i,:)');
    picks(end+1,:) = verts(idx,:); %#ok<AGROW>
end
picks = unique(picks,'rows');

try
    Kh = qhull3(picks);
    if ~isempty(Kh)
        V2 = unique(picks(unique(Kh),:),'rows');
    else
        V2 = picks;
    end
catch
    V2 = picks;
end

if size(V2,1) > Kmax
    rng(1);
    sel = randperm(size(V2,1),Kmax);
    V2 = V2(sel,:);
end
end

function V2 = sanitize_points_for_hull(V, MERGE_TOL)
if isempty(V)
    V2 = V; return;
end

scale = max(1, max(abs(V),[],'all'));
V2 = uniquetol(V, MERGE_TOL*scale, 'ByRows', true);

span = max(V2,[],1) - min(V2,[],1);
tiny = span < 1e-8*scale;
if any(tiny)
    mu = mean(V2(:,tiny),1);
    V2(:,tiny) = repmat(mu,size(V2,1),1);
end
end

function Xi = wd_local_synth(w_nom, WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box)
Ns   = WD.Nsamp;
s_pv = max(1,w_nom(1))*WD.sig_rel_pv;
s_wt = max(1,w_nom(2))*WD.sig_rel_wt;
s_ld = WD.sig_abs_ld;
s_ce = WD.sig_abs_ce;
s_h  = WD.sig_abs_h;
s_lv = WD.sig_abs_lev;

S = diag([s_pv, s_wt, s_ld, s_ce, s_h, s_lv]);
R = WD.R;
if size(R,1) ~= 6
    R = eye(6);
end

Sigma = S * R * S.';
A = (Sigma + Sigma.')/2 + 1e-12*eye(6);

[U,pd] = chol(A,'lower');
if pd > 0
    U = chol(diag(max(diag(A),1e-9)),'lower');
end

Z  = randn(Ns,6) * U.';
Xi = w_nom(:).' + Z;

boxes = [Pv_box; Wt_box; Ld_box; Ce_box; H_box; Lev_box];
for k = 1:6
    Xi(:,k) = min(max(Xi(:,k), boxes(k,1)), boxes(k,2));
end
end

function sc = wd_scale_from_samples(Xi, w_nom, WD)
D = Xi - w_nom(:).';
switch lower(WD.scale)
    case 'mad'
        c = 1.4826;
        med = median(D,1);
        sc = c * median(abs(D - med), 1);
    case 'iqr'
        q75 = prc_local(D,75);
        q25 = prc_local(D,25);
        sc = (q75 - q25) / 1.349;
    otherwise
        sc = std(D,0,1);
end
sc = max(sc,1e-6);
end

function q = prc_local(X,pct)
[n,d] = size(X);
q = zeros(1,d);
alph = pct/100;
for j = 1:d
    x = sort(X(:,j));
    k = max(1, min(n, ceil(alph*n)));
    q(j) = x(k);
end
end

function M = allcomb(a,b,c)
[A,B,C] = ndgrid(a,b,c);
M = [A(:) B(:) C(:)];
end