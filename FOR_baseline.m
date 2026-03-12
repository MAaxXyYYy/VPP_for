function region_reservation_convhull_recursive_light(user_opt)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% region_reservation_convhull_recursive_light.m
%
% 轻量递归凸包基线（弱基线 / low-budget baseline）
%
% 目的：
%   - 作为“递归同口径”的弱 baseline
%   - 保留 backward recursion（使用 planes_{t+1}）
%   - 但不使用切平面迭代 / subgradient / 自适应加方向
%   - 默认方向数少、预算低、无工程增强
%
% 特点：
%   1) backward recursion：t = N:-1:1
%   2) 用 planes_{t+1} 约束 xnext 落入下一时段运行域
%   3) 每个时段只做：
%        Phase-I seed + 少量固定方向支撑点 + convex hull
%   4) 不做：
%        - cut-plane
%        - subgradient
%        - active-plane screening
%        - random adaptive refinement
%        - WDRO / RO 收缩
%
% 建议定位：
%   - 作为“轻量 baseline / 弱基线”
%   - 不建议作为 strongest baseline 主结论
%
% 典型调用：
%   region_reservation_convhull_recursive_light(struct( ...
%       'mat_name','LIGHT_CH.mat', ...
%       'csv_name','LIGHT_CH.csv', ...
%       'do_plot',true));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if nargin < 1
    user_opt = struct();
end

clc;
rng(get_opt_local(user_opt,'seed',1));
t_total = tic;

[scriptPath, ~, ~] = fileparts(mfilename('fullpath'));
if isempty(scriptPath), scriptPath = pwd; end

fprintf('>>> 当前模式：【轻量递归凸包基线 | low-budget recursive convhull baseline】\n');

%% ======================== 0) 基本参数 ========================
ENABLE_INNOVATION = false;

N    = get_opt_local(user_opt,'N',24);
dt   = get_opt_local(user_opt,'dt',1.0);
hr   = 0:(N-1);

%% ======================== 1) PCC ========================
Pimp_max  = 16000;
Pexp_max  = 14000;
Pgrid_box = [-Pexp_max, Pimp_max];
Rgrid     = 10000;

%% ======================== 2) BESS ========================
eta_c    = 0.95;
eta_d    = 0.95;
Ebat_box = [500 20000];
Pch_max  = 5000;
Pdis_max = 5000;

%% ======================== 3) HVAC ========================
rho_hv  = 0.94;
eta_hv  = 3.50;
Phv_max = 5000;

T_ref = 30;
C_th  = 6000;

is_day   = (hr>=8  & hr<=18);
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

Eh_box = [max(0, floor(min(Ehv_min)-200)), ceil(max(Ehv_max)+200)];

H_day  = -350 * exp(-0.5*((hr-15)./3.0).^2);
H_morn = +50  * exp(-0.5*((hr-6 )./2.5).^2);
H_tail = -40  * exp(-0.5*((hr-19)./1.5).^2);
H_seq  = H_morn + H_day + H_tail;

%% ======================== 4) EV ========================
Cev_box   = [0 4500];
Pev_sta   = 4000;
Cev_floor = 1500;
Cev_amp   = 2500;

shape = zeros(size(hr));
mask = (hr>=7 & hr<=22);
shape(mask) = sin((pi/(22-7))*(hr(mask)-7));

boost = ones(size(hr));
boost(hr>=11 & hr<=16) = 1.15;

Cev_cap = (Cev_floor + Cev_amp .* shape) .* boost;
Cev_cap = min(max(Cev_cap, Cev_box(1)), Cev_box(2));

beta_ev = 0.08*ones(1,N);
beta_ev(is_day)  = 0.42;
beta_ev(is_even) = 0.12;
Lev_seq = beta_ev .* Cev_cap;

%% ======================== 5) PV / WT / Load ========================
alpha_pv = 0.35;
alpha_wt = 0.35;

pv_peak = 16500; mu = 12.3; sig = 3.1;
Pv_seq = pv_peak * exp(-0.5*((hr-mu)/sig).^2);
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

w_seq = [Pv_seq; Wt_seq; Ld_seq; Cev_cap; H_seq; Lev_seq];

%% ======================== 6) 轻量 baseline 参数 ========================
USE_AXIS6  = true;
USE_DIAG8  = false;
USE_CUBE26 = false;
N_DIR_RAND = 30;
POINT_CAP  = 100;
REDUCE_DIRS = 40;
OBJ_PSL_W = 1e-8;

%% ======================== 7) 求解器设置 ========================
FEAS_TOL  = get_opt_local(user_opt,'FEAS_TOL',5e-3);
MERGE_TOL = get_opt_local(user_opt,'MERGE_TOL',1e-6);

SOLVER = get_opt_local(user_opt,'solver','cplex');
opt = sdpsettings('solver',SOLVER,'verbose',0,'cachesolvers',1);

switch lower(SOLVER)
    case 'cplex'
        opt.cplex.display   = 0;
        opt.cplex.timelimit = get_opt_local(user_opt,'timelimit',10);
    case 'gurobi'
        opt.gurobi.OutputFlag = 0;
        opt.gurobi.TimeLimit  = get_opt_local(user_opt,'timelimit',10);
end

%% ======================== 8) 容器 ========================
Vcell  = cell(N+1,1);
planes = cell(N+1,1);

WDDBG = struct();
WDDBG.sc               = zeros(6,N);
WDDBG.eps              = zeros(6,N);
WDDBG.Xi               = cell(1,N);
WDDBG.vol_idx          = zeros(1,N);
WDDBG.rho_inf_profile  = zeros(1,N);
WDDBG.rho_soft_profile = zeros(1,N);
WDDBG.rho_1_profile    = zeros(1,N);
WDDBG.rho_profile      = zeros(1,N);
WDDBG.pure_pg_stat     = table();

WDDBG.time_step_total  = nan(1,N);
WDDBG.time_seed        = nan(1,N);
WDDBG.time_support     = nan(1,N);
WDDBG.time_post        = nan(1,N);
WDDBG.time_total_all   = nan;

WDDBG.seed_psl         = nan(1,N);
WDDBG.num_support_ok   = nan(1,N);
WDDBG.num_support_dir  = nan(1,N);

%% ======================== 9) 终端域（物理盒） ========================
Ehv_box_N = [max(0,Ehv_min(N)), Ehv_max(N)];
Vcell{N+1}  = make_box_vertices(Ebat_box, Ehv_box_N, Pgrid_box);
planes{N+1} = hull_to_planes_ge(Vcell{N+1}, MERGE_TOL);

%% ======================== 10) backward recursion ========================
for t = N:-1:1
    t_step = tic;

    fprintf('\n================ Time step t = %d ================\n', t);

    w_nom = w_seq(:,t);

    % 当前状态盒
    Ebat_prev_box  = Ebat_box;
    Ehv_prev_box   = [max(0,Ehv_min(t)), Ehv_max(t)];
    Pgrid_prev_box = Pgrid_box;

    % 下一时段物理盒
    if t < N
        Ehv_next_box = [max(0,Ehv_min(t+1)), Ehv_max(t+1)];
    else
        Ehv_next_box = [max(0,Ehv_min(t)), Ehv_max(t)];
    end
    Ebat_next_box  = Ebat_box;
    Pgrid_next_box = Pgrid_box;

    planes_next = planes{t+1};

    %% -------- A. Phase-I：可行 seed --------
    t_seed = tic;
    [x_seed, psl_seed, ok_seed] = solve_phase1_seed_recursive_light( ...
        w_nom, planes_next, ...
        eta_c, eta_d, rho_hv, eta_hv, dt, ...
        Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
        alpha_pv, alpha_wt, ...
        Ebat_prev_box, Ehv_prev_box, Pgrid_prev_box, ...
        Ebat_next_box, Ehv_next_box, Pgrid_next_box, ...
        FEAS_TOL, opt);

    WDDBG.time_seed(t) = toc(t_seed);
    WDDBG.seed_psl(t)  = psl_seed;

    fprintf('-- phase-I seed: psl=%.4g, ok=%d\n', psl_seed, ok_seed);

    if ~ok_seed
        Vcell{t} = [];
        planes{t} = {};
        WDDBG.time_support(t)    = 0;
        WDDBG.time_post(t)       = 0;
        WDDBG.time_step_total(t) = toc(t_step);
        fprintf('Converged at t=%d: |V|=0, step_time=%.2fs\n', ...
            t, WDDBG.time_step_total(t));
        continue;
    end

    %% -------- B. 少量固定方向支撑点 --------
    t_support = tic;
    dirs = make_light_directions(USE_AXIS6, USE_DIAG8, USE_CUBE26, N_DIR_RAND);

    Xsup = x_seed(:).';
    n_ok = 0;

    for k = 1:size(dirs,1)
        d = dirs(k,:).';
        [xk, okk] = solve_support_point_recursive_light( ...
            d, w_nom, planes_next, ...
            eta_c, eta_d, rho_hv, eta_hv, dt, ...
            Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
            alpha_pv, alpha_wt, ...
            Ebat_prev_box, Ehv_prev_box, Pgrid_prev_box, ...
            Ebat_next_box, Ehv_next_box, Pgrid_next_box, ...
            FEAS_TOL, OBJ_PSL_W, opt);

        if okk
            Xsup(end+1,:) = xk(:).'; %#ok<AGROW>
            n_ok = n_ok + 1;
        end
    end

    WDDBG.time_support(t)    = toc(t_support);
    WDDBG.num_support_ok(t)  = n_ok;
    WDDBG.num_support_dir(t) = size(dirs,1);

    fprintf('-- support search |dirs|=%d, ok=%d\n', size(dirs,1), n_ok);

    %% -------- C. Convex hull --------
    t_post = tic;

    Vcand = unique_rows_tol(Xsup, MERGE_TOL);

    if size(Vcand,1) > POINT_CAP
        Vcand = support_point_reduce_light(Vcand, POINT_CAP, REDUCE_DIRS, MERGE_TOL);
    end

    if size(Vcand,1) >= 4
        try
            K = convhulln(Vcand);
            Vprev = unique_rows_tol(Vcand(unique(K),:), MERGE_TOL);
        catch
            Vprev = Vcand;
        end
    else
        Vprev = Vcand;
    end

    Vcell{t} = Vprev;

    if size(Vprev,1) >= 4
        planes{t} = hull_to_planes_ge(Vprev, MERGE_TOL);
    else
        planes{t} = {};
    end

    WDDBG.time_post(t)       = toc(t_post);
    WDDBG.time_step_total(t) = toc(t_step);

    fprintf('Converged at t=%d: |V|=%d, seed_psl=%.4g, support_ok=%d, step_time=%.2fs\n', ...
        t, size(Vcell{t},1), psl_seed, n_ok, WDDBG.time_step_total(t));
end

%% ======================== 11) 平面诊断 ========================
pure_pg_stat = table('Size',[0 6], ...
    'VariableTypes',{'double','double','double','double','double','double'}, ...
    'VariableNames',{'t','ratio_pg','aEbat','aEhv','aPgrid','b'});

for tt = 1:N
    P = planes{tt};
    if isempty(P), continue; end
    for p = 1:size(P,1)
        n = P{p,1};
        c = P{p,2};
        a = n(:).';
        b = c;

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
        rows3d(end+1,:) = {tt, n(1), n(2), n(3), c}; %#ok<AGROW>
    end
end

if ~isempty(rows3d)
    fname = get_opt_local(user_opt,'csv_name','LIGHT_CH.csv');
    T3 = cell2table(rows3d,'VariableNames',{'t','a_Ebat','a_Ehv','a_Pgrid','b'});
    writetable(T3, fullfile(scriptPath, fname));
    fprintf('CSV Saved: %s\n', fullfile(scriptPath, fname));
else
    fprintf('CSV not saved because no planes were generated.\n');
end

%% ======================== 13) 可视化 ========================
if get_opt_local(user_opt,'do_plot',true)
    BG_FIG  = [0.94 0.94 0.94];
    BG_AXES = [1.00 1.00 1.00];
    LAV     = [0.72 0.70 0.96];
    EDG     = [0.40 0.40 0.65];

    figure('Name','Light Recursive ConvHull Baseline', ...
           'Position',[60 60 1400 860], ...
           'Color',BG_FIG);

    cols = ceil(sqrt(N));
    rows = ceil(N/cols);

    allPts = [];
    for k = 1:N
        if ~isempty(Vcell{k})
            allPts = [allPts; Vcell{k}]; %#ok<AGROW>
        end
    end
    if isempty(allPts), allPts = [0 0 0]; end

    xlim_all = [min(allPts(:,1)) max(allPts(:,1))];
    ylim_all = [min(allPts(:,2)) max(allPts(:,2))];
    zlim_all = [min(allPts(:,3)) max(allPts(:,3))];

    if abs(diff(xlim_all)) < 1e-9, xlim_all = xlim_all + [-1 1]; end
    if abs(diff(ylim_all)) < 1e-9, ylim_all = ylim_all + [-1 1]; end
    if abs(diff(zlim_all)) < 1e-9, zlim_all = zlim_all + [-1 1]; end

    for tt = 1:N
        Vpoly = Vcell{tt};
        ax = subplot(rows, cols, tt); hold(ax,'on');

        set(ax,'Color',BG_AXES,'GridColor',[0 0 0],'GridAlpha',0.15);
        grid(ax,'on'); box(ax,'on'); view(ax,135,28);
        title(ax, sprintf('t=%d', tt), 'Color','k','FontWeight','bold');

        axis(ax,'vis3d');
        xlim(ax,xlim_all); ylim(ax,ylim_all); zlim(ax,zlim_all);
        xlabel(ax,'E_{bat}');
        ylabel(ax,'E_{hv}');
        zlabel(ax,'P_{grid}');

        if isempty(Vpoly)
            text(ax,0.5,0.5,0.5,'\emptyset', ...
                'Units','normalized','FontSize',14,...
                'HorizontalAlignment','center');
            continue;
        end

        if size(Vpoly,1) >= 4
            try
                K = convhulln(Vpoly);
            catch
                K = [];
            end
        else
            K = [];
        end

        if ~isempty(K)
            patch('Faces',K,'Vertices',Vpoly, ...
                  'FaceColor',LAV,'EdgeColor','none', ...
                  'FaceAlpha',0.50,'Parent',ax);

            Eedges = triangulation_edges_classic(K);
            for e = 1:size(Eedges,1)
                idx = Eedges(e,:);
                plot3(ax, Vpoly(idx,1), Vpoly(idx,2), Vpoly(idx,3), '-', ...
                    'Color',EDG,'LineWidth',0.6,'HandleVisibility','off');
            end
        else
            scatter3(ax, Vpoly(:,1), Vpoly(:,2), Vpoly(:,3), 18, ...
                'MarkerFaceColor',EDG,'MarkerEdgeColor',EDG);
        end
    end
end

%% ======================== 14) 保存数据 ========================
WDDBG.params = struct();
WDDBG.params.N         = N;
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
WDDBG.params.WD        = struct();
WDDBG.params.ENABLE_INNOVATION = ENABLE_INNOVATION;

WDDBG.params.CLASSIC_PURE   = false;
WDDBG.params.LIGHT_BASELINE = true;
WDDBG.params.BASELINE_TAG   = 'LOW_BUDGET_RECURSIVE_CONVHULL';

WDDBG.params.Tmin    = Tmin;
WDDBG.params.Tmax    = Tmax;
WDDBG.params.Ehv_min = Ehv_min;
WDDBG.params.Ehv_max = Ehv_max;

WDDBG.params.USE_AXIS6  = USE_AXIS6;
WDDBG.params.USE_DIAG8  = USE_DIAG8;
WDDBG.params.USE_CUBE26 = USE_CUBE26;
WDDBG.params.N_DIR_RAND = N_DIR_RAND;
WDDBG.params.POINT_CAP  = POINT_CAP;

WDDBG.w_seq = w_seq;
WDDBG.time_total_all = toc(t_total);

output_mat_name = get_opt_local(user_opt,'mat_name','LIGHT_CH.mat');
save(fullfile(scriptPath, output_mat_name), ...
     'WDDBG', 'Vcell', 'planes', 'ENABLE_INNOVATION', '-v7');

fprintf('Data Saved: %s\n', fullfile(scriptPath, output_mat_name));

fprintf('\n================ Summary =================\n');
fprintf('Light recursive ConvHull total time = %.2f s\n', WDDBG.time_total_all);
fprintf('Mean step time                     = %.2f s\n', mean(WDDBG.time_step_total(~isnan(WDDBG.time_step_total))));
fprintf('Mean phase-I time                  = %.2f s\n', mean(WDDBG.time_seed(~isnan(WDDBG.time_seed))));
fprintf('Mean support-search time           = %.2f s\n', mean(WDDBG.time_support(~isnan(WDDBG.time_support))));
fprintf('Mean postprocess time              = %.2f s\n', mean(WDDBG.time_post(~isnan(WDDBG.time_post))));
fprintf('==========================================\n');

end

%% =======================================================================
function [x_seed, psl_opt, ok] = solve_phase1_seed_recursive_light( ...
    w, planes_next, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, ...
    Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, ...
    Ebat_prev_box,Ehv_prev_box,Pgrid_prev_box, ...
    Ebat_next_box,Ehv_next_box,Pgrid_next_box, ...
    FEAS_TOL, opt)

xprev = sdpvar(3,1);
P_ch  = sdpvar(1);
P_dis = sdpvar(1);
P_hv  = sdpvar(1);
P_ev  = sdpvar(1);
P_cpv = sdpvar(1);
P_cwt = sdpvar(1);
u     = sdpvar(1);
xnext = sdpvar(3,1);
Psl   = sdpvar(1);

[Ppv,Pwt,Ld,Ccap,H,Lev] = unpack_w(w);

balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + ...
          (Ppv - P_cpv) + (Pwt - P_cwt);

F = [ ...
    xprev(1) >= Ebat_prev_box(1);  xprev(1) <= Ebat_prev_box(2);
    xprev(2) >= Ehv_prev_box(1);   xprev(2) <= Ehv_prev_box(2);
    xprev(3) >= Pgrid_prev_box(1); xprev(3) <= Pgrid_prev_box(2);

    (xnext(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;
    (-xnext(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;

    (xnext(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H)) <= Psl;
    (-xnext(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H)) <= Psl;

    balance <= Psl;
    -balance <= Psl;

    (xnext(3)-xprev(3)-Rgrid) <= Psl;
    (-xnext(3)+xprev(3)-Rgrid) <= Psl;

    (xnext(1)-xprev(1)-eta_c*Pch_max*dt) <= Psl;
    (-xnext(1)+xprev(1)-(dt/eta_d)*Pdis_max) <= Psl;
    (xnext(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt)) <= Psl;
    (-xnext(2)+rho_hv*xprev(2)+H) <= Psl;

    xnext(1) >= Ebat_next_box(1);  xnext(1) <= Ebat_next_box(2);
    xnext(2) >= Ehv_next_box(1);   xnext(2) <= Ehv_next_box(2);
    xnext(3) >= Pgrid_next_box(1); xnext(3) <= Pgrid_next_box(2);

    0 <= P_ch  <= Pch_max;
    0 <= P_dis <= Pdis_max;
    0 <= P_hv  <= Phv_max;
    0 <= P_ev  <= Pev_sta;
    0 <= P_cpv <= alpha_pv*Ppv;
    0 <= P_cwt <= alpha_wt*Pwt;
    0 <= u <= 1;

    P_ch  <= u*Pch_max + Psl;
    P_dis <= (1-u)*Pdis_max + Psl;

    P_ev  <= Ccap + Psl;
    P_ev  >= Lev  - Psl;

    Psl >= 0
    ];

if ~isempty(planes_next)
    for p = 1:size(planes_next,1)
        n = planes_next{p,1};
        c = planes_next{p,2};
        F = [F; c - n(:).'*xnext <= Psl]; %#ok<AGROW>
    end
end

diagnostics = optimize(F, Psl, opt);

psl_opt = value(Psl);
if isempty(psl_opt) || ~isfinite(psl_opt)
    psl_opt = inf;
end

if diagnostics.problem ~= 0 || psl_opt > FEAS_TOL
    x_seed = [NaN;NaN;NaN];
    ok = false;
    return;
end

x_seed = value(xprev);
ok = ~isempty(x_seed) && all(isfinite(x_seed));
if ~ok
    x_seed = [NaN;NaN;NaN];
end
end

%% =======================================================================
function [x_star, ok] = solve_support_point_recursive_light( ...
    d, w, planes_next, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, ...
    Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, ...
    Ebat_prev_box,Ehv_prev_box,Pgrid_prev_box, ...
    Ebat_next_box,Ehv_next_box,Pgrid_next_box, ...
    FEAS_TOL, OBJ_PSL_W, opt)

xprev = sdpvar(3,1);
P_ch  = sdpvar(1);
P_dis = sdpvar(1);
P_hv  = sdpvar(1);
P_ev  = sdpvar(1);
P_cpv = sdpvar(1);
P_cwt = sdpvar(1);
u     = sdpvar(1);
xnext = sdpvar(3,1);
Psl   = sdpvar(1);

[Ppv,Pwt,Ld,Ccap,H,Lev] = unpack_w(w);

balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + ...
          (Ppv - P_cpv) + (Pwt - P_cwt);

F = [ ...
    xprev(1) >= Ebat_prev_box(1);  xprev(1) <= Ebat_prev_box(2);
    xprev(2) >= Ehv_prev_box(1);   xprev(2) <= Ehv_prev_box(2);
    xprev(3) >= Pgrid_prev_box(1); xprev(3) <= Pgrid_prev_box(2);

    (xnext(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;
    (-xnext(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;

    (xnext(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H)) <= Psl;
    (-xnext(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H)) <= Psl;

    balance <= Psl;
    -balance <= Psl;

    (xnext(3)-xprev(3)-Rgrid) <= Psl;
    (-xnext(3)+xprev(3)-Rgrid) <= Psl;

    (xnext(1)-xprev(1)-eta_c*Pch_max*dt) <= Psl;
    (-xnext(1)+xprev(1)-(dt/eta_d)*Pdis_max) <= Psl;
    (xnext(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt)) <= Psl;
    (-xnext(2)+rho_hv*xprev(2)+H) <= Psl;

    xnext(1) >= Ebat_next_box(1);  xnext(1) <= Ebat_next_box(2);
    xnext(2) >= Ehv_next_box(1);   xnext(2) <= Ehv_next_box(2);
    xnext(3) >= Pgrid_next_box(1); xnext(3) <= Pgrid_next_box(2);

    0 <= P_ch  <= Pch_max;
    0 <= P_dis <= Pdis_max;
    0 <= P_hv  <= Phv_max;
    0 <= P_ev  <= Pev_sta;
    0 <= P_cpv <= alpha_pv*Ppv;
    0 <= P_cwt <= alpha_wt*Pwt;
    0 <= u <= 1;

    P_ch  <= u*Pch_max + Psl;
    P_dis <= (1-u)*Pdis_max + Psl;

    P_ev  <= Ccap + Psl;
    P_ev  >= Lev  - Psl;

    0 <= Psl <= FEAS_TOL
    ];

if ~isempty(planes_next)
    for p = 1:size(planes_next,1)
        n = planes_next{p,1};
        c = planes_next{p,2};
        F = [F; c - n(:).'*xnext <= Psl]; %#ok<AGROW>
    end
end

obj = -d(:).'*xprev + OBJ_PSL_W*Psl;
diagnostics = optimize(F, obj, opt);

x_star = value(xprev);
psl    = value(Psl);

ok = diagnostics.problem == 0 && ...
     ~isempty(x_star) && all(isfinite(x_star)) && ...
     ~isempty(psl) && isfinite(psl) && psl <= FEAS_TOL + 1e-8;
end

%% =======================================================================
function [Ppv,Pwt,Ld,Ccap,H,Lev] = unpack_w(w)
Ppv  = max(0,w(1));
Pwt  = max(0,w(2));
Ld   = w(3);
Ccap = max(0,w(4));
H    = w(5);
Lev  = max(0,w(6));
end

function dirs = make_light_directions(USE_AXIS6, USE_DIAG8, USE_CUBE26, N_DIR_RAND)
dirs = zeros(0,3);

if USE_AXIS6
    E = [ 1 0 0;
         -1 0 0;
          0 1 0;
          0 -1 0;
          0 0 1;
          0 0 -1 ];
    dirs = [dirs; E]; %#ok<AGROW>
end

if USE_DIAG8
    D = [ 1  1  1;
          1  1 -1;
          1 -1  1;
          1 -1 -1;
         -1  1  1;
         -1  1 -1;
         -1 -1  1;
         -1 -1 -1];
    D = D ./ vecnorm(D,2,2);
    dirs = [dirs; D]; %#ok<AGROW>
end

if USE_CUBE26
    B = [-1 0 1];
    for a = B
        for b = B
            for c = B
                if a==0 && b==0 && c==0, continue; end
                v = [a b c];
                dirs(end+1,:) = v / norm(v); %#ok<AGROW>
            end
        end
    end
end

if N_DIR_RAND > 0
    Z = randn(N_DIR_RAND,3);
    Z = Z ./ max(vecnorm(Z,2,2),1e-12);
    dirs = [dirs; Z]; %#ok<AGROW>
end

dirs = unique(round(dirs,8),'rows');
end

function V2 = support_point_reduce_light(V, Kmax, Ndir, tol)
if size(V,1) <= Kmax
    V2 = V;
    return;
end

Z = randn(Ndir,3);
Z = Z ./ max(vecnorm(Z,2,2),1e-12);

pick = [];
for i = 1:size(Z,1)
    [~,idx] = max(V * Z(i,:)');
    pick(end+1,:) = V(idx,:); %#ok<AGROW>
end
pick = unique_rows_tol(pick, tol);

if size(pick,1) > Kmax
    sel = randperm(size(pick,1),Kmax);
    V2 = pick(sel,:);
else
    V2 = pick;
end
end

function planes = hull_to_planes_ge(V, tol)
% 输出约定：inside iff n'x >= c
planes = {};
if size(V,1) < 4
    return;
end

try
    K = convhulln(V);
catch
    return;
end
if isempty(K)
    return;
end

ctr = mean(V,1).';

for i = 1:size(K,1)
    tri = V(K(i,:),:);
    e1  = tri(2,:)-tri(1,:);
    e2  = tri(3,:)-tri(1,:);
    n0  = cross(e1,e2);
    nn  = norm(n0);

    if nn < 1e-12
        continue;
    end

    n = (n0./nn).';
    c = n.'*tri(1,:).';

    % 统一到 inside iff n'x >= c
    if (n.'*ctr - c) < 0
        n = -n;
        c = -c;
    end

    duplicated = false;
    for j = 1:size(planes,1)
        nj = planes{j,1};
        cj = planes{j,2};
        if norm(n-nj) < 10*tol && abs(c-cj) < 100*tol
            duplicated = true;
            break;
        end
    end

    if ~duplicated
        planes(end+1,:) = {n,c}; %#ok<AGROW>
    end
end
end

function V = make_box_vertices(box1, box2, box3)
x1 = box1(:).';
x2 = box2(:).';
x3 = box3(:).';

V = [x1(1) x2(1) x3(1);
     x1(1) x2(1) x3(2);
     x1(1) x2(2) x3(1);
     x1(1) x2(2) x3(2);
     x1(2) x2(1) x3(1);
     x1(2) x2(1) x3(2);
     x1(2) x2(2) x3(1);
     x1(2) x2(2) x3(2)];
end

function E = triangulation_edges_classic(K)
if isempty(K)
    E = zeros(0,2);
    return;
end
edges = sort([K(:,[1 2]); K(:,[1 3]); K(:,[2 3])],2);
E = unique(edges,'rows');
end

function X2 = unique_rows_tol(X, tol)
if isempty(X)
    X2 = X;
    return;
end
if nargin < 2 || isempty(tol)
    tol = 1e-8;
end
Xq = round(X./tol)*tol;
[~, ia] = unique(Xq,'rows','stable');
X2 = X(ia,:);
end

function v = get_opt_local(s, name, default)
if isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end