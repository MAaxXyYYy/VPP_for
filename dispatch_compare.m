function Tbl = compare_scalability_roll(opt)
% compare_scalability_roll
% 全部改为 roll（MPC）：
%   Case A：分布式物理直控（N 个同质子单元，约束规模随 N 增大）+ 聚合互斥 u(k)
%   Case B：聚合物理调度 + 运行域 Ft 护栏（规模恒定，时间近似常数）
%
% 两者都：tau=1..T 滚动，每次解 Hwin，执行第一步推进状态
%
% 依赖文件：
%   WDRO_FOR.mat  (WDDBG.params, WDDBG.w_seq)
%   WDRO_FOR.csv  (t,a_Ebat,a_Ehv,a_Pgrid,b)
%
% 用法：
%   compare_scalability_roll
%   Tbl = compare_scalability_roll(struct('N_list',[100 500 1000 2000],'Hwin',12));

if nargin < 1, opt = struct(); end
clc;

%% ----------------- options -----------------
print_progress = get_opt(opt,'print_progress',true);
solver_name    = get_opt(opt,'solver','cplex');
solver_verbose = get_opt(opt,'solver_verbose',0);

mat_file = get_opt(opt,'mat_file','WDRO_FOR.mat');
csv_file = get_opt(opt,'csv_file','WDRO_FOR.csv');

N_list = get_opt(opt,'N_list',[100, 500, 1000, 2000]);
Hwin   = get_opt(opt,'Hwin',12);

% cost weights (和你 compare / vpp_dispatch_roll 风格一致：购电+退化+弃电-EV)
c_deg = get_opt(opt,'c_deg',0.15);
c_cpv = get_opt(opt,'c_cpv',0.60);
c_ev  = get_opt(opt,'c_ev',0.60);

% 是否加“跟踪日前参考”项（更接近 vpp_dispatch_roll）
use_tracking = get_opt(opt,'use_tracking',true);
lambda_qp = get_opt(opt,'lambda_qp',50);

%% ----------------- load data -----------------
if ~exist(mat_file,'file') || ~exist(csv_file,'file')
    error('缺少 %s 或 %s，请先运行 WDRO_FOR.m 生成文件。', mat_file, csv_file);
end
S = load(mat_file);
WDDBG = S.WDDBG;
P = WDDBG.params;
W = WDDBG.w_seq;

dt = P.dt;
T  = size(W,2);

% prices (保持你当前 compare 的 TOU 口径)
p_valley = 0.35; p_flat = 0.65; p_peak = 1.05; p_spike = 1.30;
c_buy_24 = [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
            p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)];
c_buy = repmat(c_buy_24(:), ceil(T/24), 1); c_buy = c_buy(1:T);
% 如果你有售电价，这里先用 0（你原 compare 也基本没用卖电收益）
c_sell = zeros(T,1);

% read Ft halfspaces
[~, FtA, FtB] = readFtCSV(csv_file);

ops = sdpsettings('solver',solver_name,'verbose',solver_verbose);

if print_progress
    fprintf('==========================================================\n');
    fprintf(' compare_scalability_roll  dt=%.4g, T=%d, Hwin=%d\n', dt, T, Hwin);
    fprintf(' N_list=[%s]\n', num2str(N_list));
    fprintf(' CaseA: distributed physics, size~O(N)\n');
    fprintf(' CaseB: aggregated + Ft, size~O(1)\n');
    fprintf('==========================================================\n');
end

%% ----------------- Stage1: day-ahead reference P_ref (optional) -----------------
% 为了更接近 vpp_dispatch_roll，可用聚合+Ft 解一次日前 P_ref
if use_tracking
    if print_progress, fprintf('[Stage1] solving day-ahead P_ref (agg+Ft)...\n'); end
    P_ref = solve_day_ahead_pref(T, dt, W, P, FtA, FtB, c_buy, c_sell, c_deg, c_cpv, c_ev, ops);
else
    P_ref = zeros(T,1);
end

%% ----------------- loop over N -----------------
timeA_total = zeros(numel(N_list),1);
timeA_solver= zeros(numel(N_list),1);
timeB_total = zeros(numel(N_list),1);
timeB_solver= zeros(numel(N_list),1);

for kk = 1:numel(N_list)
    N = N_list(kk);

    if print_progress
        fprintf('\n>>> (%d/%d) N=%d (devices=%d)  [ROLL]\n', kk, numel(N_list), N, 3*N);
        drawnow;
    end

    % ---------------- Case B: aggregated + Ft (roll) ----------------
    if print_progress, fprintf('    [Case B] rolling agg+Ft...\n'); end
    tB = tic;
    [solverSumB] = solve_caseB_roll(T, Hwin, dt, W, P, FtA, FtB, c_buy, c_sell, P_ref, ...
        use_tracking, lambda_qp, c_deg, c_cpv, c_ev, ops);
    timeB_total(kk)  = toc(tB);
    timeB_solver(kk) = solverSumB;

    if print_progress
        fprintf('    [Case B] Total=%.3fs, SolverSum=%.3fs\n', timeB_total(kk), timeB_solver(kk));
        drawnow;
    end

    % ---------------- Case A: distributed physics (roll) ----------------
    if print_progress, fprintf('    [Case A] rolling distributed physics...\n'); end
    tA = tic;
    [solverSumA] = solve_caseA_roll(T, Hwin, N, dt, W, P, c_buy, c_sell, P_ref, ...
        use_tracking, lambda_qp, c_deg, c_cpv, c_ev, ops);
    timeA_total(kk)  = toc(tA);
    timeA_solver(kk) = solverSumA;

    if print_progress
        fprintf('    [Case A] Total=%.3fs, SolverSum=%.3fs\n', timeA_total(kk), timeA_solver(kk));
        drawnow;
    end
end

Tbl = table(N_list(:), 3*N_list(:), timeA_total, timeA_solver, timeB_total, timeB_solver, ...
    'VariableNames',{'N','Total_Devices','Total_A','Solver_A','Total_B','Solver_B'});
disp('---- ROLL solver_time 统计（秒）----');
disp(Tbl);

%% ----------------- plot -----------------
Total_Devices_List = N_list(:)*3;

% IEEE-like colors（和你初版一致）
color_direct = [0.8500 0.3250 0.0980];
color_region = [0.0000 0.4470 0.7410];

figure('Units','pixels','Position',[350,250,680,480],'Color','w');
hold on; grid on;

% Case A/B curves
h1 = plot(Total_Devices_List, timeA_total, '-o', ...
    'Color', color_direct, 'LineWidth', 2.0, ...
    'MarkerSize', 8, 'MarkerFaceColor', 'w');

h2 = plot(Total_Devices_List, timeB_total, '-s', ...
    'Color', color_region, 'LineWidth', 2.0, ...
    'MarkerSize', 8, 'MarkerFaceColor', color_region);

% ---- Industry requirement line: 300s ----
yline(300, '--', '5-min market budget (300 s)', ...
    'LineWidth', 1.6, 'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment', 'bottom');

% Axes style (IEEE-like)
ax = gca;
ax.FontName = 'Times New Roman';
ax.FontSize = 12;
ax.LineWidth = 1.2;
ax.GridAlpha = 0.15;
ax.GridLineStyle = '--';

xlabel('Number of Distributed Devices', 'FontWeight', 'bold', 'FontSize', 13);
ylabel('Total Rolling Time (s)', 'FontWeight', 'bold', 'FontSize', 13);

xlim([0, max(Total_Devices_List)*1.1]);

% y-axis: make sure the 300s line is visible
ymax = max([timeA_total(:); timeB_total(:); 300]);
ylim([0, ymax*1.15]);

legend([h1, h2], ...
    {'Case A: Direct Dispatch (Physics roll)', 'Case B: Proposed (Region roll)'}, ...
    'Location','northwest', 'FontSize', 11, ...
    'Box','on', 'EdgeColor',[0.8 0.8 0.8]);

title(sprintf('Rolling Dispatch Time (Hwin=%d, T=%d)', Hwin, T), ...
    'FontWeight', 'bold', 'FontSize', 13);

set(gcf,'PaperPositionMode','auto');
print('Scalability_Roll.png','-dpng','-r400');
if print_progress
    fprintf('>>> 图已保存为 Scalability_Roll.png\n');
end
end
%% ======================================================================
%% Stage1: Day-ahead P_ref (aggregated + Ft, single solve)
function P_ref = solve_day_ahead_pref(T, dt, W, P, FtA, FtB, c_buy, c_sell, c_deg, c_cpv, c_ev, ops)

P_ch  = sdpvar(T,1);
P_dis = sdpvar(T,1);
u     = binvar(T,1);

P_hv  = sdpvar(T,1);
P_ev  = sdpvar(T,1);

E_bat = sdpvar(T,1);
E_hv  = sdpvar(T,1);

P_imp = sdpvar(T,1);
P_exp = sdpvar(T,1);
P_grid= sdpvar(T,1);

P_cpv = sdpvar(T,1);
P_cwt = sdpvar(T,1);

Con = [];
Obj = 0;

Ebat0 = 0.5*P.Ebat_box(2);
Ehv0  = 0.5*P.Eh_box(2);

for t=1:T
    pv=W(1,t); wt=W(2,t); ld=W(3,t);
    cev=W(4,t); hh=W(5,t); lev=W(6,t);

    Con = [Con; 0 <= P_cpv(t) <= pv; 0 <= P_cwt(t) <= wt];
    PV_used = pv - P_cpv(t);
    WT_used = wt - P_cwt(t);

    if t==1
        Con = [Con; E_bat(t) == Ebat0 + (P.eta_c*P_ch(t) - P_dis(t)/P.eta_d)*dt];
        Con = [Con; E_hv(t)  == P.rho_hv*Ehv0 + P.eta_hv*P_hv(t)*dt + hh];
    else
        Con = [Con; E_bat(t) == E_bat(t-1) + (P.eta_c*P_ch(t) - P_dis(t)/P.eta_d)*dt];
        Con = [Con; E_hv(t)  == P.rho_hv*E_hv(t-1) + P.eta_hv*P_hv(t)*dt + hh];
    end

    Con = [Con; P.Ebat_box(1) <= E_bat(t) <= P.Ebat_box(2)];
    Con = [Con; P.Eh_box(1)   <= E_hv(t)  <= P.Eh_box(2)];

    Con = [Con; 0<=P_hv(t)<=P.Phv_max];
    Con = [Con; P_ev(t) >= lev; P_ev(t) <= cev; P_ev(t) <= P.Pev_sta];

    Con = [Con; 0<=P_ch(t) <= P.Pch_max*u(t)];
    Con = [Con; 0<=P_dis(t)<= P.Pdis_max*(1-u(t))];

    Con = [Con; P_grid(t) == ld + P_hv(t) + P_ch(t) - P_dis(t) + P_ev(t) - PV_used - WT_used];
    Con = [Con; P_grid(t) == P_imp(t) - P_exp(t)];
    Con = [Con; P_imp(t)>=0; P_exp(t)>=0];

    A = FtA{t+1}; b = FtB{t+1};
    if ~isempty(A)
        Con = [Con; A*[E_bat(t); E_hv(t); P_grid(t)] <= b];
    end

    Obj = Obj + (c_buy(t)*P_imp(t) - c_sell(t)*P_exp(t))*dt ...
              + c_deg*(P_ch(t)+P_dis(t))*dt ...
              + c_cpv*(P_cpv(t)+P_cwt(t))*dt ...
              - c_ev * P_ev(t)*dt;
end

sol = optimize(Con, Obj, ops);
if sol.problem ~= 0
    warning('Stage1 day-ahead infeasible/failed. problem=%d. Use zeros P_ref.', sol.problem);
    P_ref = zeros(T,1);
else
    P_ref = value(P_grid);
end
end

%% ======================================================================
%% Case B roll: aggregated + Ft
function solver_sum = solve_caseB_roll(T, Hwin, dt, W, P, FtA, FtB, c_buy, c_sell, P_ref, ...
    use_tracking, lambda_qp, c_deg, c_cpv, c_ev, ops)

solver_sum = 0;

% initial states
Ebat0 = 0.5*P.Ebat_box(2);
Ehv0  = 0.5*P.Eh_box(2);
Pgrid0 = 0;

for tau=1:T
    Hh = min(Hwin, T-tau+1);

    % decision vars (rebuilt each tau; later we will optimize by optimizer)
    P_ch  = sdpvar(Hh,1);
    P_dis = sdpvar(Hh,1);
    u     = binvar(Hh,1);

    P_hv  = sdpvar(Hh,1);
    P_ev  = sdpvar(Hh,1);

    E_bat = sdpvar(Hh,1);
    E_hv  = sdpvar(Hh,1);

    P_imp = sdpvar(Hh,1);
    P_exp = sdpvar(Hh,1);
    P_grid= sdpvar(Hh,1);

    P_cpv = sdpvar(Hh,1);
    P_cwt = sdpvar(Hh,1);

    Con = [];
    Obj = 0;

    for k=1:Hh
        t_idx = tau+k-1;
        pv=W(1,t_idx); wt=W(2,t_idx); ld=W(3,t_idx);
        cev=W(4,t_idx); hh=W(5,t_idx); lev=W(6,t_idx);

        Con = [Con; 0<=P_cpv(k)<=pv; 0<=P_cwt(k)<=wt];
        PV_used = pv - P_cpv(k);
        WT_used = wt - P_cwt(k);

        if k==1
            Con = [Con; E_bat(k) == Ebat0 + (P.eta_c*P_ch(k) - P_dis(k)/P.eta_d)*dt];
            Con = [Con; E_hv(k)  == P.rho_hv*Ehv0 + P.eta_hv*P_hv(k)*dt + hh];
            Con = [Con; -P.Rgrid <= P_grid(k)-Pgrid0 <= P.Rgrid];
        else
            Con = [Con; E_bat(k) == E_bat(k-1) + (P.eta_c*P_ch(k) - P_dis(k)/P.eta_d)*dt];
            Con = [Con; E_hv(k)  == P.rho_hv*E_hv(k-1) + P.eta_hv*P_hv(k)*dt + hh];
            Con = [Con; -P.Rgrid <= P_grid(k)-P_grid(k-1) <= P.Rgrid];
        end

        Con = [Con; P.Ebat_box(1) <= E_bat(k) <= P.Ebat_box(2)];
        Con = [Con; P.Eh_box(1)   <= E_hv(k)  <= P.Eh_box(2)];

        Con = [Con; 0<=P_ch(k)<=P.Pch_max*u(k)];
        Con = [Con; 0<=P_dis(k)<=P.Pdis_max*(1-u(k))];

        Con = [Con; 0<=P_hv(k)<=P.Phv_max];

        Con = [Con; P_ev(k) >= lev; P_ev(k) <= cev; P_ev(k) <= P.Pev_sta];

        Con = [Con; P_grid(k) == ld + P_hv(k) + P_ch(k) - P_dis(k) + P_ev(k) - PV_used - WT_used];
        Con = [Con; P_grid(k) == P_imp(k) - P_exp(k)];
        Con = [Con; P_imp(k)>=0; P_exp(k)>=0];

        % Ft constraint at real time t_idx
        A = FtA{t_idx+1}; b = FtB{t_idx+1};
        if ~isempty(A)
            Con = [Con; A*[E_bat(k); E_hv(k); P_grid(k)] <= b];
        end

        % objective
        Obj = Obj + (c_buy(t_idx)*P_imp(k) - c_sell(t_idx)*P_exp(k))*dt ...
                  + c_deg*(P_ch(k)+P_dis(k))*dt ...
                  + c_cpv*(P_cpv(k)+P_cwt(k))*dt ...
                  - c_ev*P_ev(k)*dt;

        if use_tracking
            Obj = Obj + lambda_qp*(P_grid(k) - P_ref(t_idx))^2*dt;
        end
    end

    sol = optimize(Con, Obj, ops);
    solver_sum = solver_sum + getfield_safe(sol,'solvertime',0);

    % execute first step, update state
    Pch1  = value(P_ch(1));
    Pdis1 = value(P_dis(1));
    Phv1  = value(P_hv(1));
    Ebat0 = Ebat0 + (P.eta_c*Pch1 - Pdis1/P.eta_d)*dt;
    Ehv0  = P.rho_hv*Ehv0 + P.eta_hv*Phv1*dt + W(5,tau);
    Pgrid0= value(P_grid(1));
end
end

%% ======================================================================
%% Case A roll: distributed physics (size grows with N), NO Ft
function solver_sum = solve_caseA_roll(T, Hwin, N, dt, W, P, c_buy, c_sell, P_ref, ...
    use_tracking, lambda_qp, c_deg, c_cpv, c_ev, ops)

solver_sum = 0;

% split parameters (keep aggregated capability constant)
E_cap_i    = P.Ebat_box(2)/N;
P_bat_i    = P.Pch_max/N;      % ch/dis same cap here
P_hv_i_max = P.Phv_max/N;
P_ev_i_max = P.Pev_sta/N;

% initial per-device states
e_bat0 = 0.5*E_cap_i * ones(N,1);
e_hv0  = 0.5*(P.Eh_box(2)/N) * ones(N,1);
Pgrid0 = 0;

for tau=1:T
    Hh = min(Hwin, T-tau+1);

    % decision vars (large)
    p_ch  = sdpvar(N,Hh,'full');
    p_dis = sdpvar(N,Hh,'full');
    p_hv  = sdpvar(N,Hh,'full');
    p_ev  = sdpvar(N,Hh,'full');

    e_bat = sdpvar(N,Hh,'full');
    e_hv  = sdpvar(N,Hh,'full');

    % aggregated variables
    P_imp = sdpvar(Hh,1);
    P_exp = sdpvar(Hh,1);
    P_grid= sdpvar(Hh,1);
    P_cpv = sdpvar(Hh,1);
    P_cwt = sdpvar(Hh,1);

    % IMPORTANT: only Hh binaries, shared across devices
    u = binvar(Hh,1);

    Con = [];
    Obj = 0;

    for k=1:Hh
        t_idx = tau+k-1;

        pv=W(1,t_idx); wt=W(2,t_idx); ld=W(3,t_idx);
        cev=W(4,t_idx); hh=W(5,t_idx); lev=W(6,t_idx);

        % partition exogenous (keep total same)
        Cev_i = cev/N;
        Lev_i = lev/N;
        H_i   = hh/N;

        % curtailment
        Con = [Con; 0<=P_cpv(k)<=pv; 0<=P_cwt(k)<=wt];
        PV_used = pv - P_cpv(k);
        WT_used = wt - P_cwt(k);

        % dynamics
        if k==1
            Con = [Con; e_bat(:,k) == e_bat0 + (P.eta_c*p_ch(:,k) - p_dis(:,k)/P.eta_d)*dt];
            Con = [Con; e_hv(:,k)  == P.rho_hv*e_hv0 + P.eta_hv*p_hv(:,k)*dt + H_i];
            Con = [Con; -P.Rgrid <= P_grid(k)-Pgrid0 <= P.Rgrid];
        else
            Con = [Con; e_bat(:,k) == e_bat(:,k-1) + (P.eta_c*p_ch(:,k) - p_dis(:,k)/P.eta_d)*dt];
            Con = [Con; e_hv(:,k)  == P.rho_hv*e_hv(:,k-1) + P.eta_hv*p_hv(:,k)*dt + H_i];
            Con = [Con; -P.Rgrid <= P_grid(k)-P_grid(k-1) <= P.Rgrid];
        end

        % bounds (split)
        Con = [Con; 0 <= e_bat(:,k) <= E_cap_i];
        Con = [Con; (P.Eh_box(1)/N) <= e_hv(:,k) <= (P.Eh_box(2)/N)];

        % battery power with shared u(k)
        Con = [Con; 0 <= p_ch(:,k)  <= P_bat_i * u(k)];
        Con = [Con; 0 <= p_dis(:,k) <= P_bat_i * (1-u(k))];

        % hvac power
        Con = [Con; 0 <= p_hv(:,k) <= P_hv_i_max];

        % ev bounds (linearized min)
        Con = [Con; p_ev(:,k) >= Lev_i];
        Con = [Con; p_ev(:,k) <= Cev_i];
        Con = [Con; p_ev(:,k) <= P_ev_i_max];

        % balance using sums
        Pch_sum  = sum(p_ch(:,k));
        Pdis_sum = sum(p_dis(:,k));
        Phv_sum  = sum(p_hv(:,k));
        Pev_sum  = sum(p_ev(:,k));

        Con = [Con; P_grid(k) == ld + Phv_sum + Pch_sum - Pdis_sum + Pev_sum - PV_used - WT_used];
        Con = [Con; P_grid(k) == P_imp(k) - P_exp(k)];
        Con = [Con; P_imp(k)>=0; P_exp(k)>=0];

        Obj = Obj + (c_buy(t_idx)*P_imp(k) - c_sell(t_idx)*P_exp(k))*dt ...
                  + c_deg*(Pch_sum + Pdis_sum)*dt ...
                  + c_cpv*(P_cpv(k)+P_cwt(k))*dt ...
                  - c_ev * Pev_sum*dt;

        if use_tracking
            Obj = Obj + lambda_qp*(P_grid(k) - P_ref(t_idx))^2*dt;
        end
    end

    sol = optimize(Con, Obj, ops);
    solver_sum = solver_sum + getfield_safe(sol,'solvertime',0);

    % execute first step, update per-device state
    pch1  = value(p_ch(:,1));
    pdis1 = value(p_dis(:,1));
    phv1  = value(p_hv(:,1));

    e_bat0 = e_bat0 + (P.eta_c*pch1 - pdis1/P.eta_d)*dt;
    e_hv0  = P.rho_hv*e_hv0 + P.eta_hv*phv1*dt + (W(5,tau)/N);

    Pgrid0 = value(P_grid(1));
end
end

%% ======================================================================
function [Tbl, FtA, FtB] = readFtCSV(csv_file)
Tbl = readtable(csv_file);
must = {'t','a_Ebat','a_Ehv','a_Pgrid','b'};
for k = 1:numel(must)
    if ~any(strcmp(Tbl.Properties.VariableNames, must{k}))
        error('CSV缺少列：%s。当前列名：%s', must{k}, strjoin(Tbl.Properties.VariableNames, ','));
    end
end

Tmax = max(Tbl.t);
FtA = cell(Tmax+1, 1);
FtB = cell(Tmax+1, 1);

% t 通常为 1..24，因此 FtA{t+1} 可用；FtA{1} 对应t=0为空不影响
for tt = 0:Tmax
    idx = find(Tbl.t == tt);
    if ~isempty(idx)
        FtA{tt+1} = [Tbl.a_Ebat(idx), Tbl.a_Ehv(idx), Tbl.a_Pgrid(idx)];
        FtB{tt+1} = Tbl.b(idx);
    end
end
end

function v = getfield_safe(sol, name, default)
try
    v = sol.(name);
    if isempty(v), v = default; end
catch
    v = default;
end
end

function v = get_opt(opt, name, default)
if isfield(opt,name) && ~isempty(opt.(name))
    v = opt.(name);
else
    v = default;
end
end