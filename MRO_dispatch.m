function sol = vpp_dispatch_roll(opt)
% VPP Two-Stage Dispatch Framework (MRO, ROOT-CLEAN VERSION, 24h)
%
% Stage 1: Day-ahead plan -> P_ref (forecast + optional Ft)
%          P_ref 仅作为计划/基准输出
%
% Stage 2: Real-time rolling -> minimize REAL operating cost
%          (actual at first step + forecast afterwards + optional Ft)
%          IMPORTANT: Stage2 does NOT track P_ref.
%          P_ref only used for ex-post metrics (settlement/dev).
%
% Terminal value:
%   - Stage 1: full day-end salvage  -pi_end * Ebat(N)
%   - Stage 2:
%       * if rolling window reaches real day-end, use full salvage
%       * otherwise use beta_tail*pi_end*Ebat(Hh) as terminal tail value
%
% Metric-A:
%   sol.cost           = sol.cost_op  (headline operating cost, 不含期末残值)
%   sol.cost_op_net    = sol.cost_op - pi_end * Ebat_end
%   sol.cost_settle    indicator only
%   sol.cost_total     = sol.cost_op + sol.cost_settle
%   sol.cost_total_net = sol.cost_total - pi_end * Ebat_end
%
% ROOT options:
%   opt.use_Ft_stage1 (default true)
%   opt.use_Ft_stage2 (default true)
%   opt.ft_debug      (default false)
%
% New tuning/debug options:
%   opt.beta_tail      (default 0.0)
%       非日末滚动窗口的终端尾值权重，缓解滚动短视
%   opt.debug_print    (default false)
%       是否打印每个滚动窗口的关键诊断信息
%   opt.debug_tau_list (default [])
%       仅打印这些 tau；空则打印全部 tau（当 debug_print=true 时）
%
% Outputs:
%   - 常规调度结果与成本
%   - Ft 执行点 slack 诊断
%   - sol.dbg.* ：滚动窗口内部诊断

%% ============ 0) Defaults ============
if nargin<1, opt = struct(); end

% --- Prices ---
p_valley = 0.35; p_flat = 0.65; p_peak = 1.05; p_spike = 1.30;
c_buy_def = [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
             p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)];
c_buy  = get_opt(opt,'c_buy', c_buy_def);
c_sell = get_opt(opt,'c_sell', 0.30 * ones(size(c_buy)));

c_cpv  = get_opt(opt,'c_cpv', 10.0);
c_cwt  = get_opt(opt,'c_cwt', 10.0);
c_deg  = get_opt(opt,'c_deg', 0.15);

c_peak = get_opt(opt,'c_peak', 0.00);
c_ev   = get_opt(opt,'c_ev',   0.40);

% terminal value (yuan/kWh) for end-of-day energy
pi_end = get_opt(opt,'pi_end', 0.8*max(c_buy));

% --- Rolling terminal-value tuning ---
beta_tail      = get_opt(opt,'beta_tail',0.5);
debug_print    = get_opt(opt,'debug_print',false);
debug_tau_list = get_opt(opt,'debug_tau_list',[]);

% --- Ex-post settlement metric (NOT in optimization) ---
price_real_penalty = get_opt(opt,'price_real_penalty', 1.20);

% --- Solver / rolling window ---
Hwin        = get_opt(opt,'Hwin',12);
solver_name = get_opt(opt,'solver','gurobi');

% --- Plot switch ---
noplot      = get_opt(opt,'noplot', false);

% --- HVAC/EV opts (Scheme 1 default ON) ---
hvac = get_hvac_opts(opt);
ev   = get_ev_opts(opt);

% --- Files ---
csv_file   = get_opt(opt,'csv','WDRO_FOR.csv');
param_file = get_opt(opt,'param_file','WDRO_FOR.mat');

assert(exist(param_file,'file')==2, '未找到参数文件：%s', param_file);
assert(exist(csv_file,'file')==2,   '未找到运行域 CSV：%s', csv_file);

% --- Ft switches (ROOT) ---
use_Ft_stage1 = get_opt(opt,'use_Ft_stage1', true);
use_Ft_stage2 = get_opt(opt,'use_Ft_stage2', true);

% --- Ft debug (ROOT) ---
ft_debug = get_opt(opt,'ft_debug', false);

fprintf('[VPP Dispatch-MRO] 正在从 %s 加载共享参数...\n', param_file);
S = load(param_file);
assert(isfield(S,'WDDBG') && isfield(S.WDDBG,'params') && isfield(S.WDDBG,'w_seq'), ...
    '参数文件 .mat 必须包含 WDDBG.params 和 WDDBG.w_seq');

P = S.WDDBG.params;
W_forecast = S.WDDBG.w_seq;

% Physical params
dt       = P.dt;
eta_c    = P.eta_c;
eta_d    = P.eta_d;
rho      = P.rho_hv;
eta_hv   = P.eta_hv;

Ebat_box = P.Ebat_box;
Eh_box   = P.Eh_box;

Pimp_max = P.Pgrid_box(2);
Pexp_max = -P.Pgrid_box(1);

Pch_max  = P.Pch_max;
Pdis_max = P.Pdis_max;
Phv_max  = P.Phv_max;
Pev_sta  = P.Pev_sta;

Rgrid    = P.Rgrid;
alpha_pv = P.alpha_pv;
alpha_wt = P.alpha_wt;

N = size(W_forecast,2);

% Actual data
W_actual = get_opt(opt,'W_actual', W_forecast);
assert(size(W_actual,2)==N, 'W_actual must have same horizon N as forecast');

% Price length fix
if numel(c_buy) ~= N,  c_buy  = repmat(c_buy(1),  1, N); end
if numel(c_sell) ~= N, c_sell = repmat(c_sell(1), 1, N); end
if isscalar(c_ev), c_ev = c_ev*ones(1,N); else, c_ev = c_ev(:).'; end
if numel(c_ev) ~= N,   c_ev = repmat(c_ev(1), 1, N); end

% Initial state x0
x0 = get_opt(opt,'x0',[5000; 25000; 0]);
x0 = x0(:);

hvac = finalize_hvac_ref(hvac, Eh_box, N);

% Ft (read only if any stage uses it) + AUTO offset
FtA = []; FtB = [];
ft_offset = 0; % idx = t + ft_offset
Ft_tmin = NaN; Ft_tmax = NaN;

if use_Ft_stage1 || use_Ft_stage2
    [~, FtA, FtB, ft_offset, Ft_tmin, Ft_tmax] = readFtCSV_autofix(csv_file);
    fprintf('[MRO] FtCSV t-range: [%g, %g] | ft_offset=%d (idx=t+offset)\n', ...
        Ft_tmin, Ft_tmax, ft_offset);
end

%% ============ 1) Stage 1：日前计划 (生成 P_ref，仅输出) ============
fprintf('\n>>> [Stage 1] 执行日前计划生成 (P_ref，仅作为计划输出)...\n');

P_ch  = sdpvar(N,1);  P_dis = sdpvar(N,1);
P_hv  = sdpvar(N,1);  P_ev  = sdpvar(N,1);
P_cpv = sdpvar(N,1);  P_cwt = sdpvar(N,1);
u     = binvar(N,1);

Ebat  = sdpvar(N,1);  Ehv   = sdpvar(N,1);
Pgrid = sdpvar(N,1);
Pimp  = sdpvar(N,1);  Pexp  = sdpvar(N,1);
M     = sdpvar(1);

Con = []; Cost = 0;

if hvac.track_on, zeta_track = sdpvar(N,1); else, zeta_track = []; end %#ok<NASGU>
if hvac.tv_on,    zeta_tv    = sdpvar(N,1); else, zeta_tv = []; end %#ok<NASGU>
if ev.tv_on,      zeta_ev    = sdpvar(N,1); else, zeta_ev = []; end %#ok<NASGU>

for t = 1:N
    pv  = W_forecast(1,t);
    wt  = W_forecast(2,t);
    ld  = W_forecast(3,t);
    cev = W_forecast(4,t);
    h   = W_forecast(5,t);
    lev = W_forecast(6,t);

    % EV feasibility projection
    lev = min(lev, Pev_sta);
    cev = max(cev, lev);

    if t==1
        Con = [Con; Ebat(t) == x0(1) + (eta_c*P_ch(t) - (1/eta_d)*P_dis(t))*dt];
        Con = [Con; Ehv(t)  == rho*x0(2) + (eta_hv*P_hv(t))*dt + h];
        Con = [Con; -Rgrid <= Pgrid(t) - x0(3) <= Rgrid];
    else
        Con = [Con; Ebat(t) == Ebat(t-1) + (eta_c*P_ch(t) - (1/eta_d)*P_dis(t))*dt];
        Con = [Con; Ehv(t)  == rho*Ehv(t-1) + (eta_hv*P_hv(t))*dt + h];
        Con = [Con; -Rgrid <= Pgrid(t) - Pgrid(t-1) <= Rgrid];
    end

    Con = [Con; Pgrid(t) == ld + P_hv(t) + P_ch(t) - P_dis(t) + P_ev(t) ...
                     - (pv-P_cpv(t)) - (wt-P_cwt(t))];

    Con = [Con; Ebat_box(1) <= Ebat(t) <= Ebat_box(2)];
    Con = [Con; Eh_box(1)   <= Ehv(t)  <= Eh_box(2)];
    Con = [Con; 0 <= P_ch(t)  <= Pch_max];
    Con = [Con; 0 <= P_dis(t) <= Pdis_max];
    Con = [Con; 0 <= P_hv(t)  <= Phv_max];
    Con = [Con; lev <= P_ev(t) <= min(cev, Pev_sta)];
    Con = [Con; 0 <= P_cpv(t) <= alpha_pv*pv];
    Con = [Con; 0 <= P_cwt(t) <= alpha_wt*wt];
    Con = [Con; P_ch(t) <= u(t)*Pch_max];
    Con = [Con; P_dis(t) <= (1-u(t))*Pdis_max];

    Con = [Con; Pgrid(t) == Pimp(t) - Pexp(t)];
    Con = [Con; 0 <= Pimp(t) <= Pimp_max,  0 <= Pexp(t) <= Pexp_max];
    Con = [Con; 0 <= M, Pimp(t) <= M];

    % Ft (Stage1 switch) with AUTO indexing
    if use_Ft_stage1
        idx = t + ft_offset;
        if idx >= 1 && idx <= numel(FtA)
            A = FtA{idx}; b = FtB{idx};
            if ~isempty(A)
                Con = [Con; A*[Ebat(t); Ehv(t); Pgrid(t)] <= b];
            end
        end
    end

    Cost = Cost + (c_buy(t)*Pimp(t) - c_sell(t)*Pexp(t) ...
                   + c_cpv*P_cpv(t) + c_cwt*P_cwt(t) ...
                   + c_deg*(P_ch(t)+P_dis(t)) ...
                   - c_ev(t)*P_ev(t)) * dt;

    if hvac.track_on
        Con = [Con; zeta_track(t) >=  Ehv(t)-hvac.Ehv_ref(t)-hvac.delta; ...
                     zeta_track(t) >= -Ehv(t)+hvac.Ehv_ref(t)-hvac.delta; zeta_track(t) >= 0];
        Cost = Cost + hvac.lambda_track * zeta_track(t) * dt;
    end
    if hvac.tv_on
        if t==1
            Phv0 = get_opt(opt,'Phv0',0);
            Con = [Con; zeta_tv(t) >=  P_hv(t)-Phv0; zeta_tv(t) >= -P_hv(t)+Phv0; zeta_tv(t)>=0];
        else
            Con = [Con; zeta_tv(t) >=  P_hv(t)-P_hv(t-1); zeta_tv(t) >= -P_hv(t)+P_hv(t-1); zeta_tv(t)>=0];
        end
        Cost = Cost + hvac.lambda_tv * zeta_tv(t) * dt;
    end
    if ev.tv_on
        if t==1
            Pev0 = get_opt(opt,'Pev0',0);
            Con = [Con; zeta_ev(t) >=  P_ev(t)-Pev0; zeta_ev(t) >= -P_ev(t)+Pev0; zeta_ev(t)>=0];
        else
            Con = [Con; zeta_ev(t) >=  P_ev(t)-P_ev(t-1); zeta_ev(t) >= -P_ev(t)+P_ev(t-1); zeta_ev(t)>=0];
        end
        Cost = Cost + ev.lambda_tv * zeta_ev(t) * dt;
    end
end
Cost = Cost + c_peak*M;

% daily terminal value for plan
Cost = Cost - pi_end * Ebat(N);

opts = sdpsettings('solver',solver_name,'verbose',0);
soln = optimize(Con, Cost, opts);
if soln.problem ~= 0
    fprintf(2, '[VPP Dispatch-MRO] Stage1 不可行：%s\n', yalmiperror(soln.problem));
    P_ref = zeros(N,1);
else
    P_ref = value(Pgrid);
end
fprintf('[VPP Dispatch-MRO] 日前计划 P_ref 生成完成（仅输出，不参与Stage2追踪）。\n');

%% ============ 2) Stage 2：实时滚动（真实成本最小化，不追踪P_ref） ============
fprintf('\n>>> [Stage 2] 执行实时滚动调度 (terminal tail enabled, beta_tail=%.3f)...\n', beta_tail);
fprintf('[MRO] Ft switches: Stage1=%d | Stage2=%d\n', use_Ft_stage1, use_Ft_stage2);

xtm1 = x0;
P_hv_prev = 0;
P_ev_prev = 0;

sol.P_ref = P_ref(:);
sol.Pgrid= zeros(N,1); sol.Pimp = zeros(N,1); sol.Pexp = zeros(N,1);
sol.Pch  = zeros(N,1); sol.Pdis = zeros(N,1); sol.Phv  = zeros(N,1); sol.Pev  = zeros(N,1);
sol.Pcpv = zeros(N,1); sol.Pcwt = zeros(N,1);
sol.Ebat = zeros(N,1); sol.Ehv  = zeros(N,1);
sol.solver_time = zeros(N,1);

% Ft slack diagnostics on executed trajectory (only meaningful if FtS2=1)
sol.ft_slack_exec = nan(N,1);
sol.ft_active_row = nan(N,1);
sol.ft_active_A   = nan(3,N);
sol.ft_active_b   = nan(N,1);

% rolling-debug diagnostics
sol.dbg = struct();
sol.dbg.tail_weight     = nan(N,1);
sol.dbg.t_end           = nan(N,1);
sol.dbg.pred_Ebat_tail  = nan(N,1);
sol.dbg.pred_Pgrid_1    = nan(N,1);
sol.dbg.buy_cost_1      = nan(N,1);
sol.dbg.sell_rev_1      = nan(N,1);
sol.dbg.ev_rev_1        = nan(N,1);
sol.dbg.deg_cost_1      = nan(N,1);
sol.dbg.obj_window      = nan(N,1);

for tau = 1:N
    t_end = min(N, tau+Hwin-1);
    Hh = t_end - tau + 1;

    P_ch  = sdpvar(Hh,1);  P_dis = sdpvar(Hh,1);
    P_hv  = sdpvar(Hh,1);  P_ev  = sdpvar(Hh,1);
    P_cpv = sdpvar(Hh,1);  P_cwt = sdpvar(Hh,1);
    u     = binvar(Hh,1);

    Ebat  = sdpvar(Hh,1);  Ehv   = sdpvar(Hh,1);
    Pgrid = sdpvar(Hh,1);
    Pimp  = sdpvar(Hh,1);  Pexp  = sdpvar(Hh,1);
    M     = sdpvar(1);

    Con = [];  Cost = 0;

    if hvac.track_on,   zeta_track = sdpvar(Hh,1); else, zeta_track = []; end %#ok<NASGU>
    if hvac.margin_on,  s_dn_in    = sdpvar(Hh,1); s_up_in = sdpvar(Hh,1);
    else,               s_dn_in    = [];          s_up_in = [];          end %#ok<NASGU>
    if hvac.tv_on,      zeta_tv    = sdpvar(Hh,1); else, zeta_tv = []; end %#ok<NASGU>
    if ev.tv_on,        zeta_ev    = sdpvar(Hh,1); else, zeta_ev = []; end %#ok<NASGU>

    for k=1:Hh
        t = tau + (k-1);

        if k==1, data_src = W_actual; else, data_src = W_forecast; end

        pv  = data_src(1,t);
        wt  = data_src(2,t);
        ld  = data_src(3,t);
        cev = data_src(4,t);
        h   = data_src(5,t);
        lev = data_src(6,t);

        % EV feasibility projection
        lev = min(lev, Pev_sta);
        cev = max(cev, lev);

        if k==1
            Con = [Con; Ebat(k) == xtm1(1) + (eta_c*P_ch(k) - (1/eta_d)*P_dis(k))*dt];
            Con = [Con; Ehv(k)  == rho*xtm1(2) + (eta_hv*P_hv(k))*dt + h];
            Con = [Con; -Rgrid <= Pgrid(k) - xtm1(3) <= Rgrid];
        else
            Con = [Con; Ebat(k) == Ebat(k-1) + (eta_c*P_ch(k) - (1/eta_d)*P_dis(k))*dt];
            Con = [Con; Ehv(k)  == rho*Ehv(k-1) + (eta_hv*P_hv(k))*dt + h];
            Con = [Con; -Rgrid <= Pgrid(k) - Pgrid(k-1) <= Rgrid];
        end

        Con = [Con; Pgrid(k) == ld + P_hv(k) + P_ch(k) - P_dis(k) + P_ev(k) ...
                         - (pv-P_cpv(k)) - (wt-P_cwt(k))];

        Con = [Con; Ebat_box(1) <= Ebat(k) <= Ebat_box(2)];
        Con = [Con; Eh_box(1)   <= Ehv(k)  <= Eh_box(2)];
        Con = [Con; 0 <= P_ch(k)  <= Pch_max];
        Con = [Con; 0 <= P_dis(k) <= Pdis_max];
        Con = [Con; 0 <= P_hv(k)  <= Phv_max];
        Con = [Con; lev <= P_ev(k) <= min(cev, Pev_sta)];
        Con = [Con; 0 <= P_cpv(k) <= alpha_pv*pv];
        Con = [Con; 0 <= P_cwt(k) <= alpha_wt*wt];
        Con = [Con; P_ch(k) <= u(k)*Pch_max];
        Con = [Con; P_dis(k) <= (1-u(k))*Pdis_max];

        Con = [Con; Pgrid(k) == Pimp(k) - Pexp(k)];
        Con = [Con; 0 <= Pimp(k) <= Pimp_max,  0 <= Pexp(k) <= Pexp_max];
        Con = [Con; 0 <= M, Pimp(k) <= M];

        % Ft (Stage2 switch) with AUTO indexing
        if use_Ft_stage2
            idx = t + ft_offset;
            if idx >= 1 && idx <= numel(FtA)
                A = FtA{idx}; b = FtB{idx};
                if ~isempty(A)
                    Con = [Con; A*[Ebat(k); Ehv(k); Pgrid(k)] <= b];
                end
            end
        end

        Cost = Cost + (c_buy(t)*Pimp(k) - c_sell(t)*Pexp(k) ...
                       + c_cpv*P_cpv(k) + c_cwt*P_cwt(k) ...
                       + c_deg*(P_ch(k)+P_dis(k)) ...
                       - c_ev(t)*P_ev(k)) * dt;

        if hvac.track_on
            Con = [Con; zeta_track(k) >=  Ehv(k)-hvac.Ehv_ref(t)-hvac.delta; ...
                         zeta_track(k) >= -Ehv(k)+hvac.Ehv_ref(t)-hvac.delta; zeta_track(k) >= 0];
            Cost = Cost + hvac.lambda_track * zeta_track(k) * dt;
        end
        if hvac.margin_on
            Con = [Con; s_dn_in(k) >= (Eh_box(1)+hvac.m_dn) - Ehv(k); ...
                         s_up_in(k) >= Ehv(k) - (Eh_box(2)-hvac.m_up); ...
                         s_dn_in(k) >= 0; s_up_in(k) >= 0];
            Cost = Cost + hvac.lambda_margin * (s_dn_in(k)+s_up_in(k)) * dt;
        end
        if hvac.tv_on
            if k==1
                Con = [Con; zeta_tv(k) >=  P_hv(k) - P_hv_prev; ...
                             zeta_tv(k) >= -P_hv(k) + P_hv_prev; zeta_tv(k)>=0];
            else
                Con = [Con; zeta_tv(k) >=  P_hv(k) - P_hv(k-1); ...
                             zeta_tv(k) >= -P_hv(k) + P_hv(k-1); zeta_tv(k)>=0];
            end
            Cost = Cost + hvac.lambda_tv * zeta_tv(k) * dt;
        end
        if ev.tv_on
            if k==1
                Con = [Con; zeta_ev(k) >=  P_ev(k) - P_ev_prev; ...
                             zeta_ev(k) >= -P_ev(k) + P_ev_prev; zeta_ev(k)>=0];
            else
                Con = [Con; zeta_ev(k) >=  P_ev(k) - P_ev(k-1); ...
                             zeta_ev(k) >= -P_ev(k) + P_ev(k-1); zeta_ev(k)>=0];
            end
            Cost = Cost + ev.lambda_tv * zeta_ev(k) * dt;
        end
    end

    % terminal tail value for rolling window
    if t_end == N
        tail_weight = 1.0;
    else
        tail_weight = beta_tail;
    end
    Cost = Cost - tail_weight * pi_end * Ebat(Hh);

    Cost = Cost + c_peak * M;

    opts = sdpsettings('solver',solver_name,'verbose',0);
    tt0 = tic;
    soln = optimize(Con, Cost, opts);
    sol.solver_time(tau) = toc(tt0);

    if soln.problem ~= 0
        fprintf(2, '[VPP Dispatch-MRO] tau=%d 不可行，终止。%s\n', tau, yalmiperror(soln.problem));
        break;
    end

    % store rolling debug
    sol.dbg.tail_weight(tau)    = tail_weight;
    sol.dbg.t_end(tau)          = t_end;
    sol.dbg.pred_Ebat_tail(tau) = value(Ebat(Hh));
    sol.dbg.pred_Pgrid_1(tau)   = value(Pgrid(1));
    sol.dbg.buy_cost_1(tau)     = c_buy(tau) * value(Pimp(1)) * dt;
    sol.dbg.sell_rev_1(tau)     = c_sell(tau) * value(Pexp(1)) * dt;
    sol.dbg.ev_rev_1(tau)       = c_ev(tau)   * value(P_ev(1)) * dt;
    sol.dbg.deg_cost_1(tau)     = c_deg * (value(P_ch(1)) + value(P_dis(1))) * dt;
    sol.dbg.obj_window(tau)     = value(Cost);

    if debug_print
        need_print = isempty(debug_tau_list) || any(debug_tau_list == tau);
        if need_print
            fprintf(['[DBG][tau=%2d] t_end=%2d, tail_w=%.2f, ' ...
                     'Pgrid1=%8.2f, Ebat1=%8.2f, EbatTailPred=%8.2f, ' ...
                     'buy1=%8.2f, sell1=%8.2f, ev1=%8.2f, deg1=%8.2f, obj=%.2f\n'], ...
                     tau, t_end, tail_weight, ...
                     value(Pgrid(1)), value(Ebat(1)), value(Ebat(Hh)), ...
                     sol.dbg.buy_cost_1(tau), sol.dbg.sell_rev_1(tau), ...
                     sol.dbg.ev_rev_1(tau), sol.dbg.deg_cost_1(tau), ...
                     sol.dbg.obj_window(tau));
        end
    end

    % execute 1st step
    sol.Pgrid(tau) = value(Pgrid(1));
    sol.Pimp(tau)  = value(Pimp(1));
    sol.Pexp(tau)  = value(Pexp(1));
    sol.Pch(tau)   = value(P_ch(1));
    sol.Pdis(tau)  = value(P_dis(1));
    sol.Phv(tau)   = value(P_hv(1));
    sol.Pev(tau)   = value(P_ev(1));
    sol.Pcpv(tau)  = value(P_cpv(1));
    sol.Pcwt(tau)  = value(P_cwt(1));
    sol.Ebat(tau)  = value(Ebat(1));
    sol.Ehv(tau)   = value(Ehv(1));

    % Ft slack at executed point (k=1) — diagnostics only
    if use_Ft_stage2
        idx = tau + ft_offset;
        if idx >= 1 && idx <= numel(FtA)
            A = FtA{idx}; b = FtB{idx};
            if ~isempty(A)
                x_exec = [sol.Ebat(tau); sol.Ehv(tau); sol.Pgrid(tau)];
                svec = b - A*x_exec;
                [sol.ft_slack_exec(tau), sol.ft_active_row(tau)] = min(svec);
                rr = sol.ft_active_row(tau);
                if isfinite(rr)
                    sol.ft_active_A(:,tau) = A(rr,:).';
                    sol.ft_active_b(tau)   = b(rr);
                end
            end
        end
    end

    xtm1 = [sol.Ebat(tau); sol.Ehv(tau); sol.Pgrid(tau)];
    P_hv_prev = sol.Phv(tau);
    P_ev_prev = sol.Pev(tau);
end

fprintf('[VPP Dispatch-MRO] 滚动求解完成。\n');

%% Ft slack summary
if use_Ft_stage2 && ft_debug
    v = sol.ft_slack_exec(:);
    v = v(isfinite(v));
    if ~isempty(v)
        fprintf('[MRO][Ft-SLACK] exec slack: min=%.3g | p05=%.3g | median=%.3g\n', ...
            min(v), prctile(v,5), median(v));
    else
        fprintf('[MRO][Ft-SLACK] exec slack: (no valid slack values)\n');
    end
end

%% ============ 3) 成本汇总 + 事后偏差统计（口径A） ============
sol.cost_buy   = sum(c_buy(:)  .* sol.Pimp(:) * dt);
sol.rev_sell   = sum(c_sell(:) .* sol.Pexp(:) * dt);
sol.rev_ev     = sum(c_ev(:)   .* sol.Pev(:)  * dt);
sol.cost_curt  = sum((c_cpv*sol.Pcpv(:) + c_cwt*sol.Pcwt(:)) * dt);
sol.cost_deg   = sum(c_deg*(sol.Pch(:)+sol.Pdis(:)) * dt);

if c_peak>0
    sol.M = max(sol.Pimp);
    sol.cost_peak = c_peak*sol.M;
else
    sol.M = 0;
    sol.cost_peak = 0;
end

dev = abs(sol.Pgrid(:) - sol.P_ref(:));
dev = dev(isfinite(dev));
sol.dev_abs_sum = sum(dev) * dt;
sol.cost_settle = price_real_penalty * sol.dev_abs_sum;

% headline operating cost (不含期末残值)
sol.cost_op = sol.cost_buy - sol.rev_sell - sol.rev_ev + sol.cost_curt + sol.cost_deg + sol.cost_peak;
sol.cost_total = sol.cost_op + sol.cost_settle; % reference only
sol.cost = sol.cost_op;

% ---------- 期末储能残值 ----------
last_tau = find(sol.solver_time > 0, 1, 'last');
if isempty(last_tau)
    last_tau = 0;
end

if last_tau >= 1
    sol.Ebat_end = sol.Ebat(last_tau);
    sol.exec_horizon = last_tau;
else
    sol.Ebat_end = x0(1);
    sol.exec_horizon = 0;
end

sol.pi_end = pi_end;
sol.salvage_value = pi_end * sol.Ebat_end;

% 含期末储能残值的净成本
sol.cost_op_net    = sol.cost_op    - sol.salvage_value;
sol.cost_total_net = sol.cost_total - sol.salvage_value;

% attach Ft meta for reproducibility
sol.use_Ft_stage1 = use_Ft_stage1;
sol.use_Ft_stage2 = use_Ft_stage2;
sol.ft_offset     = ft_offset;
sol.Ft_tmin       = Ft_tmin;
sol.Ft_tmax       = Ft_tmax;
sol.beta_tail     = beta_tail;

% tightest times (top-5)
if use_Ft_stage2
    ss = sol.ft_slack_exec;
    [~, ord] = sort(ss);
    ord = ord(isfinite(ss(ord)));
    sol.ft_slack_exec_tightest = ord(1:min(5,numel(ord)));
else
    sol.ft_slack_exec_tightest = [];
end

fprintf(['[VPP Dispatch-MRO] Cost(op)=%.3f | Cost(op,net)=%.3f | ' ...
         'Salvage=%.3f | Settle(ind)=%.3f | Total(ref)=%.3f | Total(net)=%.3f\n'], ...
    sol.cost_op, sol.cost_op_net, sol.salvage_value, ...
    sol.cost_settle, sol.cost_total, sol.cost_total_net);

%% ============ 4) Plot (24h) ============
if noplot, return; end
ms_set_style();
t  = (1:N)';

clr = struct('grid',[0.1 0.1 0.1], 'imp',[0 0.45 0.74], 'exp',[0.85 0.33 0.1], ...
             'ch',[0 0.45 0.74], 'dis',[0.85 0.33 0.1], 'ebat',[0 0.5 0], ...
             'hv',[0.2 0.6 1], 'ev',[0.58 0.4 0.74], 'cpv',[0.93 0.69 0.13], 'cwt',[0.3 0.75 0.93], ...
             'pref',[0.25 0.25 0.25]);

figure('Name', '10MW VPP 调度结果 (MRO)', 'Position', [100 100 1200 600]);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
title(tl, sprintf('10MW VPP 鲁棒滚动调度结果 (MRO, FtS1=%d, FtS2=%d, offset=%d, beta=%.2f)', ...
    use_Ft_stage1, use_Ft_stage2, ft_offset, beta_tail), 'Interpreter','none');

ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
area(ax, t, -sol.Pexp, 'FaceAlpha', 0.25, 'EdgeColor','none');
area(ax, t,  sol.Pimp, 'FaceAlpha', 0.25, 'EdgeColor','none');
plot(ax, t,  sol.Pgrid,'-','Color', clr.grid,'LineWidth',1.6);
plot(ax, t,  sol.P_ref,'--','Color', clr.pref,'LineWidth',1.4);
yline(ax,0,'k:');
ylabel(ax,'功率 (kW)','Interpreter','none');
title(ax,'电网交互功率 (PCC)','Interpreter','none');
legend(ax, {'向电网售电','从电网买电','实时净交换','日前计划(仅展示)'}, ...
       'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');

ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
bar(ax, t, [sol.Pch, -sol.Pdis], 'stacked', 'BarWidth', 0.8);
title(ax,'储能系统 (BESS)','Interpreter','none'); ylabel(ax,'功率 (kW)','Interpreter','none');
yyaxis(ax,'right'); plot(ax, t, sol.Ebat, '.-', 'Color', clr.ebat, 'LineWidth',1.6);
ylabel(ax,'能量 (kWh)','Interpreter','none');
yyaxis(ax,'left');

ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
plot(ax, t, sol.Phv,'-','Color',clr.hv,'LineWidth',1.6);
plot(ax, t, sol.Pev,'-','Color',clr.ev,'LineWidth',1.6);
ylabel(ax,'功率 (kW)','Interpreter','none');
title(ax,'柔性负荷响应','Interpreter','none');
legend(ax, {'空调功率 (HVAC)', '电动汽车 (EV)'}, 'Location', 'northoutside', ...
    'Orientation', 'horizontal', 'Box', 'off');

ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
plot(ax, t, sol.Ehv,'-','Color',clr.hv,'LineWidth',1.6);
yline(ax,Eh_box(1),'--','Color',[.5 .5 .5]);
yline(ax,Eh_box(2),'--','Color',[.5 .5 .5]);
ylabel(ax,'热量 (kWh)','Interpreter','none');
title(ax,'空调热储能状态','Interpreter','none');

ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
curt = sol.Pcpv(:) + sol.Pcwt(:);
if all(abs(curt) < 1e-9)
    plot(ax, t, zeros(size(t)),'k-','LineWidth',1.2);
    ylim(ax, [-1 1]);
    text(ax,0.5,0.55,'Curtailment = 0','Units','normalized', ...
        'HorizontalAlignment','center','FontName','Microsoft YaHei');
else
    area(ax, t, sol.Pcpv, 'FaceAlpha',0.3, 'EdgeColor','none');
    area(ax, t, sol.Pcwt, 'FaceAlpha',0.3, 'EdgeColor','none');
end
ylabel(ax,'功率 (kW)','Interpreter','none');
title(ax,'新能源弃电','Interpreter','none');

ax = nexttile; axis(ax,'off');
txt = sprintf(['成本统计(口径A, 24h):\n' ...
               '运行成本(不含残值): %.2f 元\n' ...
               '含期末残值净成本: %.2f 元\n' ...
               '  - 购电成本: %.2f 元\n' ...
               '  - 售电收益: %.2f 元\n' ...
               '  - EV收益: %.2f 元\n' ...
               '  + 弃电惩罚: %.2f 元\n' ...
               '  + 退化成本: %.2f 元\n' ...
               '  + 需量费: %.2f 元\n' ...
               '\n期末电量: %.2f kWh\n' ...
               '期末残值: %.2f 元\n' ...
               '\n偏差指标(仅展示): %.2f 元\n' ...
               '合计(不含残值): %.2f 元\n' ...
               '合计(含残值): %.2f 元\n' ...
               '\nFtS1=%d | FtS2=%d | offset=%d | beta=%.2f'], ...
               sol.cost_op, sol.cost_op_net, ...
               sol.cost_buy, sol.rev_sell, sol.rev_ev, ...
               sol.cost_curt, sol.cost_deg, sol.cost_peak, ...
               sol.Ebat_end, sol.salvage_value, ...
               sol.cost_settle, sol.cost_total, sol.cost_total_net, ...
               use_Ft_stage1, use_Ft_stage2, ft_offset, beta_tail);
text(ax, 0.05, 0.95, txt, 'Units','normalized', ...
    'FontSize',11, 'FontName','Microsoft YaHei', ...
    'VerticalAlignment','top', 'Interpreter','none');

% Optional: plot Ft slack if available
if use_Ft_stage2
    figure('Name','Ft slack on executed trajectory','Position',[200 120 900 260]);
    plot(1:N, sol.ft_slack_exec, '-o'); grid on; box on;
    xlabel('t'); ylabel('min(b-Ax)'); title('Ft slack (executed point)');
end

end

%% ===== helpers =====
function v = get_opt(s, name, default)
if isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

function [Tbl, FtA, FtB, ft_offset, tmin, tmax] = readFtCSV_autofix(csv_file)
Tbl = readtable(csv_file);
assert(all(ismember({'t','a_Ebat','a_Ehv','a_Pgrid','b'}, Tbl.Properties.VariableNames)), ...
    'CSV 列名应包含: t, a_Ebat, a_Ehv, a_Pgrid, b');

tmin = min(Tbl.t);
tmax = max(Tbl.t);

if ~(tmin==0 || tmin==1)
    error('FtCSV 的 t 起点异常：min(t)=%g (只支持 0 或 1)', tmin);
end

ft_offset = 1 - tmin; % tmin=1 -> 0, tmin=0 -> 1
L = tmax + ft_offset;

FtA = cell(L,1);
FtB = cell(L,1);

for tt = tmin:tmax
    idx = tt + ft_offset;
    sel = (Tbl.t == tt);
    if any(sel)
        FtA{idx} = [Tbl.a_Ebat(sel), Tbl.a_Ehv(sel), Tbl.a_Pgrid(sel)];
        FtB{idx} = Tbl.b(sel);
    else
        FtA{idx} = [];
        FtB{idx} = [];
    end
end
end

function ms_set_style()
set(groot,'defaultFigureColor','w');
set(groot,'defaultAxesFontName','Microsoft YaHei');
set(groot,'defaultAxesFontSize',11);
set(groot,'defaultAxesLineWidth',0.8);
set(groot,'defaultLineLineWidth',1.2);
set(groot,'defaultAxesGridAlpha',0.18);
set(groot,'defaultAxesXGrid','on');
set(groot,'defaultAxesYGrid','on');
set(groot,'defaultAxesBox','on');
set(groot,'defaultTextInterpreter','none');
set(groot,'defaultLegendInterpreter','none');
set(groot,'defaultAxesTickLabelInterpreter','none');
end

function hvac = get_hvac_opts(opt)
hvac.track_on   = get_opt(opt,'hvac_track_on', true);
hvac.tv_on      = get_opt(opt,'hvac_tv_on',    true);
hvac.margin_on  = get_opt(opt,'hvac_margin_on',false);

hvac.delta         = get_opt(opt,'hvac_delta',    200);
hvac.lambda_track  = get_opt(opt,'hvac_lambda_track', 0.08);

hvac.m_dn          = get_opt(opt,'hvac_m_dn',5);
hvac.m_up          = get_opt(opt,'hvac_m_up',5);
hvac.lambda_margin = get_opt(opt,'hvac_lambda_margin',0.01);
hvac.lambda_tv     = get_opt(opt,'hvac_lambda_tv',0.03);

hvac.Ehv_ref       = get_opt(opt,'Ehv_ref',[]);
end

function hvac = finalize_hvac_ref(hvac, Eh_box_real, N)
if isempty(hvac.Ehv_ref)
    hvac.Ehv_ref = mean(Eh_box_real) * ones(1,N);
else
    hvac.Ehv_ref = hvac.Ehv_ref(:).';
    if numel(hvac.Ehv_ref)==1
        hvac.Ehv_ref = repmat(hvac.Ehv_ref,1,N);
    end
end
end

function ev = get_ev_opts(opt)
ev.tv_on     = get_opt(opt,'ev_tv_on',true);
ev.lambda_tv = get_opt(opt,'ev_lambda_tv',0.01);
end