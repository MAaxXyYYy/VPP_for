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
% Nominal IEEE33 options (NEW; metadata only; does NOT affect optimization):
%   opt.use_nominal_ieee33 (default true)
%   opt.bus_pcc   (default 1)
%   opt.bus_bess  (default 14)
%   opt.bus_hvac  (default 30)
%   opt.bus_ev    (default 8)
%   opt.bus_pv    (default 18)
%   opt.bus_wt    (default 25)
%
% Outputs:
%   - 常规调度结果与成本
%   - Ft 执行点 slack 诊断
%   - sol.dbg.* ：滚动窗口内部诊断
%   - sol.nominal_ieee33.* ：名义 IEEE33 节点映射结果（仅后处理，不参与优化）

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

% --- Nominal IEEE33 (NEW; metadata only) ---
use_nominal_ieee33 = get_opt(opt,'use_nominal_ieee33', true);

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

%% ============ 3.5) 名义 IEEE33 节点映射（仅后处理，不影响结果） ============
sol.use_nominal_ieee33 = use_nominal_ieee33;

if use_nominal_ieee33
    B = 33;

    nominal33 = struct();
    nominal33.tag = 'IEEE33_nominal';
    nominal33.note = ['Nominal IEEE33 attachment only: no power-flow, no voltage, ' ...
                      'no branch limits, no node-balance constraints are added.'];
    nominal33.ids = (1:B).';
    nominal33.slack_bus = 1;

    % 典型 IEEE33 支路，仅作名义拓扑标签
    nominal33.branch = [ ...
         1  2;
         2  3;
         3  4;
         4  5;
         5  6;
         6  7;
         7  8;
         8  9;
         9 10;
        10 11;
        11 12;
        12 13;
        13 14;
        14 15;
        15 16;
        16 17;
        17 18;
         2 19;
        19 20;
        20 21;
        21 22;
         3 23;
        23 24;
        24 25;
         6 26;
        26 27;
        27 28;
        28 29;
        29 30;
        30 31;
        31 32;
        32 33];

    % 名义资源挂接节点（只做结果投影）
    nominal33.resource_bus = struct();
    nominal33.resource_bus.PCC  = get_opt(opt,'bus_pcc',  1);
    nominal33.resource_bus.BESS = get_opt(opt,'bus_bess',14);
    nominal33.resource_bus.HVAC = get_opt(opt,'bus_hvac',30);
    nominal33.resource_bus.EV   = get_opt(opt,'bus_ev',   8);
    nominal33.resource_bus.PV   = get_opt(opt,'bus_pv',  18);
    nominal33.resource_bus.WT   = get_opt(opt,'bus_wt',  25);

    % 基础负荷名义分摊权重（不参与优化）
    w_bus = ones(B,1);
    w_bus(nominal33.slack_bus) = 0;
    w_bus = w_bus / sum(w_bus);
    nominal33.load_weight = w_bus;

    % 取执行轨迹上的量
    pv_inj = max(0, W_actual(1,:).' - sol.Pcpv(:));
    wt_inj = max(0, W_actual(2,:).' - sol.Pcwt(:));
    ld_base = max(0, W_actual(3,:).');

    % 储能净注入：放电为正，充电为负
    Pbess = sol.Pdis(:) - sol.Pch(:);

    bus = struct();
    bus.ids = nominal33.ids;
    bus.slack_bus = nominal33.slack_bus;
    bus.branch = nominal33.branch;
    bus.resource_bus = nominal33.resource_bus;

    bus.P_pv   = zeros(B,N);
    bus.P_wt   = zeros(B,N);
    bus.P_bess = zeros(B,N);
    bus.P_hvac = zeros(B,N);
    bus.P_ev   = zeros(B,N);
    bus.P_pcc  = zeros(B,N);

    % 基础负荷分摊到各节点
    bus.P_load_base = nominal33.load_weight * ld_base(:).';

    % 资源挂接
    bus.P_pv(nominal33.resource_bus.PV, :)     = pv_inj(:).';
    bus.P_wt(nominal33.resource_bus.WT, :)     = wt_inj(:).';
    bus.P_bess(nominal33.resource_bus.BESS, :) = Pbess(:).';
    bus.P_hvac(nominal33.resource_bus.HVAC, :) = sol.Phv(:).';
    bus.P_ev(nominal33.resource_bus.EV, :)     = sol.Pev(:).';
    bus.P_pcc(nominal33.resource_bus.PCC, :)   = sol.Pgrid(:).';

    % 正号表示对系统净注入
    bus.P_inj = bus.P_pcc + bus.P_pv + bus.P_wt + bus.P_bess ...
              - bus.P_load_base - bus.P_hvac - bus.P_ev;

    % 这里只做记账自检；由于没有网络约束，不作为可行性判断
    bus.balance_residual = sum(bus.P_inj,1).';
    bus.balance_residual_maxabs = max(abs(bus.balance_residual));

    sol.nominal_ieee33 = bus;
    sol.nominal_ieee33_meta = nominal33;
else
    sol.nominal_ieee33 = struct();
    sol.nominal_ieee33_meta = struct();
end

fprintf('\n==================== 调度结果汇总 ====================\n');
fprintf('运行成本（不含期末残值） : %10.3f 元\n', sol.cost_op);
fprintf('净运行成本（含期末残值） : %10.3f 元\n', sol.cost_op_net);
fprintf('购电成本                 : %10.3f 元\n', sol.cost_buy);
fprintf('售电收益                 : %10.3f 元\n', sol.rev_sell);
fprintf('EV收益                   : %10.3f 元\n', sol.rev_ev);
fprintf('弃电惩罚                 : %10.3f 元\n', sol.cost_curt);
fprintf('储能退化成本             : %10.3f 元\n', sol.cost_deg);
fprintf('需量费用                 : %10.3f 元\n', sol.cost_peak);
fprintf('期末储能电量             : %10.3f kWh\n', sol.Ebat_end);
fprintf('期末储能残值             : %10.3f 元\n', sol.salvage_value);
fprintf('偏差结算指标（仅展示）   : %10.3f 元\n', sol.cost_settle);
fprintf('合计成本（不含残值）     : %10.3f 元\n', sol.cost_total);
fprintf('合计成本（含残值）       : %10.3f 元\n', sol.cost_total_net);
fprintf('执行时域长度             : %10d\n',   sol.exec_horizon);
fprintf('Ft开关                   : Stage1=%d, Stage2=%d\n', use_Ft_stage1, use_Ft_stage2);
fprintf('Ft时间偏移               : %10d\n', ft_offset);
fprintf('滚动终端权重 beta_tail   : %10.3f\n', beta_tail);

if use_Ft_stage2
    v = sol.ft_slack_exec(isfinite(sol.ft_slack_exec));
    if ~isempty(v)
        fprintf('Ft执行点裕度             : min=%8.4f, p05=%8.4f, median=%8.4f\n', ...
            min(v), prctile(v,5), median(v));
    end
end
fprintf('=====================================================\n');

%% ============ 4) Plot (24h) ============
if noplot, return; end
ms_set_style();
t  = (1:N)';

clr = struct( ...
    'grid',[0.10 0.10 0.10], ...
    'imp' ,[0.00 0.45 0.74], ...
    'exp' ,[0.85 0.33 0.10], ...
    'ch'  ,[0.00 0.45 0.74], ...
    'dis' ,[0.85 0.33 0.10], ...
    'ebat',[0.00 0.50 0.00], ...
    'hv'  ,[0.20 0.60 1.00], ...
    'ev'  ,[0.58 0.40 0.74], ...
    'cpv' ,[0.93 0.69 0.13], ...
    'cwt' ,[0.30 0.75 0.93]);

figure('Name', '10MW VPP 调度结果 (MRO)', 'Position', [100 100 1220 660], 'Color','w');
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
title(tl, sprintf('10MW VPP 鲁棒滚动调度结果 (MRO, FtS1=%d, FtS2=%d, offset=%d, beta=%.2f)', ...
    use_Ft_stage1, use_Ft_stage2, ft_offset, beta_tail), ...
    'Interpreter','none');

% ---------- 1) PCC ----------
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
h1 = area(ax, t, -sol.Pexp, 'FaceAlpha', 0.25, 'EdgeColor','none');
h2 = area(ax, t,  sol.Pimp, 'FaceAlpha', 0.25, 'EdgeColor','none');
h3 = plot(ax, t,  sol.Pgrid, '-', 'Color', clr.grid, 'LineWidth', 1.8);
yline(ax,0,'k:');
xlim(ax,[1 N]);
xticks(ax,1:2:N);
xtickangle(ax,0);
ylabel(ax,'功率 (kW)','Interpreter','none');
xlabel(ax,'时段','Interpreter','none');
title(ax,'电网交互功率 (PCC)','Interpreter','none');
legend(ax, [h1 h2 h3], {'向电网售电','从电网买电','实时净交换'}, ...
       'Location','northoutside','Orientation','horizontal','Box','off');

% ---------- 2) BESS ----------
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
hb = bar(ax, t, [sol.Pch, -sol.Pdis], 'stacked', 'BarWidth', 0.78, 'LineStyle','none');
hb(1).FaceColor = clr.ch;
hb(2).FaceColor = clr.dis;
ylabel(ax,'功率 (kW)','Interpreter','none');
xlabel(ax,'时段','Interpreter','none');
title(ax,'储能系统 (BESS)','Interpreter','none');
xlim(ax,[1 N]);
xticks(ax,1:2:N);
xtickangle(ax,0);

yyaxis(ax,'right');
he = plot(ax, t, sol.Ebat, '.-', 'Color', clr.ebat, 'LineWidth',1.8, 'MarkerSize',10);
ylabel(ax,'能量 (kWh)','Interpreter','none');
yyaxis(ax,'left');

legend(ax, [hb(1) hb(2) he], {'充电功率','放电功率','储能电量'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off');

% ---------- 3) HVAC power ----------
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
bar(ax, t, sol.Phv, 0.72, 'FaceColor', clr.hv, 'EdgeColor','none', 'FaceAlpha',0.90);
xlim(ax,[1 N]);
xticks(ax,1:2:N);
xtickangle(ax,0);
ylabel(ax,'功率 (kW)','Interpreter','none');
xlabel(ax,'时段','Interpreter','none');
title(ax,'空调功率 (HVAC)','Interpreter','none');

% ---------- 4) EV power ----------
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
bar(ax, t, sol.Pev, 0.72, 'FaceColor', clr.ev, 'EdgeColor','none', 'FaceAlpha',0.90);
xlim(ax,[1 N]);
xticks(ax,1:2:N);
xtickangle(ax,0);
ylabel(ax,'功率 (kW)','Interpreter','none');
xlabel(ax,'时段','Interpreter','none');
title(ax,'电动汽车功率 (EV)','Interpreter','none');

% ---------- 5) HVAC thermal state ----------
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
h1 = plot(ax, t, sol.Ehv, '-', 'Color', clr.hv, 'LineWidth',1.8);
h2 = yline(ax, Eh_box(1), '--', 'Color',[.55 .55 .55], 'LineWidth',1.0);
h3 = yline(ax, Eh_box(2), '--', 'Color',[.55 .55 .55], 'LineWidth',1.0);

eh_lo = min([Eh_box(1); sol.Ehv(:)]);
eh_hi = max([Eh_box(2); sol.Ehv(:)]);
pad = max(0.03*(eh_hi-eh_lo), 0.02*max(abs(sol.Ehv(:))) + 1e-6);
ylim(ax, [eh_lo-pad, eh_hi+pad]);

xlim(ax,[1 N]);
xticks(ax,1:2:N);
xtickangle(ax,0);
ylabel(ax,'热量 (kWh)','Interpreter','none');
xlabel(ax,'时段','Interpreter','none');
title(ax,'空调热储能状态','Interpreter','none');
legend(ax, [h1 h2 h3], {'热状态','下界','上界'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off');

% ---------- 6) curtailment ----------
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
curt = sol.Pcpv(:) + sol.Pcwt(:);
if all(abs(curt) < 1e-9)
    plot(ax, t, zeros(size(t)), 'k-', 'LineWidth',1.2);
    ylim(ax, [-1 1]);
    text(ax,0.5,0.55,'Curtailment = 0','Units','normalized', ...
        'HorizontalAlignment','center','FontName','Microsoft YaHei');
else
    hb = bar(ax, t, [sol.Pcpv(:), sol.Pcwt(:)], 'stacked', ...
        'BarWidth',0.78, 'LineStyle','none');
    hb(1).FaceColor = clr.cpv;
    hb(2).FaceColor = clr.cwt;
    hb(1).FaceAlpha = 0.90;
    hb(2).FaceAlpha = 0.90;
    legend(ax, {'光伏弃电','风电弃电'}, ...
        'Location','northoutside','Orientation','horizontal','Box','off');
end
xlim(ax,[1 N]);
xticks(ax,1:2:N);
xtickangle(ax,0);
ylabel(ax,'功率 (kW)','Interpreter','none');
xlabel(ax,'时段','Interpreter','none');
title(ax,'新能源弃电','Interpreter','none');

% Optional: plot Ft slack if available
if use_Ft_stage2
    figure('Name','Ft slack on executed trajectory','Position',[200 120 900 260],'Color','w');
    plot(1:N, sol.ft_slack_exec, '-o', 'LineWidth',1.2);
    grid on; box on;
    xlabel('t'); ylabel('min(b-Ax)'); title('Ft slack (executed point)');
    xtickangle(gca,0);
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

% 字体与字号
set(groot,'defaultAxesFontName','Microsoft YaHei');
set(groot,'defaultTextFontName','Microsoft YaHei');
set(groot,'defaultAxesFontSize',11);
set(groot,'defaultTextFontSize',11);
set(groot,'defaultLegendFontSize',10);

% 坐标轴与线条
set(groot,'defaultAxesLineWidth',0.9);
set(groot,'defaultLineLineWidth',1.5);
set(groot,'defaultAxesBox','on');
set(groot,'defaultAxesLayer','top');
set(groot,'defaultAxesTickDir','out');
set(groot,'defaultAxesTickLength',[0.010 0.010]);

% 网格
set(groot,'defaultAxesXGrid','on');
set(groot,'defaultAxesYGrid','on');
set(groot,'defaultAxesGridAlpha',0.12);
set(groot,'defaultAxesMinorGridAlpha',0.08);
set(groot,'defaultAxesGridColor',[0.15 0.15 0.15]);

% 刻度标签
set(groot,'defaultAxesXTickLabelRotation',0);

% 解释器
set(groot,'defaultTextInterpreter','none');
set(groot,'defaultLegendInterpreter','none');
set(groot,'defaultAxesTickLabelInterpreter','none');

% 图例
set(groot,'defaultLegendBox','off');
set(groot,'defaultLegendLocation','best');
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