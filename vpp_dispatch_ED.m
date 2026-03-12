function sol = vpp_dispatch_ED(opt)
% vpp_dispatch_ED
% -------------------------------------------------------------------------
% Deterministic Economic Dispatch (ED) - ONE-SHOT + OPTIONAL OPEN-LOOP EXEC
%
% ROOT-CLEAN semantics:
%   Stage A: solve one-shot deterministic plan on W_data (typically forecast)
%   Stage B: if W_actual is provided and ed_execute_on_actual=true,
%            replay the planned control sequence under actual disturbances
%            in an open-loop manner, and return the EXECUTED trajectory/cost.
%
% This is recommended for Monte Carlo evaluation, because otherwise ED only
% reports nominal planning cost and will look artificially constant across
% samples.
%
% Main behavior:
%   - Planning optimization objective: operating cost only
%   - Optional Ft via ed_use_Ft (default false)
%   - Daily terminal value: -pi_end * Ebat(N)
%   - No P_ref tracking / no settlement in optimization
%
% Unified cost display logic:
%   - sol.cost          = sol.cost_op  (headline operating cost, 不含期末残值)
%   - sol.cost_op_net   = sol.cost_op - pi_end * Ebat_end
%   - sol.cost_total    = sol.cost_op
%   - sol.cost_total_net= sol.cost_op_net
%
% Output convention:
%   - sol.Pgrid / sol.Ebat / ... = executed trajectory if rollout is enabled
%                                  otherwise = nominal plan trajectory
%   - sol.Pgrid_plan / sol.Ebat_plan / ... = nominal one-shot plan
%   - sol.cost_op      = returned trajectory operating cost (if rollout), else nominal cost
%   - sol.cost_op_net  = returned trajectory net operating cost (含残值)
%   - sol.cost_op_plan = nominal planned cost
%   - sol.cost_op_plan_net = nominal planned net cost (含残值)
%   - sol.P_ref        = nominal planned Pgrid
%
% Suggested baseline meaning:
%   - ED: open-loop deterministic baseline
%   - For MC, pass opt.W_actual to get ex-post open-loop execution results
% -------------------------------------------------------------------------

%% ============ 0) Defaults ============
if nargin<1, opt = struct(); end

% --- Files ---
param_file = get_opt(opt,'param_file','WDRO_FOR.mat');
csv_file   = get_opt(opt,'csv','WDRO_FOR.csv');
assert(exist(param_file,'file')==2, '未找到参数文件：%s', param_file);
if get_opt(opt,'ed_use_Ft',false)
    assert(exist(csv_file,'file')==2, '启用Ft但未找到运行域 CSV：%s', csv_file);
end

% --- Solver ---
solver_name = get_opt(opt,'solver','gurobi');

% --- Plot switch ---
noplot = get_opt(opt,'noplot', false);

% --- Ft switch ---
ed_use_Ft = get_opt(opt,'ed_use_Ft', false);

% --- Execution switch ---
% If W_actual is provided and this flag is true, return open-loop executed trajectory.
ed_execute_on_actual = get_opt(opt,'ed_execute_on_actual', true);

% --- Actual execution saturation switch ---
% In open-loop replay, actuator commands are clipped to actual feasible bounds.
ed_actual_saturate = get_opt(opt,'ed_actual_saturate', true);

% --- Prices ---
p_valley = 0.35; p_flat = 0.65; p_peak = 1.05; p_spike = 1.30;
c_buy_def = [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
             p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)];
c_buy  = get_opt(opt,'c_buy', c_buy_def);
c_sell = get_opt(opt,'c_sell', 0.30 * ones(size(c_buy)));

c_cpv  = get_opt(opt,'c_cpv', 10.0);
c_cwt  = get_opt(opt,'c_cwt', 10.0);
c_deg  = get_opt(opt,'c_deg', 0.17);
c_peak = get_opt(opt,'c_peak', 0.00);
c_ev   = get_opt(opt,'c_ev',   0.60);

% --- Daily terminal value ---
pi_end = get_opt(opt,'pi_end', 0.8*max(c_buy));

% --- Optional smooth/comfort penalties ---
hvac = get_hvac_opts(opt);
ev   = get_ev_opts(opt);

%% ============ 1) Load params & data ============
S = load(param_file);
assert(isfield(S,'WDDBG') && isfield(S.WDDBG,'params') && isfield(S.WDDBG,'w_seq'), ...
    '参数文件 .mat 必须包含 WDDBG.params 和 WDDBG.w_seq');

P = S.WDDBG.params;
W_forecast = S.WDDBG.w_seq;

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

% prices length fix
if numel(c_buy) ~= N,  c_buy  = repmat(c_buy(1),  1, N); end
if numel(c_sell) ~= N, c_sell = repmat(c_sell(1), 1, N); end
if isscalar(c_ev), c_ev = c_ev*ones(1,N); else, c_ev = c_ev(:).'; end
if numel(c_ev) ~= N,   c_ev = repmat(c_ev(1), 1, N); end

% initial state
x0 = get_opt(opt,'x0',[5000; 25000; 0]);
x0 = x0(:);

% planning data (nominal)
W_data = get_opt(opt,'W_data', W_forecast);
assert(all(size(W_data)==size(W_forecast)), 'opt.W_data size must match WDDBG.w_seq');

% actual data for open-loop replay
W_actual = get_opt(opt,'W_actual', []);
has_actual = ~isempty(W_actual);
if has_actual
    assert(all(size(W_actual)==size(W_forecast)), 'opt.W_actual size must match WDDBG.w_seq');
end

% HVAC ref finalize
hvac = finalize_hvac_ref(hvac, Eh_box, N);

% Ft
FtA = []; FtB = []; ft_offset = 0;
Ft_tmin = NaN; Ft_tmax = NaN;
if ed_use_Ft
    [~, FtA, FtB, ft_offset, Ft_tmin, Ft_tmax] = readFtCSV_autofix(csv_file);
    fprintf('[ED] FtCSV t-range: [%g, %g] | ft_offset=%d (idx=t+offset)\n', ...
        Ft_tmin, Ft_tmax, ft_offset);
end

fprintf('[VPP Dispatch-ED] ONE-SHOT solving (N=%d, Ft=%d)...\n', N, ed_use_Ft);

%% ============ 2) One-shot planning optimization ============
P_ch  = sdpvar(N,1);  P_dis = sdpvar(N,1);
P_hv  = sdpvar(N,1);  P_ev  = sdpvar(N,1);
P_cpv = sdpvar(N,1);  P_cwt = sdpvar(N,1);
u     = binvar(N,1);

Ebat  = sdpvar(N,1);  Ehv   = sdpvar(N,1);
Pgrid = sdpvar(N,1);
Pimp  = sdpvar(N,1);  Pexp  = sdpvar(N,1);
M     = sdpvar(1);

Con = []; Cost = 0;

% optional aux vars
if hvac.track_on,   zeta_track = sdpvar(N,1); else, zeta_track = []; end %#ok<NASGU>
if hvac.margin_on,  s_dn_in    = sdpvar(N,1); s_up_in = sdpvar(N,1);
else,               s_dn_in    = [];          s_up_in = []; end %#ok<NASGU>
if hvac.tv_on,      zeta_tv    = sdpvar(N,1); else, zeta_tv = []; end %#ok<NASGU>
if ev.tv_on,        zeta_ev    = sdpvar(N,1); else, zeta_ev = []; end %#ok<NASGU>

for t = 1:N
    pv_data  = W_data(1, t);
    wt_data  = W_data(2, t);
    ld_data  = W_data(3, t);
    cev_data = W_data(4, t);
    h_data   = W_data(5, t);
    lev_data = W_data(6, t);

    % sanitize EV nominal data
    lev_data = min(max(lev_data,0), Pev_sta);
    cev_data = max(max(cev_data,0), lev_data);

    % dynamics
    if t==1
        Con = [Con; Ebat(t) == x0(1) + (eta_c*P_ch(t) - (1/eta_d)*P_dis(t))*dt];
        Con = [Con; Ehv(t)  == rho*x0(2) + (eta_hv*P_hv(t))*dt + h_data];
        Con = [Con; -Rgrid <= Pgrid(t) - x0(3) <= Rgrid];
    else
        Con = [Con; Ebat(t) == Ebat(t-1) + (eta_c*P_ch(t) - (1/eta_d)*P_dis(t))*dt];
        Con = [Con; Ehv(t)  == rho*Ehv(t-1) + (eta_hv*P_hv(t))*dt + h_data];
        Con = [Con; -Rgrid <= Pgrid(t) - Pgrid(t-1) <= Rgrid];
    end

    % power balance
    Con = [Con; ...
        Pgrid(t) == ld_data + P_hv(t) + P_ch(t) - P_dis(t) + P_ev(t) ...
                    - (pv_data - P_cpv(t)) - (wt_data - P_cwt(t)) ];

    % bounds / mutual exclusion / PCC
    Con = [Con; Ebat_box(1) <= Ebat(t) <= Ebat_box(2)];
    Con = [Con; Eh_box(1)   <= Ehv(t)  <= Eh_box(2)];
    Con = [Con; 0 <= P_ch(t)  <= Pch_max];
    Con = [Con; 0 <= P_dis(t) <= Pdis_max];
    Con = [Con; 0 <= P_hv(t)  <= Phv_max];
    Con = [Con; lev_data <= P_ev(t) <= min(cev_data, Pev_sta)];
    Con = [Con; 0 <= P_cpv(t) <= alpha_pv*pv_data];
    Con = [Con; 0 <= P_cwt(t) <= alpha_wt*wt_data];
    Con = [Con; P_ch(t)  <= u(t)*Pch_max];
    Con = [Con; P_dis(t) <= (1-u(t))*Pdis_max];

    Con = [Con; Pgrid(t) == Pimp(t) - Pexp(t)];
    Con = [Con; 0 <= Pimp(t) <= Pimp_max,  0 <= Pexp(t) <= Pexp_max];
    Con = [Con; 0 <= M,  Pimp(t) <= M];

    % Ft constraint
    if ed_use_Ft
        idx = t + ft_offset;
        if idx >= 1 && idx <= numel(FtA)
            A = FtA{idx}; b = FtB{idx};
            if ~isempty(A)
                Con = [Con; A*[Ebat(t); Ehv(t); Pgrid(t)] <= b];
            end
        end
    end

    % economic objective
    Cost = Cost + (c_buy(t)*Pimp(t) - c_sell(t)*Pexp(t) ...
                   + c_cpv*P_cpv(t) + c_cwt*P_cwt(t) ...
                   + c_deg*(P_ch(t)+P_dis(t)) ...
                   - c_ev(t)*P_ev(t)) * dt;

    % optional penalties
    if hvac.track_on
        Con = [Con; zeta_track(t) >=  Ehv(t)-hvac.Ehv_ref(t)-hvac.delta; ...
                     zeta_track(t) >= -Ehv(t)+hvac.Ehv_ref(t)-hvac.delta; zeta_track(t) >= 0];
        Cost = Cost + hvac.lambda_track * zeta_track(t) * dt;
    end
    if hvac.margin_on
        Con = [Con; s_dn_in(t) >= (Eh_box(1)+hvac.m_dn) - Ehv(t); ...
                     s_up_in(t) >= Ehv(t) - (Eh_box(2)-hvac.m_up); ...
                     s_dn_in(t) >= 0; s_up_in(t) >= 0];
        Cost = Cost + hvac.lambda_margin * (s_dn_in(t)+s_up_in(t)) * dt;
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

% daily terminal value
Cost = Cost - pi_end * Ebat(N);
Cost = Cost + c_peak*M;

opts = sdpsettings('solver',solver_name,'verbose',0);
soln = optimize(Con, Cost, opts);

if soln.problem ~= 0
    error('[VPP Dispatch-ED] ONE-SHOT infeasible: %s', yalmiperror(soln.problem));
end

fprintf('[VPP Dispatch-ED] ONE-SHOT solved.\n');

%% ============ 3) Pack nominal plan ============
plan.Pgrid = value(Pgrid);
plan.Pimp  = value(Pimp);
plan.Pexp  = value(Pexp);
plan.Pch   = value(P_ch);
plan.Pdis  = value(P_dis);
plan.Phv   = value(P_hv);
plan.Pev   = value(P_ev);
plan.Pcpv  = value(P_cpv);
plan.Pcwt  = value(P_cwt);
plan.Ebat  = value(Ebat);
plan.Ehv   = value(Ehv);

plan.cost_buy  = sum(c_buy(:)  .* plan.Pimp(:) * dt);
plan.rev_sell  = sum(c_sell(:) .* plan.Pexp(:) * dt);
plan.rev_ev    = sum(c_ev(:)   .* plan.Pev(:)  * dt);
plan.cost_curt = sum((c_cpv*plan.Pcpv(:) + c_cwt*plan.Pcwt(:)) * dt);
plan.cost_deg  = sum(c_deg*(plan.Pch(:)+plan.Pdis(:)) * dt);

if c_peak>0
    plan.M = max(plan.Pimp);
    plan.cost_peak = c_peak*plan.M;
else
    plan.M = 0;
    plan.cost_peak = 0;
end

plan.cost_op = plan.cost_buy - plan.rev_sell - plan.rev_ev + plan.cost_curt + plan.cost_deg + plan.cost_peak;

% plan salvage / net cost
plan.Ebat_end = plan.Ebat(end);
plan.salvage_value = pi_end * plan.Ebat_end;
plan.cost_op_net = plan.cost_op - plan.salvage_value;
plan.cost_total = plan.cost_op;
plan.cost_total_net = plan.cost_op_net;

%% ============ 4) Optional actual open-loop rollout ============
use_actual_rollout = has_actual && ed_execute_on_actual;

if use_actual_rollout
    fprintf('[VPP Dispatch-ED] Replaying nominal plan under W_actual (open-loop)...\n');

    ex.Pch  = zeros(N,1);
    ex.Pdis = zeros(N,1);
    ex.Phv  = zeros(N,1);
    ex.Pev  = zeros(N,1);
    ex.Pcpv = zeros(N,1);
    ex.Pcwt = zeros(N,1);

    ex.Ebat = zeros(N,1);
    ex.Ehv  = zeros(N,1);
    ex.Pgrid= zeros(N,1);
    ex.Pimp = zeros(N,1);
    ex.Pexp = zeros(N,1);

    for t = 1:N
        pv_act  = max(W_actual(1,t),0);
        wt_act  = max(W_actual(2,t),0);
        ld_act  = max(W_actual(3,t),0);
        cev_act = max(W_actual(4,t),0);
        h_act   = W_actual(5,t);
        lev_act = max(W_actual(6,t),0);

        lev_act = min(lev_act, Pev_sta);
        cev_act = max(cev_act, lev_act);
        ev_ub_act = min(cev_act, Pev_sta);

        % start from nominal planned control
        ex.Pch(t)  = plan.Pch(t);
        ex.Pdis(t) = plan.Pdis(t);
        ex.Phv(t)  = plan.Phv(t);
        ex.Pev(t)  = plan.Pev(t);
        ex.Pcpv(t) = plan.Pcpv(t);
        ex.Pcwt(t) = plan.Pcwt(t);

        % optional saturation to actual feasible actuator bounds
        if ed_actual_saturate
            ex.Pch(t)  = clip(ex.Pch(t),  0, Pch_max);
            ex.Pdis(t) = clip(ex.Pdis(t), 0, Pdis_max);
            ex.Phv(t)  = clip(ex.Phv(t),  0, Phv_max);

            ex.Pev(t)  = clip(ex.Pev(t), lev_act, ev_ub_act);
            ex.Pcpv(t) = clip(ex.Pcpv(t), 0, alpha_pv*pv_act);
            ex.Pcwt(t) = clip(ex.Pcwt(t), 0, alpha_wt*wt_act);
        end

        % state update under actual disturbance and executed controls
        if t == 1
            ex.Ebat(t) = x0(1) + (eta_c*ex.Pch(t) - (1/eta_d)*ex.Pdis(t))*dt;
            ex.Ehv(t)  = rho*x0(2) + (eta_hv*ex.Phv(t))*dt + h_act;
        else
            ex.Ebat(t) = ex.Ebat(t-1) + (eta_c*ex.Pch(t) - (1/eta_d)*ex.Pdis(t))*dt;
            ex.Ehv(t)  = rho*ex.Ehv(t-1) + (eta_hv*ex.Phv(t))*dt + h_act;
        end

        % actual power balance gives realized PCC exchange
        ex.Pgrid(t) = ld_act + ex.Phv(t) + ex.Pch(t) - ex.Pdis(t) + ex.Pev(t) ...
                    - (pv_act - ex.Pcpv(t)) - (wt_act - ex.Pcwt(t));

        % realized import/export split
        ex.Pimp(t) = max(ex.Pgrid(t), 0);
        ex.Pexp(t) = max(-ex.Pgrid(t),0);
    end

    ex.cost_buy  = sum(c_buy(:)  .* ex.Pimp(:) * dt);
    ex.rev_sell  = sum(c_sell(:) .* ex.Pexp(:) * dt);
    ex.rev_ev    = sum(c_ev(:)   .* ex.Pev(:)  * dt);
    ex.cost_curt = sum((c_cpv*ex.Pcpv(:) + c_cwt*ex.Pcwt(:)) * dt);
    ex.cost_deg  = sum(c_deg*(ex.Pch(:)+ex.Pdis(:)) * dt);

    if c_peak>0
        ex.M = max(ex.Pimp);
        ex.cost_peak = c_peak*ex.M;
    else
        ex.M = 0;
        ex.cost_peak = 0;
    end

    ex.cost_op = ex.cost_buy - ex.rev_sell - ex.rev_ev + ex.cost_curt + ex.cost_deg + ex.cost_peak;
    ex.Ebat_end = ex.Ebat(end);
    ex.salvage_value = pi_end * ex.Ebat_end;
    ex.cost_op_net = ex.cost_op - ex.salvage_value;
    ex.cost_total = ex.cost_op;
    ex.cost_total_net = ex.cost_op_net;

    % Returned trajectory = executed trajectory
    sol.Pgrid = ex.Pgrid;
    sol.Pimp  = ex.Pimp;
    sol.Pexp  = ex.Pexp;
    sol.Pch   = ex.Pch;
    sol.Pdis  = ex.Pdis;
    sol.Phv   = ex.Phv;
    sol.Pev   = ex.Pev;
    sol.Pcpv  = ex.Pcpv;
    sol.Pcwt  = ex.Pcwt;
    sol.Ebat  = ex.Ebat;
    sol.Ehv   = ex.Ehv;

    sol.cost_buy  = ex.cost_buy;
    sol.rev_sell  = ex.rev_sell;
    sol.rev_ev    = ex.rev_ev;
    sol.cost_curt = ex.cost_curt;
    sol.cost_deg  = ex.cost_deg;
    sol.cost_peak = ex.cost_peak;
    sol.M         = ex.M;
    sol.cost_op   = ex.cost_op;
    sol.Ebat_end  = ex.Ebat_end;
    sol.salvage_value = ex.salvage_value;
    sol.cost_op_net = ex.cost_op_net;
    sol.cost_total = ex.cost_total;
    sol.cost_total_net = ex.cost_total_net;
    sol.cost      = sol.cost_op;
    sol.exec_mode = 'open_loop_actual';

else
    % Returned trajectory = nominal plan trajectory
    sol.Pgrid = plan.Pgrid;
    sol.Pimp  = plan.Pimp;
    sol.Pexp  = plan.Pexp;
    sol.Pch   = plan.Pch;
    sol.Pdis  = plan.Pdis;
    sol.Phv   = plan.Phv;
    sol.Pev   = plan.Pev;
    sol.Pcpv  = plan.Pcpv;
    sol.Pcwt  = plan.Pcwt;
    sol.Ebat  = plan.Ebat;
    sol.Ehv   = plan.Ehv;

    sol.cost_buy  = plan.cost_buy;
    sol.rev_sell  = plan.rev_sell;
    sol.rev_ev    = plan.rev_ev;
    sol.cost_curt = plan.cost_curt;
    sol.cost_deg  = plan.cost_deg;
    sol.cost_peak = plan.cost_peak;
    sol.M         = plan.M;
    sol.cost_op   = plan.cost_op;
    sol.Ebat_end  = plan.Ebat_end;
    sol.salvage_value = plan.salvage_value;
    sol.cost_op_net = plan.cost_op_net;
    sol.cost_total = plan.cost_total;
    sol.cost_total_net = plan.cost_total_net;
    sol.cost      = sol.cost_op;
    sol.exec_mode = 'nominal_plan';
end

%% ============ 5) Attach nominal plan for observation ============
sol.Pgrid_plan = plan.Pgrid;
sol.Pimp_plan  = plan.Pimp;
sol.Pexp_plan  = plan.Pexp;
sol.Pch_plan   = plan.Pch;
sol.Pdis_plan  = plan.Pdis;
sol.Phv_plan   = plan.Phv;
sol.Pev_plan   = plan.Pev;
sol.Pcpv_plan  = plan.Pcpv;
sol.Pcwt_plan  = plan.Pcwt;
sol.Ebat_plan  = plan.Ebat;
sol.Ehv_plan   = plan.Ehv;

sol.cost_buy_plan  = plan.cost_buy;
sol.rev_sell_plan  = plan.rev_sell;
sol.rev_ev_plan    = plan.rev_ev;
sol.cost_curt_plan = plan.cost_curt;
sol.cost_deg_plan  = plan.cost_deg;
sol.cost_peak_plan = plan.cost_peak;
sol.M_plan         = plan.M;
sol.cost_op_plan   = plan.cost_op;

sol.Ebat_end_plan      = plan.Ebat_end;
sol.salvage_value_plan = plan.salvage_value;
sol.cost_op_plan_net   = plan.cost_op_net;
sol.cost_total_plan    = plan.cost_total;
sol.cost_total_plan_net= plan.cost_total_net;

% Use nominal plan as reference observation
sol.P_ref = sol.Pgrid_plan(:);

sol.mode = ternary(ed_use_Ft,'ED_Ft','ED');
sol.pi_end = pi_end;
sol.ed_use_Ft = ed_use_Ft;
sol.ft_offset = ft_offset;
sol.Ft_tmin = Ft_tmin;
sol.Ft_tmax = Ft_tmax;

fprintf(['[VPP Dispatch-ED] Cost(plan)=%.3f | Cost(plan,net)=%.3f | ' ...
         'Cost(returned)=%.3f | Cost(returned,net)=%.3f | mode=%s | exec=%s\n'], ...
    sol.cost_op_plan, sol.cost_op_plan_net, ...
    sol.cost_op, sol.cost_op_net, sol.mode, sol.exec_mode);

%% ============ 6) Plot ============
if noplot
    return;
end

ttl = sprintf('10MW VPP 经济调度结果 (ED, Ft=%d, offset=%d, exec=%s)', ...
    ed_use_Ft, ft_offset, sol.exec_mode);
plot_ed_mro_style(sol, P, struct('title',ttl,'ed_use_Ft',ed_use_Ft,'ft_offset',ft_offset));

end


%% ======================= plotting =======================

function plot_ed_mro_style(sol, P, cfg)
if nargin<3, cfg=struct(); end
ttl = getfield_def(cfg,'title','ED');
ed_use_Ft = getfield_def(cfg,'ed_use_Ft',false);
ft_offset = getfield_def(cfg,'ft_offset',0);

ms_set_style();

N = numel(sol.Pgrid);
t = (1:N)';

clr = struct('grid',[0.1 0.1 0.1], 'imp',[0 0.45 0.74], 'exp',[0.85 0.33 0.1], ...
             'ch',[0 0.45 0.74], 'dis',[0.85 0.33 0.1], 'ebat',[0 0.5 0], ...
             'hv',[0.2 0.6 1], 'ev',[0.58 0.4 0.74], 'cpv',[0.93 0.69 0.13], 'cwt',[0.3 0.75 0.93], ...
             'plan',[0.35 0.35 0.35]);

figure('Name', ttl, 'Position', [100 100 1200 600]);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
hT = title(tl, ttl); set_txt(hT);

% (1) PCC
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
h1 = area(ax, t, -sol.Pexp, 'FaceColor', clr.exp, 'FaceAlpha', 0.25, 'EdgeColor','none');
h2 = area(ax, t,  sol.Pimp, 'FaceColor', clr.imp, 'FaceAlpha', 0.25, 'EdgeColor','none');
h3 = plot(ax, t,  sol.Pgrid,'-','Color', clr.grid,'LineWidth',1.6);
if isfield(sol,'Pgrid_plan') && ~isempty(sol.Pgrid_plan)
    h4 = plot(ax, t, sol.Pgrid_plan,'--','Color',clr.plan,'LineWidth',1.2);
else
    h4 = [];
end
yline(ax,0,'k:');
hy = ylabel(ax,'功率 (kW)'); set_txt(hy);
ht = title(ax,'电网交互功率 (PCC)'); set_txt(ht);
if isempty(h4)
    lg = legend(ax, [h1,h2,h3], {'向电网售电','从电网买电','返回轨迹'}, ...
        'Location','northoutside','Orientation','horizontal','Box','off');
else
    lg = legend(ax, [h1,h2,h3,h4], {'向电网售电','从电网买电','返回轨迹','名义计划'}, ...
        'Location','northoutside','Orientation','horizontal','Box','off');
end
set_txt(lg);

% (2) BESS
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
b = bar(ax, t, [sol.Pch, -sol.Pdis], 'stacked', 'BarWidth', 0.8);
b(1).FaceColor=clr.ch;  b(1).EdgeColor='none';
b(2).FaceColor=clr.dis; b(2).EdgeColor='none';
yyaxis(ax,'right');
h_soc = plot(ax, t, sol.Ebat, '.-', 'Color', clr.ebat, 'LineWidth',1.6);
if isfield(sol,'Ebat_plan') && ~isempty(sol.Ebat_plan)
    hold(ax,'on');
    plot(ax, t, sol.Ebat_plan, '--', 'Color', clr.plan, 'LineWidth',1.0);
end
ax.YColor = clr.ebat;
hy = ylabel(ax,'能量 (kWh)'); set_txt(hy);
ylim(ax, P.Ebat_box.*[0.98 1.02]);
yyaxis(ax,'left');
hy = ylabel(ax,'功率 (kW)'); set_txt(hy);
ht = title(ax,'储能系统 (BESS)'); set_txt(ht);
lg = legend(ax, [b(1),b(2),h_soc], {'充电功率','放电功率','返回电池电量'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off');
set_txt(lg);

% (3) flexible loads
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
h_hv = plot(ax, t, sol.Phv,'-','Color',clr.hv,'LineWidth',1.6);
h_ev = plot(ax, t, sol.Pev,'-','Color',clr.ev,'LineWidth',1.6);
hy = ylabel(ax,'功率 (kW)'); set_txt(hy);
ht = title(ax,'柔性负荷响应'); set_txt(ht);
lg = legend(ax, [h_hv,h_ev], {'空调功率 (HVAC)','电动汽车 (EV)'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off');
set_txt(lg);

% (4) HVAC energy
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
h_th = plot(ax, t, sol.Ehv,'-','Color',clr.hv,'LineWidth',1.6);
if isfield(sol,'Ehv_plan') && ~isempty(sol.Ehv_plan)
    plot(ax, t, sol.Ehv_plan,'--','Color',clr.plan,'LineWidth',1.0);
end
yline(ax,P.Eh_box(1),'--','Color',[.5 .5 .5]);
yline(ax,P.Eh_box(2),'--','Color',[.5 .5 .5]);
hy = ylabel(ax,'热量 (kWh)'); set_txt(hy);
ht = title(ax,'空调热储能状态'); set_txt(ht);
lg = legend(ax, h_th, {'返回热储能'}, 'Location','northoutside','Box','off');
set_txt(lg);

% (5) curtailment
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
curt = sol.Pcpv(:) + sol.Pcwt(:);
if all(abs(curt) < 1e-9)
    plot(ax, t, zeros(size(t)),'k-','LineWidth',1.2);
    ylim(ax, [-1 1]);
    h = text(ax,0.5,0.55,'Curtailment = 0','Units','normalized', ...
        'HorizontalAlignment','center');
    set_txt(h);
else
    h_cpv = area(ax, t, sol.Pcpv, 'FaceColor', clr.cpv, 'FaceAlpha',0.3, 'EdgeColor','none');
    h_cwt = area(ax, t, sol.Pcwt, 'FaceColor', clr.cwt, 'FaceAlpha',0.3, 'EdgeColor','none');
    lg = legend(ax, [h_cpv,h_cwt], {'光伏弃电','风电弃电'}, ...
        'Location','northoutside','Orientation','horizontal','Box','off');
    set_txt(lg);
end
hy = ylabel(ax,'功率 (kW)'); set_txt(hy);
ht = title(ax,'新能源弃电'); set_txt(ht);

% (6) cost text
ax = nexttile; axis(ax,'off');
txt = sprintf(['成本统计(口径A, 24h):\n' ...
               '返回运行成本(不含残值): %.2f 元\n' ...
               '返回含期末残值净成本: %.2f 元\n' ...
               '  - 购电成本: %.2f 元\n' ...
               '  - 售电收益: %.2f 元\n' ...
               '  - EV收益: %.2f 元\n' ...
               '  + 弃电惩罚: %.2f 元\n' ...
               '  + 退化成本: %.2f 元\n' ...
               '  + 需量费: %.2f 元\n' ...
               '\n返回期末电量: %.2f kWh\n' ...
               '返回期末残值: %.2f 元\n' ...
               '\n名义计划成本(不含残值): %.2f 元\n' ...
               '名义计划含残值净成本: %.2f 元\n' ...
               '名义计划期末电量: %.2f kWh\n' ...
               '名义计划期末残值: %.2f 元\n' ...
               '\nFt=%d | offset=%d | exec=%s'], ...
               sol.cost_op, sol.cost_op_net, ...
               sol.cost_buy, sol.rev_sell, sol.rev_ev, ...
               sol.cost_curt, sol.cost_deg, sol.cost_peak, ...
               sol.Ebat_end, sol.salvage_value, ...
               sol.cost_op_plan, sol.cost_op_plan_net, ...
               sol.Ebat_end_plan, sol.salvage_value_plan, ...
               ed_use_Ft, ft_offset, sol.exec_mode);
h = text(ax, 0.05, 0.95, txt, 'Units','normalized', 'VerticalAlignment','top');
set_txt(h);
end


%% ======================= helpers =======================

function v = get_opt(s, name, default)
if isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

function v = getfield_def(s, name, def)
if isstruct(s) && isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = def;
end
end

function out = ternary(cond, a, b)
if cond
    out = a;
else
    out = b;
end
end

function y = clip(x, lb, ub)
y = min(max(x,lb),ub);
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

ft_offset = 1 - tmin;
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

function hvac = get_hvac_opts(opt)
hvac.track_on   = get_opt(opt,'hvac_track_on',false);
hvac.tv_on      = get_opt(opt,'hvac_tv_on',true);
hvac.margin_on  = get_opt(opt,'hvac_margin_on',false);

hvac.delta      = get_opt(opt,'hvac_delta',200);
hvac.m_dn       = get_opt(opt,'hvac_m_dn',5);
hvac.m_up       = get_opt(opt,'hvac_m_up',5);

hvac.lambda_track  = get_opt(opt,'hvac_lambda_track',0.08);
hvac.lambda_margin = get_opt(opt,'hvac_lambda_margin',0.01);
hvac.lambda_tv     = get_opt(opt,'hvac_lambda_tv',0.03);
hvac.Ehv_ref       = get_opt(opt,'Ehv_ref',[]);
end

function hvac = finalize_hvac_ref(hvac, Eh_box_real, N)
if isempty(hvac.Ehv_ref)
    mid = mean(Eh_box_real);
    hvac.Ehv_ref = mid * ones(1,N);
end
if numel(hvac.Ehv_ref)==1
    hvac.Ehv_ref = repmat(hvac.Ehv_ref,1,N);
end
end

function ev = get_ev_opts(opt)
ev.tv_on     = get_opt(opt,'ev_tv_on',true);
ev.lambda_tv = get_opt(opt,'ev_lambda_tv',0.01);
end

function set_txt(h)
try, set(h,'FontName','Microsoft YaHei'); end
try, set(h,'Interpreter','none'); end
end

function ms_set_style()
set(groot,'defaultFigureColor','w');
set(groot,'defaultAxesFontName','Microsoft YaHei');
set(groot,'defaultTextFontName','Microsoft YaHei');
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