function sol = vpp_dispatch_ED_roll(opt)
% vpp_dispatch_ED_roll
% -------------------------------------------------------------------------
% Rolling Deterministic Economic Dispatch (ED-ROLL)
%
% Unified with MRO conventions:
%   - Rolling MPC: solve each tau, apply first step only
%   - k=1 uses actual, k>1 uses forecast
%   - Optional Ft via edroll_use_Ft (default false)
%   - Daily terminal value only when t_end == N
%   - No P_ref tracking / no settlement in optimization
%
% Cost display logic aligned with MRO:
%   - sol.cost          = sol.cost_op  (headline operating cost, 不含期末残值)
%   - sol.cost_op_net   = sol.cost_op - pi_end * Ebat_end
%   - sol.cost_total    = sol.cost_op
%   - sol.cost_total_net= sol.cost_op_net
%
% Suggested baseline meaning:
%   - ED-ROLL: deterministic rolling MPC
%   - If you want "same guardrail" comparison, set edroll_use_Ft = true
%
% Outputs:
%   sol.cost_op       = operating cost (不含期末残值)
%   sol.cost_op_net   = net operating cost (含期末残值)
%   sol.cost_total    = same as cost_op
%   sol.cost_total_net= same as cost_op_net
%   sol.cost          = sol.cost_op
%   sol.mode          = 'ED_ROLL' or 'ED_ROLL_Ft'
% -------------------------------------------------------------------------

%% ============ 0) Defaults ============
if nargin<1, opt = struct(); end

% --- Files ---
param_file = get_opt(opt,'param_file','WDRO_FOR.mat');
csv_file   = get_opt(opt,'csv','WDRO_FOR.csv');
assert(exist(param_file,'file')==2, '未找到参数文件：%s', param_file);
if get_opt(opt,'edroll_use_Ft',false)
    assert(exist(csv_file,'file')==2, '启用Ft但未找到运行域 CSV：%s', csv_file);
end

% --- Solver / rolling window ---
solver_name = get_opt(opt,'solver','gurobi');
Hwin        = get_opt(opt,'Hwin',12);

% --- Plot switch ---
noplot      = get_opt(opt,'noplot', false);

% --- Ft switch ---
edroll_use_Ft = get_opt(opt,'edroll_use_Ft', false);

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
c_ev   = get_opt(opt,'c_ev',   0.40);

% --- Daily terminal value ---
pi_end = get_opt(opt,'pi_end', 0.8*max(c_buy));

% --- HVAC/EV opts ---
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

% actual (optional)
W_actual = get_opt(opt,'W_actual', W_forecast);
assert(all(size(W_actual)==size(W_forecast)), 'opt.W_actual size must match forecast');

% prices length fix
if numel(c_buy) ~= N,  c_buy  = repmat(c_buy(1),  1, N); end
if numel(c_sell) ~= N, c_sell = repmat(c_sell(1), 1, N); end
if isscalar(c_ev), c_ev = c_ev*ones(1,N); else, c_ev = c_ev(:).'; end
if numel(c_ev) ~= N,   c_ev = repmat(c_ev(1), 1, N); end

% initial state
x0 = get_opt(opt,'x0',[5000; 25000; 0]);
x0 = x0(:);

% hvac ref finalize
hvac = finalize_hvac_ref(hvac, Eh_box, N);

% Ft
FtA = []; FtB = []; ft_offset = 0;
Ft_tmin = NaN; Ft_tmax = NaN;
if edroll_use_Ft
    [~, FtA, FtB, ft_offset, Ft_tmin, Ft_tmax] = readFtCSV_autofix(csv_file);
    fprintf('[ED-ROLL] FtCSV t-range: [%g, %g] | ft_offset=%d (idx=t+offset)\n', ...
        Ft_tmin, Ft_tmax, ft_offset);
end

fprintf('[VPP Dispatch-ED-ROLL] 开始滚动求解 (N=%d, Hwin=%d, Ft=%d)...\n', N, Hwin, edroll_use_Ft);

%% ============ 2) Rolling MPC solve ============
xtm1 = x0;          % state at t-1: [Ebat; Ehv; Pgrid]
P_hv_prev = 0;
P_ev_prev = 0;

% containers
sol.Pgrid= zeros(N,1); sol.Pimp = zeros(N,1); sol.Pexp = zeros(N,1);
sol.Pch  = zeros(N,1); sol.Pdis = zeros(N,1); sol.Phv  = zeros(N,1); sol.Pev  = zeros(N,1);
sol.Pcpv = zeros(N,1); sol.Pcwt = zeros(N,1);
sol.Ebat = zeros(N,1); sol.Ehv  = zeros(N,1);
sol.solver_time = zeros(N,1);
sol.mode = ternary(edroll_use_Ft,'ED_ROLL_Ft','ED_ROLL');

for tau = 1:N
    t_end = min(N, tau+Hwin-1);
    Hh = t_end - tau + 1;

    % decision vars (window)
    P_ch  = sdpvar(Hh,1);  P_dis = sdpvar(Hh,1);
    P_hv  = sdpvar(Hh,1);  P_ev  = sdpvar(Hh,1);
    P_cpv = sdpvar(Hh,1);  P_cwt = sdpvar(Hh,1);
    u     = binvar(Hh,1);

    Ebat  = sdpvar(Hh,1);  Ehv   = sdpvar(Hh,1);
    Pgrid = sdpvar(Hh,1);
    Pimp  = sdpvar(Hh,1);  Pexp  = sdpvar(Hh,1);
    M     = sdpvar(1);

    Con = []; Cost = 0;

    % optional aux vars
    if hvac.track_on,   zeta_track = sdpvar(Hh,1); else, zeta_track = []; end %#ok<NASGU>
    if hvac.margin_on,  s_dn_in    = sdpvar(Hh,1); s_up_in = sdpvar(Hh,1);
    else,               s_dn_in    = [];           s_up_in = []; end %#ok<NASGU>
    if hvac.tv_on,      zeta_tv    = sdpvar(Hh,1); else, zeta_tv = []; end %#ok<NASGU>
    if ev.tv_on,        zeta_ev    = sdpvar(Hh,1); else, zeta_ev = []; end %#ok<NASGU>

    for k = 1:Hh
        t = tau + (k-1);

        % data convention: k=1 uses actual, k>1 uses forecast
        if k==1
            data_src = W_actual;
        else
            data_src = W_forecast;
        end

        pv_data  = data_src(1, t);
        wt_data  = data_src(2, t);
        ld_data  = data_src(3, t);
        cev_data = data_src(4, t);
        h_data   = data_src(5, t);
        lev_data = data_src(6, t);

        % EV feasibility projection (aligned with MRO)
        lev_data = min(lev_data, Pev_sta);
        cev_data = max(cev_data, lev_data);

        % dynamics
        if k==1
            Con = [Con; Ebat(k) == xtm1(1) + (eta_c*P_ch(k) - (1/eta_d)*P_dis(k))*dt];
            Con = [Con; Ehv(k)  == rho*xtm1(2) + (eta_hv*P_hv(k))*dt + h_data];
            Con = [Con; -Rgrid <= Pgrid(k) - xtm1(3) <= Rgrid];
        else
            Con = [Con; Ebat(k) == Ebat(k-1) + (eta_c*P_ch(k) - (1/eta_d)*P_dis(k))*dt];
            Con = [Con; Ehv(k)  == rho*Ehv(k-1) + (eta_hv*P_hv(k))*dt + h_data];
            Con = [Con; -Rgrid <= Pgrid(k) - Pgrid(k-1) <= Rgrid];
        end

        % power balance
        Con = [Con; ...
            Pgrid(k) == ld_data + P_hv(k) + P_ch(k) - P_dis(k) + P_ev(k) ...
                       - (pv_data - P_cpv(k)) - (wt_data - P_cwt(k)) ];

        % bounds / PCC
        Con = [Con; Ebat_box(1) <= Ebat(k) <= Ebat_box(2)];
        Con = [Con; Eh_box(1)   <= Ehv(k)  <= Eh_box(2)];
        Con = [Con; 0 <= P_ch(k)  <= Pch_max];
        Con = [Con; 0 <= P_dis(k) <= Pdis_max];
        Con = [Con; 0 <= P_hv(k)  <= Phv_max];
        Con = [Con; lev_data <= P_ev(k) <= min(cev_data, Pev_sta)];
        Con = [Con; 0 <= P_cpv(k) <= alpha_pv*pv_data];
        Con = [Con; 0 <= P_cwt(k) <= alpha_wt*wt_data];
        Con = [Con; P_ch(k)  <= u(k)*Pch_max];
        Con = [Con; P_dis(k) <= (1-u(k))*Pdis_max];

        Con = [Con; Pgrid(k) == Pimp(k) - Pexp(k)];
        Con = [Con; 0 <= Pimp(k) <= Pimp_max,  0 <= Pexp(k) <= Pexp_max];
        Con = [Con; 0 <= M,  Pimp(k) <= M];

        % Ft constraint
        if edroll_use_Ft
            idx = t + ft_offset;
            if idx >= 1 && idx <= numel(FtA)
                A = FtA{idx}; b = FtB{idx};
                if ~isempty(A)
                    Con = [Con; A*[Ebat(k); Ehv(k); Pgrid(k)] <= b];
                end
            end
        end

        % economic objective
        Cost = Cost + (c_buy(t)*Pimp(k) - c_sell(t)*Pexp(k) ...
                       + c_cpv*P_cpv(k) + c_cwt*P_cwt(k) ...
                       + c_deg*(P_ch(k)+P_dis(k)) ...
                       - c_ev(t)*P_ev(k)) * dt;

        % optional penalties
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

    % daily terminal value only if window hits end-of-day
    if t_end == N
        Cost = Cost - pi_end * Ebat(Hh);
    end

    Cost = Cost + c_peak*M;

    opts = sdpsettings('solver',solver_name,'verbose',0);
    t_s = tic;
    soln = optimize(Con, Cost, opts);
    sol.solver_time(tau) = toc(t_s);

    if soln.problem ~= 0
        fprintf(2, '[VPP Dispatch-ED-ROLL] infeasible at tau=%d: %s\n', tau, yalmiperror(soln.problem));
        break;
    end

    % apply first step
    sol.Pgrid(tau) = value(Pgrid(1));
    sol.Pimp (tau) = value(Pimp(1));
    sol.Pexp (tau) = value(Pexp(1));
    sol.Pch  (tau) = value(P_ch(1));
    sol.Pdis (tau) = value(P_dis(1));
    sol.Phv  (tau) = value(P_hv(1));
    sol.Pev  (tau) = value(P_ev(1));
    sol.Pcpv (tau) = value(P_cpv(1));
    sol.Pcwt (tau) = value(P_cwt(1));
    sol.Ebat (tau) = value(Ebat(1));
    sol.Ehv  (tau) = value(Ehv(1));

    xtm1 = [sol.Ebat(tau); sol.Ehv(tau); sol.Pgrid(tau)];
    P_hv_prev = sol.Phv(tau);
    P_ev_prev = sol.Pev(tau);

    if mod(tau,6)==0
        fprintf('... completed tau = %d/%d\n', tau, N);
    end
end

fprintf('[VPP Dispatch-ED-ROLL] 滚动求解完成。\n');

%% ============ 3) Cost breakdown ============
sol.cost_buy  = sum(c_buy(:)  .* sol.Pimp(:) * dt);
sol.rev_sell  = sum(c_sell(:) .* sol.Pexp(:) * dt);
sol.rev_ev    = sum(c_ev(:)   .* sol.Pev(:)  * dt);
sol.cost_curt = sum((c_cpv*sol.Pcpv(:) + c_cwt*sol.Pcwt(:)) * dt);
sol.cost_deg  = sum(c_deg*(sol.Pch(:)+sol.Pdis(:)) * dt);

if c_peak>0
    sol.M = max(sol.Pimp);
    sol.cost_peak = c_peak*sol.M;
else
    sol.M = 0;
    sol.cost_peak = 0;
end

% headline operating cost (不含期末残值)
sol.cost_op = sol.cost_buy - sol.rev_sell - sol.rev_ev + sol.cost_curt + sol.cost_deg + sol.cost_peak;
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

% unified net cost fields
sol.cost_op_net    = sol.cost_op - sol.salvage_value;
sol.cost_total     = sol.cost_op;
sol.cost_total_net = sol.cost_op_net;

% attach Ft meta
sol.edroll_use_Ft = edroll_use_Ft;
sol.ft_offset     = ft_offset;
sol.Ft_tmin       = Ft_tmin;
sol.Ft_tmax       = Ft_tmax;

fprintf(['[VPP Dispatch-ED-ROLL] Cost(op)=%.3f | Cost(op,net)=%.3f | ' ...
         'Salvage=%.3f | Total(ref)=%.3f | Total(net)=%.3f\n'], ...
    sol.cost_op, sol.cost_op_net, sol.salvage_value, ...
    sol.cost_total, sol.cost_total_net);

%% ============ 4) Plot ============
if noplot
    return;
end

plot_roll_style(sol, P, struct( ...
    'title', sprintf('10MW VPP 经济滚动调度结果 (ED-ROLL, Ft=%d, offset=%d)', edroll_use_Ft, ft_offset), ...
    'edroll_use_Ft', edroll_use_Ft, ...
    'ft_offset', ft_offset));

end


%% ======================= plotting =======================

function plot_roll_style(sol, P, cfg)
if nargin<3, cfg=struct(); end
ttl = getfield_def(cfg,'title','ED-ROLL');
edroll_use_Ft = getfield_def(cfg,'edroll_use_Ft',false);
ft_offset = getfield_def(cfg,'ft_offset',0);

ms_set_style();
N = numel(sol.Pgrid);
t = (1:N)';

clr = struct('grid',[0.1 0.1 0.1], 'imp',[0 0.45 0.74], 'exp',[0.85 0.33 0.1], ...
             'ch',[0 0.45 0.74], 'dis',[0.85 0.33 0.1], 'ebat',[0 0.5 0], ...
             'hv',[0.2 0.6 1], 'ev',[0.58 0.4 0.74], 'cpv',[0.93 0.69 0.13], 'cwt',[0.3 0.75 0.93]);

figure('Name', ttl, 'Position', [100 100 1200 600]);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
hT = title(tl, ttl); set_txt(hT);

% (1) PCC
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
h1 = area(ax, t, -sol.Pexp, 'FaceColor', clr.exp, 'FaceAlpha', 0.25, 'EdgeColor','none');
h2 = area(ax, t,  sol.Pimp, 'FaceColor', clr.imp, 'FaceAlpha', 0.25, 'EdgeColor','none');
h3 = plot(ax, t,  sol.Pgrid,'-','Color', clr.grid,'LineWidth',1.6);
yline(ax,0,'k:');
hy = ylabel(ax,'功率 (kW)'); set_txt(hy);
ht = title(ax,'电网交互功率 (PCC)'); set_txt(ht);
lg = legend(ax, [h1,h2,h3], {'向电网售电','从电网买电','实时净交换'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off');
set_txt(lg);

% (2) BESS
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
b = bar(ax, t, [sol.Pch, -sol.Pdis], 'stacked', 'BarWidth', 0.8);
b(1).FaceColor=clr.ch;  b(1).EdgeColor='none';
b(2).FaceColor=clr.dis; b(2).EdgeColor='none';
yyaxis(ax,'right');
h_soc = plot(ax, t, sol.Ebat, '.-', 'Color', clr.ebat, 'LineWidth',1.6);
ax.YColor = clr.ebat;
hy = ylabel(ax,'能量 (kWh)'); set_txt(hy);
ylim(ax, P.Ebat_box.*[0.98 1.02]);
yyaxis(ax,'left');
hy = ylabel(ax,'功率 (kW)'); set_txt(hy);
ht = title(ax,'储能系统 (BESS)'); set_txt(ht);
lg = legend(ax, [b(1),b(2),h_soc], {'充电功率','放电功率','电池电量(SOC)'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off');
set_txt(lg);

% (3) flex loads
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
yline(ax,P.Eh_box(1),'--','Color',[.5 .5 .5]);
yline(ax,P.Eh_box(2),'--','Color',[.5 .5 .5]);
hy = ylabel(ax,'热量 (kWh)'); set_txt(hy);
ht = title(ax,'空调热储能状态'); set_txt(ht);
lg = legend(ax, h_th, {'室内热储能 (对应温度)'}, 'Location','northoutside','Box','off');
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

% (6) cost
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
               '\n合计(不含残值): %.2f 元\n' ...
               '合计(含残值): %.2f 元\n' ...
               '\nFt=%d | offset=%d'], ...
               sol.cost_op, sol.cost_op_net, ...
               sol.cost_buy, sol.rev_sell, sol.rev_ev, ...
               sol.cost_curt, sol.cost_deg, sol.cost_peak, ...
               sol.Ebat_end, sol.salvage_value, ...
               sol.cost_total, sol.cost_total_net, ...
               edroll_use_Ft, ft_offset);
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
hvac.track_on   = get_opt(opt,'hvac_track_on',true);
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
if length(hvac.Ehv_ref)==1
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