function sol = vpp_dispatch_roll_ED(opt)
% VPP Rolling Dispatch (Economic Dispatch - ED - Version)
%
% *** 算例 1 对照组 (V5.5) ***
%   - 关键: 移除了 F_t (可行域) 约束。
%   - 保留: MRO 滚动逻辑, W_actual/W_forecast
%   - 保留: P_hv 和 P_ev 的“软平滑” (lambda_tv)，以确保公平对比
%
% (*** 关键修复 V-Fix ***)
%   1. 修复了 'N1' 拼写错误 (在第 2 节)
%   2. 将求解失败时的 'error()' 替换为 'break;' (在第 3 节)

%% ============ 0) 加载参数与设定默认值 ============
if nargin<1, opt = struct(); end
% --- A) 调度专用参数 (经济/目标/求解器) ---
c_buy  = get_opt(opt,'c_buy',[0.45 0.45 0.45 0.50 0.55 0.65 0.75 0.75 0.65 0.55 0.50 0.45]);
c_sell = get_opt(opt,'c_sell',0.8 * c_buy);
c_cpv  = get_opt(opt,'c_cpv',0.02);
c_cwt  = get_opt(opt,'c_cwt',0.02);
c_deg  = get_opt(opt,'c_deg',0.08);
c_peak = get_opt(opt,'c_peak',0.00);
c_ev   = get_opt(opt,'c_ev',0.60);
% --- (关键修改) 增加 HVAC 和 EV 的平滑选项 ---
hvac = get_hvac_opts(opt); % (包含 hvac.tv_on, hvac.lambda_tv)
ev   = get_ev_opts(opt);   % (新增)
Hwin = get_opt(opt,'Hwin',6);
x0   = get_opt(opt,'x0',[55; 50; 0]);
solver_name = get_opt(opt,'solver','cplex');
% --- B) 从 .mat 加载共享的物理参数和序列 ---
% csv_file   = get_opt(opt,'csv','region_vpp3D_WDRO.csv'); % (ED 不需要 CSV)
param_file = get_opt(opt,'param_file', 'wdro_debug_24h.mat');
assert(exist(param_file,'file')==2, '未找到参数文件：%s', param_file);
fprintf('[VPP Dispatch-ED] 正在从 %s 加载共享参数...\n', param_file);
S = load(param_file);
assert(isfield(S, 'WDDBG') && isfield(S.WDDBG, 'params') && isfield(S.WDDBG, 'w_seq'), ...
       '参数文件 .mat 必须包含 WDDBG.params 和 WDDBG.w_seq');
P = S.WDDBG.params;
W = S.WDDBG.w_seq;
% ... (物理参数加载保持不变) ...
dt         = P.dt;
eta_c      = P.eta_c;
eta_d      = P.eta_d;
rho        = P.rho_hv;
eta_hv     = P.eta_hv;
Ebat_box   = P.Ebat_box;
Eh_box     = P.Eh_box;
Pimp_max   = P.Pgrid_box(2);
Pexp_max   = -P.Pgrid_box(1);
Pch_max    = P.Pch_max;
Pdis_max   = P.Pdis_max;
Phv_max    = P.Phv_max;
Pev_sta    = P.Pev_sta;
Rgrid      = P.Rgrid;
alpha_pv   = P.alpha_pv;
alpha_wt   = P.alpha_wt;
% MRO 数据加载
W_forecast = W;
W_actual = get_opt(opt, 'W_actual', W_forecast);
fprintf('[VPP Dispatch-ED] MRO 数据已加载 (区分 Actual 和 Forecast)。\n');
N  = size(W_forecast, 2);
assert(size(W_actual, 2) == N, 'W_actual 和 W_forecast 的时段数 (N) 必须相同');
% ... (价格序列修正保持不变) ...
if numel(c_buy) ~= N, c_buy = repmat(c_buy(1), 1, N); end
if numel(c_sell) ~= N, c_sell = repmat(c_sell(1), 1, N); end
if isscalar(c_ev), c_ev = c_ev*ones(1,N); else, c_ev = c_ev(:).'; end
if numel(c_ev) ~= N, c_ev = repmat(c_ev(1), 1, N); end
%% ============ 1) 读取 Ft + 初值检查/投影 ============
% --- (*** 关键修改: ED 模式下删除 F_t 检查 ***) ---
xtm1 = x0; % (ED 模式直接使用原始 x0)
% (为 TV 惩罚准备 P_hv 和 P_ev 的前一时刻值)
P_hv_prev = 0; 
P_ev_prev = 0; 
%% ============ 2) 容器 (用于存储滚动结果) ============
% (*** 关键修复 1：修正 N1 拼写错误 ***)
sol.Pgrid= zeros(N,1); sol.Pimp = zeros(N,1); sol.Pexp = zeros(N,1);
sol.Pch  = zeros(N,1); sol.Pdis = zeros(N,1); sol.Phv  = zeros(N,1); sol.Pev  = zeros(N,1);
sol.Pcpv = zeros(N,1); sol.Pcwt = zeros(N,1);
sol.Ebat = zeros(N,1); sol.Ehv  = zeros(N,1);
sol.cost = 0;          sol.breakdown = struct();
%% ============ 3) 滚动求解 ============
fprintf('[VPP Dispatch-ED] 开始滚动求解 (N=%d, Hwin=%d)...\n', N, Hwin);
for tau = 1:N
    t_end = min(N, tau+Hwin-1);
    Hh = t_end - tau + 1;
    
    % --- 变量定义 ---
    P_ch  = sdpvar(Hh,1);  P_dis = sdpvar(Hh,1);
    P_hv  = sdpvar(Hh,1);  P_ev  = sdpvar(Hh,1);
    P_cpv = sdpvar(Hh,1);  P_cwt = sdpvar(Hh,1);
    u     = binvar(Hh,1);
    Ebat  = sdpvar(Hh,1);  Ehv   = sdpvar(Hh,1);
    Pgrid = sdpvar(Hh,1);
    Pimp  = sdpvar(Hh,1);  Pexp  = sdpvar(Hh,1);
    M     = sdpvar(1);
    
    Con = [];  Cost = 0;
    
    % --- 分离 sdpvar 变量 ---
    if hvac.track_on,   zeta_track = sdpvar(Hh,1); else, zeta_track = []; end
    if hvac.margin_on,  s_dn_in    = sdpvar(Hh,1); s_up_in    = sdpvar(Hh,1);
    else,               s_dn_in    = [];           s_up_in    = [];        end
    if hvac.tv_on,      zeta_tv    = sdpvar(Hh,1); else, zeta_tv    = []; end
    if ev.tv_on,        zeta_ev    = sdpvar(Hh,1); else, zeta_ev    = []; end 
    
    % --- 循环构建约束 (k=1...Hh) ---
    for k=1:Hh
        t  = tau + (k-1);
        
        % MRO 数据选择
        if k == 1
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
        
        % 约束构建
        if k==1
            Con = [Con; Ebat(k) == xtm1(1) + (eta_c*P_ch(k) - (1/eta_d)*P_dis(k))*dt];
            Con = [Con; Ehv(k)  == rho*xtm1(2) + (eta_hv*P_hv(k))*dt + h_data];
            Con = [Con; -Rgrid <= Pgrid(k) - xtm1(3) <= Rgrid];
        else
            Con = [Con; Ebat(k) == Ebat(k-1) + (eta_c*P_ch(k) - (1/eta_d)*P_dis(k))*dt];
            Con = [Con; Ehv(k)  == rho*Ehv(k-1) + (eta_hv*P_hv(k))*dt + h_data];
            Con = [Con; -Rgrid <= Pgrid(k) - Pgrid(k-1) <= Rgrid];
        end
        
        % 功率平衡
        Con = [Con; ...
            Pgrid(k) == ld_data + P_hv(k) + P_ch(k) - P_dis(k) + P_ev(k) ...
                       - (pv_data - P_cpv(k)) - (wt_data - P_cwt(k)) ];
                   
        Con = [Con; Ebat_box(1) <= Ebat(k) <= Ebat_box(2)];
        Con = [Con; Eh_box(1)   <= Ehv(k)  <= Eh_box(2)];
        Con = [Con; 0 <= P_ch(k)  <= Pch_max];
        Con = [Con; 0 <= P_dis(k) <= Pdis_max];
        Con = [Con; 0 <= P_hv(k)  <= Phv_max];
        Con = [Con; lev_data <= P_ev(k)  <= min(cev_data, Pev_sta)];
        Con = [Con; 0 <= P_cpv(k) <= alpha_pv*pv_data];
        Con = [Con; 0 <= P_cwt(k) <= alpha_wt*wt_data];
        Con = [Con; P_ch(k)  <= u(k)*Pch_max];
        Con = [Con; P_dis(k) <= (1-u(k))*Pdis_max];
        Con = [Con; Pgrid(k) == Pimp(k) - Pexp(k)];
        Con = [Con; 0 <= Pimp(k) <= Pimp_max,  0 <= Pexp(k) <= Pexp_max];
        Con = [Con; 0 <= M,  Pimp(k) <= M];
        
        % --- (*** 关键修改: ED 模式下删除 F_t 约束 ***) ---
        
        % 成本
        Cost = Cost + (c_buy(t)*Pimp(k) - c_sell(t)*Pexp(k) ...
                       + c_cpv*P_cpv(k) + c_cwt*P_cwt(k) ...
                       + c_deg*(P_ch(k)+P_dis(k)) ...
                       - c_ev(t)*P_ev(k)) * dt;
                   
        % （可选）HVAC 目标
        % (注意: run_case1 脚本会设置 hvac.track_on = false 来创建“纯粹 ED”)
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
        
        % --- HVAC 软平滑 (与 MRO 保持一致) ---
        % (注意: run_case1 脚本会设置 hvac.tv_on = false 来创建“纯粹 ED”)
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
        
        % --- EV 软平滑 (与 MRO 保持一致) ---
        % (注意: run_case1 脚本会设置 ev.tv_on = false 来创建“纯粹 ED”)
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
    
    Cost = Cost + c_peak * M;
    
    % MILP 求解
    opts = sdpsettings('solver',solver_name,'verbose',0);
    soln = optimize(Con, Cost, opts);
    
    % (*** 关键修复 2：将 error 替换为 break ***)
    if soln.problem ~= 0
        % (这是 ED 模式，它 *预期* 会在极端事件时失败)
        fprintf(2, '[VPP Dispatch-ED] --- ED 在 tau=%d 遇到不可行解 (符合预期)，终止滚动。 yalmip: %s ---\n', ...
                tau, yalmiperror(soln.problem));
        
        % 不抛出错误，而是跳出 for 循环。
        % 这样函数将正常结束，并返回已经计算出的 sol(1:tau-1) 数据。
        break;
    end
    
    % 取首时段 (k=1) 并推进
    sol.Pgrid(tau,1) = value(Pgrid(1));
    sol.Pimp (tau,1) = value(Pimp(1));
    sol.Pexp (tau,1) = value(Pexp(1));
    sol.Pch  (tau,1) = value(P_ch(1));
    sol.Pdis (tau,1) = value(P_dis(1));
    sol.Phv  (tau,1) = value(P_hv(1));
    sol.Pev  (tau,1) = value(P_ev(1));
    sol.Pcpv (tau,1) = value(P_cpv(1));
    sol.Pcwt (tau,1) = value(P_cwt(1));
    sol.Ebat (tau,1) = value(Ebat(1));
    sol.Ehv  (tau,1) = value(Ehv(1));
    
    xtm1 = [value(Ebat(1)); value(Ehv(1)); value(Pgrid(1))];
    
    % (更新 k=1 时的值，用于下一个 tau)
    P_hv_prev = sol.Phv(tau);
    P_ev_prev = sol.Pev(tau);
    
    if mod(tau, 6) == 0
        fprintf('... completed tau = %d/%d\n', tau, N);
    end
end
fprintf('[VPP Dispatch-ED] 滚动求解完成。\n');
%% ============ 4) 成本汇总与图示 ============
% 强制使用 value() 转换为 double
sol.cost_buy   = sum(c_buy(:) .* value(sol.Pimp(:)) * dt);
sol.rev_sell   = sum(c_sell(:) .* value(sol.Pexp(:)) * dt);
sol.rev_ev     = sum(c_ev(:) .* value(sol.Pev (:)) * dt);
sol.cost_curt  = sum((c_cpv*value(sol.Pcpv(:)) + c_cwt*value(sol.Pcwt(:)))*dt);
sol.cost_deg   = sum(c_deg*(value(sol.Pch(:))+value(sol.Pdis(:)))*dt);
if c_peak>0
    sol.M = max(value(sol.Pimp)); 
    sol.cost_peak = c_peak*sol.M;
else
    sol.M = 0;             
    sol.cost_peak = 0;
end
sol.cost = sol.cost_buy - sol.rev_sell - sol.rev_ev + sol.cost_curt + sol.cost_deg + sol.cost_peak;
fprintf('[VPP Dispatch-ED] Total cost = %.3f (buy=%.3f  -sell=%.3f  -ev=%.3f  +curt=%.3f  -deg=%.3f  +peak=%.3f)\n', ...
    sol.cost, sol.cost_buy, sol.rev_sell, sol.rev_ev, sol.cost_curt, sol.cost_deg, sol.cost_peak);
% (如果此函数不是被其他脚本调用来返回值的，才绘制 2D 总结图)
if nargout == 0
    fprintf('[VPP Dispatch-ED] 正在生成 2D 调度结果图...\n');
else
    return; 
end
% ---------- 出图（multi-stage 风格） ----------
ms_set_style();
t  = (1:N)';
clr = struct(...
    'grid',[0.10 0.10 0.10], 'imp',[0.00 0.45 0.74], 'exp',[0.85 0.33 0.10], ...
    'ch',[0.00 0.45 0.74],   'dis',[0.85 0.33 0.10], 'ebat',[0.00 0.50 0.00], ...
    'hv',[0.20 0.60 1.00],   'ev',[0.58 0.40 0.74],  'cpv',[0.93 0.69 0.13], 'cwt',[0.30 0.75 0.93]);
figure('Name', 'VPP Rolling Dispatch Results (ED Mode - No Ft)', ...
       'Position', [150 150 1200 600]);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
title(tl,'VPP Dispatch (ED Style: No Feasible Region Constraint)');
% (1) Grid
nexttile; hold on; box on; grid on;
area(t, -sol.Pexp, 'FaceColor', clr.exp, 'FaceAlpha', 0.20, 'EdgeColor','none');
area(t,  sol.Pimp, 'FaceColor', clr.imp, 'FaceAlpha', 0.20, 'EdgeColor','none');
plot(t, sol.Pgrid,'-','Color', clr.grid,'LineWidth',1.6);
axhline(0,'k:');
lb = 1.05 * min([0; -sol.Pexp(:)]);
ub = 1.05 * max([0;  sol.Pimp(:)]);
if ~(isfinite(lb)&&isfinite(ub)) || (ub-lb) < 1
    span = max(1, max(abs([sol.Pimp(:); sol.Pexp(:)])));
    lb = -1.05*span;  ub =  1.05*span;
end
% (处理 ED 提前终止导致的空数据)
plot_t = 1:N;
last_valid_idx = find(sol.Ebat ~= 0, 1, 'last');
if isempty(last_valid_idx)
    last_valid_idx = 1; 
end
if last_valid_idx < N
    plot_t = 1:last_valid_idx;
    xlim([0 N]); % 保持 x 轴为 24 小时
    title('Grid power / import & export (Stopped at t=' + last_valid_idx + ')');
else
    title('Grid power / import & export');
end
ylim([lb, ub]); ylabel('kW');
legend({'-P_{exp}','P_{imp}','P_{grid}'},'Location','northoutside','Orientation','horizontal','Box','off');

% (2) BESS
nexttile; hold on; box on; grid on;
area(plot_t,  sol.Pch(plot_t),  'FaceColor', clr.ch,  'FaceAlpha',0.22, 'EdgeColor','none');
area(plot_t, -sol.Pdis(plot_t), 'FaceColor', clr.dis, 'FaceAlpha',0.22, 'EdgeColor','none');
plot(plot_t, sol.Pch(plot_t),  '-', 'Color', clr.ch,  'LineWidth',1.2);
plot(plot_t,-sol.Pdis(plot_t), '-', 'Color', clr.dis, 'LineWidth',1.2);
yyaxis right; 
plot(plot_t, sol.Ebat(plot_t), '-', 'Color', clr.ebat, 'LineWidth',1.6);
ax = gca; ax.YColor = clr.ebat; ylabel('E_{bat} (kWh)');
ylim(Ebat_box .* [0.98, 1.02]);
yyaxis left; ylabel('kW'); axhline(0,'k:');
legend({'P_{ch}','-P_{dis}','E_{bat}'},'Location','northoutside','Orientation','horizontal','Box','off');
title('BESS power & energy'); xlim([0 N]);
% (3) HVAC & EV power
nexttile; hold on; box on; grid on;
plot(plot_t, sol.Phv(plot_t),'-','Color',clr.hv,'LineWidth',1.6, 'DisplayName', 'P_{hv}');
plot(plot_t, sol.Pev(plot_t),'-','Color',clr.ev,'LineWidth',1.6, 'DisplayName', 'P_{ev}');
ymax = max([sol.Phv; sol.Pev; Phv_max; Pev_sta; 1]); 
ylim([0, ymax*1.10]);
yline(Phv_max,'--','Color',[.5 .5 .5],'LineWidth',0.8);
yline(Pev_sta,'--','Color',[.5 .5 .5],'LineWidth',0.8, 'Label', 'Pev_{sta}');
legend('Location','northoutside','Orientation','horizontal','Box','off');
ylabel('kW'); title('HVAC & EV power'); xlim([0 N]);
% (4) HVAC energy
nexttile; hold on; box on; grid on;
plot(plot_t, sol.Ehv(plot_t),'-','Color',clr.hv,'LineWidth',1.6);
yline(Eh_box(1),'--','Color',[.5 .5 .5],'LineWidth',0.8, 'Label', 'E_{min}');
yline(Eh_box(2),'--','Color',[.5 .5 .5],'LineWidth',0.8, 'Label', 'E_{max}');
ylim(Eh_box .* [0.95, 1.05]);
ylabel('E_{hv} (kWh)'); title('HVAC energy'); xlim([0 N]);
% (5) Curtailment
nexttile; hold on; box on; grid on;
area(plot_t, sol.Pcpv(plot_t), 'FaceColor', clr.cpv, 'FaceAlpha',0.25, 'EdgeColor','none');
area(plot_t, sol.Pcwt(plot_t), 'FaceColor', clr.cwt, 'FaceAlpha',0.25, 'EdgeColor','none');
plot(plot_t, sol.Pcpv(plot_t), '-', 'Color', clr.cpv, 'LineWidth',1.2);
plot(plot_t, sol.Pcwt(plot_t), '-', 'Color', clr.cwt, 'LineWidth',1.2);
ylabel('kW'); title('Curtailment');
legend({'P^{curt}_{pv}','P^{curt}_{wt}'},'Location','northoutside','Orientation','horizontal','Box','off');
xlim([0 N]);
% (6) Summary
nexttile; axis off;
txt = sprintf(['Cost summary (ED Mode):\nTotal = %.3f\nBuy = %.3f\nSell = %.3f\nEVrev = %.3f\n' ...
               'Curt = %.3f\nDeg = %.3f\nPeak = %.3f'], ...
               sol.cost, sol.cost_buy, sol.rev_sell, sol.rev_ev, sol.cost_curt, sol.cost_deg, sol.cost_peak);
text(0.02,0.95, txt, 'Units','normalized', 'FontSize',11, 'VerticalAlignment','top', 'FontName', 'Consolas');
end % ====== 主函数结束 ======


%% ============ 辅助函数 (Auxiliary Functions) ============

function v = get_opt(s, name, default)
    if isfield(s,name) && ~isempty(s.(name))
        v = s.(name); 
    else
        v = default; 
    end
end

function [Tbl, FtA, FtB] = readFtCSV(csv_file)
    % (*** ED 模式下此函数不会被调用 ***)
    Tbl = readtable(csv_file);
    assert(all(ismember({'t','a_Ebat','a_Ehv','a_Pgrid','b'}, Tbl.Properties.VariableNames)), ...
        'CSV 列名应包含: t, a_Ebat, a_Ehv, a_Pgrid, b');
    Tmax = max(Tbl.t);
    FtA = cell(Tmax+1,1); 
    FtB = cell(Tmax+1,1);
    for tt = 0:Tmax
        idx = find(Tbl.t == tt);
        if ~isempty(idx)
            FtA{tt+1} = [Tbl.a_Ebat(idx), Tbl.a_Ehv(idx), Tbl.a_Pgrid(idx)];
            FtB{tt+1} = Tbl.b(idx);
        else
            FtA{tt+1} = []; 
            FtB{tt+1} = [];
        end
    end
end

function xproj = project_to_F0(x0, A, b, Ebat_box, Eh_box, Pgrid_box)
    % (*** ED 模式下此函数不会被调用 ***)
    x = sdpvar(3,1);
    lb = [Ebat_box(1); Eh_box(1); Pgrid_box(1)];
    ub = [Ebat_box(2); Eh_box(2); Pgrid_box(2)];
    Constraints = [ A * x <= b; lb <= x <= ub ];
    Objective = sum((x - x0(:)).^2);
    opts = sdpsettings('solver','quadprog','verbose',0);
    sol = optimize(Constraints, Objective, opts);
    if sol.problem == 0
        xproj = value(x);
    else
        xproj = x0; 
        warning('F0 投影失败，保留原 x0。YALMIP: %s', sol.info); 
    end
end

function ms_set_style()
    set(groot,'defaultFigureColor','w');
    set(groot,'defaultAxesFontName','Times New Roman');
    set(groot,'defaultAxesFontSize',11);
    set(groot,'defaultAxesLineWidth',0.8);
    set(groot,'defaultLineLineWidth',1.2);
    set(groot,'defaultAxesGridAlpha',0.18);
    set(groot,'defaultAxesXGrid','on');
    set(groot,'defaultAxesYGrid','on');
    set(groot,'defaultAxesBox','on');
end

function axhline(y, style)
    if nargin<2, style='k--'; end
    x = xlim; 
    plot(x,[y y],style,'LineWidth',0.8, 'HandleVisibility','off');
end

function hvac = get_hvac_opts(opt)
    % (注意: run_case1 会覆盖这里的默认值)
    hvac.track_on  = get_opt(opt,'hvac_track_on',false);
    hvac.margin_on = get_opt(opt,'hvac_margin_on',false);
    hvac.tv_on     = get_opt(opt,'hvac_tv_on',true); % (默认开启)
    hvac.delta     = get_opt(opt,'hvac_delta',2);
    hvac.m_dn      = get_opt(opt,'hvac_m_dn',5);
    hvac.m_up      = get_opt(opt,'hvac_m_up',5);
    hvac.lambda_track  = get_opt(opt,'hvac_lambda_track',0.02);
    hvac.lambda_margin = get_opt(opt,'hvac_lambda_margin',0.01);
    hvac.lambda_tv     = get_opt(opt,'hvac_lambda_tv',0.5); 
    
    % (从 S.WDDBG.params 加载 Ehv_ref)
    param_file = get_opt(opt,'param_file', 'wdro_debug_24h.mat');
    if exist(param_file,'file')==2
        S_hvac = load(param_file, 'WDDBG');
        if isfield(S_hvac, 'WDDBG') && isfield(S_hvac.WDDBG, 'params') && isfield(S_hvac.WDDBG.params, 'Ehv_min')
            P_hvac = S_hvac.WDDBG.params;
            Ehv_ref_default = (P_hvac.Ehv_min + P_hvac.Ehv_max) / 2;
        else
            Eh_box_tmp = get_opt(opt,'Eh_box',[5 100]);
            Ehv_ref_default = ((Eh_box_tmp(1)+Eh_box_tmp(2))/2)*ones(1,24);
        end
    else
        Eh_box_tmp = get_opt(opt,'Eh_box',[5 100]);
        Ehv_ref_default = ((Eh_box_tmp(1)+Eh_box_tmp(2))/2)*ones(1,24);
    end
    
    Ehv_ref = get_opt(opt,'Ehv_ref', Ehv_ref_default );
    if size(Ehv_ref, 2) == 1
        Ehv_ref = repmat(Ehv_ref, 1, 24); % 假设 N=24
    end
    hvac.Ehv_ref = Ehv_ref;
end

function ev = get_ev_opts(opt)
    % (注意: run_case1 会覆盖这里的默认值)
    ev.tv_on     = get_opt(opt,'ev_tv_on',true); % (默认开启)
    ev.lambda_tv = get_opt(opt,'ev_lambda_tv',0.5); 
end