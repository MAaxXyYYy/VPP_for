function [sol, x0_projected] = vpp_dispatch_roll(opt)
% VPP Two-Stage Dispatch Framework (Standard Output Restored)
% [恢复] 恢复了详细的命令行输出 (t=... Grid:...)
% [保持] 支持从 opt 传入 price_real_penalty，防止结果劣化

%% ============ 0) 加载参数与设定默认值 ============
if nargin<1, opt = struct(); end

% --- A. 市场参数 ---
p_valley = 0.35; p_flat = 0.65; p_peak = 1.05; p_spike = 1.30;
c_buy_def = [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
             p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)];
c_buy  = get_opt(opt,'c_buy', c_buy_def);
c_sell = get_opt(opt,'c_sell', 0.30 * ones(size(c_buy))); 

c_cpv  = get_opt(opt,'c_cpv', 10.0); 
c_cwt  = get_opt(opt,'c_cwt', 10.0);
c_deg  = get_opt(opt,'c_deg', 0.17); 

lambda_qp = 0.001; 

% [关键保留] 允许外部传入罚金价格 (默认 5.0)
price_real_penalty = get_opt(opt, 'price_real_penalty', 5.00); 

c_peak = get_opt(opt,'c_peak', 0.00); 
c_ev   = get_opt(opt,'c_ev', 0.60);
c_terminal = get_opt(opt, 'c_terminal', p_peak); 

Hwin = get_opt(opt,'Hwin', 12); 
solver_name = get_opt(opt,'solver','cplex'); 

% --- B. 加载 WDRO 数据 ---
csv_file   = get_opt(opt,'csv','WDRO_FOR.csv');
param_file = get_opt(opt,'param_file', 'WDRO_FOR.mat');
if exist(param_file,'file')~=2
    error('未找到参数文件：%s', param_file);
end
S = load(param_file); 
P = S.WDDBG.params; 
W = S.WDDBG.w_seq;

dt = P.dt; eta_c = P.eta_c; eta_d = P.eta_d; rho = P.rho_hv; eta_hv = P.eta_hv;
Ebat_box = P.Ebat_box; Eh_box = P.Eh_box;
Pimp_max = P.Pgrid_box(2); Pexp_max = -P.Pgrid_box(1);
Pch_max = P.Pch_max; Pdis_max = P.Pdis_max; Phv_max = P.Phv_max; Pev_sta = P.Pev_sta;
Rgrid = P.Rgrid; alpha_pv = P.alpha_pv; alpha_wt = P.alpha_wt;

W_forecast = W; 
W_actual = get_opt(opt, 'W_actual', W_forecast);
N = size(W_forecast, 2);

if numel(c_buy) ~= N, c_buy = repmat(c_buy(1), 1, N); end
if numel(c_sell) ~= N, c_sell = repmat(c_sell(1), 1, N); end
if numel(c_ev) ~= N, c_ev = repmat(c_ev(1), 1, N); end

x0 = get_opt(opt,'x0', [5000; 25000; 0]);
hvac = get_hvac_opts(opt, Eh_box); 
ev   = get_ev_opts(opt);

%% ============ 1) 读取鲁棒域约束 (Ft) ============
[~, FtA, FtB] = readFtCSV(csv_file);
xtm1 = x0; x0_projected = xtm1; 

% [状态变量]
P_hv_prev = 0; P_ev_prev = 0; 
P_ch_prev = 0; P_dis_prev = 0;

%% ============ 2) [Stage 1] 日前计划优化 ============
fprintf('\n>>> [Stage 1] 执行日前鲁棒规划 (Generating Day-Ahead Plan)...\n');
t_plan = tic;
[P_ref, Cost_DA_Est] = run_day_ahead_opt(N, dt, W_forecast, P, FtA, FtB, c_buy, c_sell, x0, hvac, ev, solver_name, c_terminal, c_ev, c_cpv, c_deg);
fprintf('    日前计划生成完毕。耗时: %.2f s | 预期运营净成本: %.2f 元\n', toc(t_plan), Cost_DA_Est);

%% ============ 3) [Stage 2] 实时滚动调度 ============
fprintf('\n>>> [Stage 2] 执行实时偏差结算调度 (Real-Time Tracking)...\n');

sol.Pgrid= zeros(N,1); sol.Pimp = zeros(N,1); sol.Pexp = zeros(N,1);
sol.Pch  = zeros(N,1); sol.Pdis = zeros(N,1); sol.Phv  = zeros(N,1); sol.Pev  = zeros(N,1);
sol.Pcpv = zeros(N,1); sol.Pcwt = zeros(N,1);
sol.Ebat = zeros(N,1); sol.Ehv  = zeros(N,1);
sol.cost = 0; sol.solver_time = zeros(N,1);

total_timer = tic;

ramp_coef = 0.50; 
ramp_ch   = ramp_coef * Pch_max;
ramp_dis  = ramp_coef * Pdis_max;

for tau = 1:N
    Hh = Hwin; 
    idx_seq = mod((tau : tau+Hh-1) - 1, N) + 1;
    
    P_ch = sdpvar(Hh,1); P_dis = sdpvar(Hh,1);
    P_hv = sdpvar(Hh,1); P_ev  = sdpvar(Hh,1);
    P_cpv= sdpvar(Hh,1); P_cwt = sdpvar(Hh,1);
    u    = binvar(Hh,1); 
    Ebat = sdpvar(Hh,1); Ehv   = sdpvar(Hh,1);
    Pgrid= sdpvar(Hh,1); Pimp  = sdpvar(Hh,1); Pexp = sdpvar(Hh,1);
    M    = sdpvar(1);
    
    if hvac.track_on,  zeta_track = sdpvar(Hh,1); else, zeta_track = []; end
    if hvac.tv_on,     zeta_tv    = sdpvar(Hh,1); else, zeta_tv = []; end
    if ev.tv_on,       zeta_ev    = sdpvar(Hh,1); else, zeta_ev = []; end 

    Con = []; Cost = 0;

    for k = 1:Hh
        t_idx = idx_seq(k); 
        if k==1, dat = W_actual(:, t_idx); else, dat = W_forecast(:, t_idx); end
        
        pv_d = dat(1); wt_d = dat(2); ld_d = dat(3); 
        cev_d= dat(4); h_d  = dat(5); lev_d= dat(6);
        
        if k==1
            Con = [Con; Ebat(k) == xtm1(1) + (eta_c*P_ch(k) - P_dis(k)/eta_d)*dt];
            Con = [Con; Ehv(k)  == rho*xtm1(2) + (eta_hv*P_hv(k))*dt + h_d];
            Con = [Con; -Rgrid <= Pgrid(k) - xtm1(3) <= Rgrid];
            Con = [Con; -ramp_ch  <= P_ch(k)  - P_ch_prev  <= ramp_ch];
            Con = [Con; -ramp_dis <= P_dis(k) - P_dis_prev <= ramp_dis];
        else
            Con = [Con; Ebat(k) == Ebat(k-1) + (eta_c*P_ch(k) - P_dis(k)/eta_d)*dt];
            Con = [Con; Ehv(k)  == rho*Ehv(k-1) + (eta_hv*P_hv(k))*dt + h_d];
            Con = [Con; -Rgrid <= Pgrid(k) - Pgrid(k-1) <= Rgrid];
            Con = [Con; -ramp_ch  <= P_ch(k)  - P_ch(k-1)  <= ramp_ch];
            Con = [Con; -ramp_dis <= P_dis(k) - P_dis(k-1) <= ramp_dis];
        end
        
        Con = [Con; Pgrid(k) == ld_d + P_hv(k) + P_ch(k) - P_dis(k) + P_ev(k) - (pv_d - P_cpv(k)) - (wt_d - P_cwt(k))];
        Con = [Con; Ebat_box(1) <= Ebat(k) <= Ebat_box(2)];
        Con = [Con; Eh_box(1)   <= Ehv(k)  <= Eh_box(2)];
        Con = [Con; 0<=P_ch(k)<=Pch_max; 0<=P_dis(k)<=Pdis_max];
        Con = [Con; 0<=P_hv(k)<=Phv_max];
        Con = [Con; lev_d <= P_ev(k) <= min(cev_d, Pev_sta)];
        Con = [Con; 0<=P_cpv(k)<=alpha_pv*pv_d; 0<=P_cwt(k)<=alpha_wt*wt_d];
        Con = [Con; P_ch(k)<=u(k)*Pch_max; P_dis(k)<=(1-u(k))*Pdis_max];
        Con = [Con; Pgrid(k) == Pimp(k) - Pexp(k)];
        Con = [Con; 0<=Pimp(k)<=Pimp_max; 0<=Pexp(k)<=Pexp_max];
        Con = [Con; Pimp(k) <= M];

        A = FtA{t_idx+1}; b = FtB{t_idx+1};
        if ~isempty(A), Con = [Con; A * [Ebat(k); Ehv(k); Pgrid(k)] <= b ]; end
        
        Cost = Cost + (c_buy(t_idx)*Pimp(k) - c_sell(t_idx)*Pexp(k) ...
                       + c_cpv*P_cpv(k) + c_cwt*P_cwt(k) ...
                       + c_deg*(P_ch(k)+P_dis(k)) ...
                       - c_ev(t_idx)*P_ev(k)) * dt;
        
        deviation = Pgrid(k) - P_ref(t_idx);
        Cost = Cost + lambda_qp * (deviation)^2 * dt; 
        
        if hvac.track_on
            Con = [Con; zeta_track(k) >= Ehv(k)-hvac.Ehv_ref(t_idx)-hvac.delta; zeta_track(k)>=0]; 
            Cost = Cost + hvac.lambda_track * zeta_track(k);
        end
        if hvac.tv_on
             prev_hv = (k==1)*P_hv_prev + (k>1)*P_hv(max(1,k-1));
             Con = [Con; zeta_tv(k)>=P_hv(k)-prev_hv; zeta_tv(k)>=prev_hv-P_hv(k)];
             Cost = Cost + hvac.lambda_tv * zeta_tv(k);
        end
        if ev.tv_on
             prev_ev = (k==1)*P_ev_prev + (k>1)*P_ev(max(1,k-1));
             Con = [Con; zeta_ev(k)>=P_ev(k)-prev_ev; zeta_ev(k)>=prev_ev-P_ev(k)];
             Cost = Cost + ev.lambda_tv * zeta_ev(k);
        end
    end
    
    Cost = Cost - c_terminal * Ebat(Hh);
    Cost = Cost + c_peak * M;
    
    ops = sdpsettings('solver',solver_name,'verbose',0);
    step_timer = tic;
    soln = optimize(Con, Cost, ops);
    solve_time = toc(step_timer);
    sol.solver_time(tau) = solve_time;
    
    if soln.problem ~= 0, warning('Infeasible at t=%d', tau); end
    
    sol.Pgrid(tau) = value(Pgrid(1)); sol.Ebat(tau)  = value(Ebat(1)); sol.Ehv(tau)   = value(Ehv(1));
    sol.Pimp(tau)  = value(Pimp(1));  sol.Pexp(tau) = value(Pexp(1));
    sol.Pch(tau)   = value(P_ch(1));  sol.Pdis(tau) = value(P_dis(1));
    sol.Phv(tau)   = value(P_hv(1));  sol.Pev(tau)  = value(P_ev(1));
    sol.Pcpv(tau)  = value(P_cpv(1)); sol.Pcwt(tau)= value(P_cwt(1));

    xtm1 = [value(Ebat(1)); value(Ehv(1)); value(Pgrid(1))];
    P_hv_prev = value(P_hv(1)); P_ev_prev = value(P_ev(1));
    P_ch_prev = value(P_ch(1)); P_dis_prev= value(P_dis(1));
    
    % [恢复] 实时打印日志
    dev_val = sol.Pgrid(tau) - P_ref(tau);
    fprintf('t=%-2d | Grid:%+6.0f | Plan:%+6.0f | Dev:%+5.0f | Time:%.2fs\n', ...
            tau, sol.Pgrid(tau), P_ref(tau), dev_val, solve_time);
end

total_time = toc(total_timer);
avg_time = mean(sol.solver_time);
fprintf('求解完成。总计耗时: %.2f s, 平均单步: %.2f s\n', total_time, avg_time);

sol.cost_curt = sum((c_cpv*sol.Pcpv + c_cwt*sol.Pcwt)*dt);
sol.cost_buy  = sum(c_buy(:) .* sol.Pimp(:) * dt);
sol.rev_sell  = sum(c_sell(:) .* sol.Pexp(:) * dt);
sol.rev_ev    = sum(c_ev(:) .* sol.Pev (:) * dt);
sol.cost_deg  = sum(c_deg*(sol.Pch(:)+sol.Pdis(:))*dt);
sol.M = (c_peak>0)*max(sol.Pimp); 
sol.cost_peak = c_peak*sol.M;

% 使用传入的罚金价格计算
sol.cost_penalty = price_real_penalty * sum(abs(sol.Pgrid - P_ref)) * dt;
sol.cost = sol.cost_buy - sol.rev_sell - sol.rev_ev + sol.cost_curt + sol.cost_deg + sol.cost_peak + sol.cost_penalty;
sol.Pref = P_ref; 

% [恢复] 标准绘图模块 (如果 noplot=false 则绘制)
if ~get_opt(opt, 'noplot', false)
    ms_set_style();
    t  = (1:N)';
    clr = struct('grid',[0.1 0.1 0.1], 'imp',[0 0.45 0.74], 'exp',[0.85 0.33 0.1], ...
                 'ch',[0 0.45 0.74], 'dis',[0.85 0.33 0.1], 'ebat',[0 0.5 0], ...
                 'hv',[0.2 0.6 1], 'ev',[0.58 0.4 0.74], 'cpv',[0.93 0.69 0.13], 'cwt',[0.3 0.75 0.93], ...
                 'plan', [0.4 0.4 0.4]); 

    figure('Name', '10MW VPP 调度结果 (Two-Stage)', 'Position', [100 100 1200 600]);
    tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
    title(tl,'10MW VPP 偏差结算机制调度结果 (Day-Ahead vs Real-Time)');

    % (1) 联络线功率
    nexttile; hold on; box on; grid on;
    area(t, -sol.Pexp, 'FaceColor', clr.exp, 'FaceAlpha', 0.25, 'EdgeColor','none');
    area(t,  sol.Pimp, 'FaceColor', clr.imp, 'FaceAlpha', 0.25, 'EdgeColor','none');
    plot(t, sol.Pgrid,'-','Color', clr.grid,'LineWidth',1.6);
    plot(t, sol.Pref, '--', 'Color', clr.plan, 'LineWidth', 1.5); 
    yline(0,'k:'); ylabel('功率 (kW)'); title('电网交互功率 (PCC)');

    % (2) 储能
    nexttile; hold on; box on; grid on;
    b = bar(t, [sol.Pch, -sol.Pdis], 'stacked', 'BarWidth', 0.8);
    b(1).FaceColor=clr.ch; b(1).EdgeColor='none'; b(2).FaceColor=clr.dis; b(2).EdgeColor='none';
    yyaxis right; 
    plot(t, sol.Ebat, '.-', 'Color', clr.ebat, 'LineWidth',1.6);
    ylabel('能量 (kWh)'); ylim(Ebat_box.*[0.98 1.02]);
    yyaxis left; ylabel('功率 (kW)'); title('储能系统 (BESS)');

    % (3) 柔性负荷
    nexttile; hold on; box on; grid on;
    plot(t, sol.Phv,'-','Color',clr.hv,'LineWidth',1.6);
    plot(t, sol.Pev,'-','Color',clr.ev,'LineWidth',1.6);
    ylabel('功率 (kW)'); title('柔性负荷响应');

    % (4) 热储能
    nexttile; hold on; box on; grid on;
    plot(t, sol.Ehv,'-','Color',clr.hv,'LineWidth',1.6);
    yline(Eh_box(1),'--','Color',[.5 .5 .5]); yline(Eh_box(2),'--','Color',[.5 .5 .5]);
    ylabel('热量 (kWh)'); title('空调热储能状态');

    % (5) 弃电
    nexttile; hold on; box on; grid on;
    area(t, sol.Pcpv, 'FaceColor', clr.cpv, 'FaceAlpha',0.3, 'EdgeColor','none');
    area(t, sol.Pcwt, 'FaceColor', clr.cwt, 'FaceAlpha',0.3, 'EdgeColor','none');
    ylabel('功率 (kW)'); title('新能源弃电');

    % (6) 成本
    nexttile; axis off;
    dev_energy = sum(abs(sol.Pgrid - sol.Pref)) * dt; 
    txt = sprintf(['成本统计 (Total Cost):\n' ...
                   '总成本: %.2f 元\n' ...
                   '  - 购电成本: %.2f 元\n' ...
                   '  - 售电收益: %.2f 元\n\n' ...
                   '计划跟踪 (Tracking):\n' ...
                   '  - 总偏差电量: %.2f kWh\n' ...
                   '  - 偏差惩罚额: %.2f 元\n' ...
                   '  (结算价: %.2f 元/kWh)'], ...
                   sol.cost, sol.cost_buy, sol.rev_sell, ...
                   dev_energy, sol.cost_penalty, price_real_penalty);
    text(0.1,0.5, txt, 'Units','normalized', 'FontSize',11, 'FontName','Microsoft YaHei'); 
end
end

%% 辅助函数
function v = get_opt(s, n, d), if isfield(s,n) && ~isempty(s.(n)), v=s.(n); else, v=d; end, end
function [Tbl, FtA, FtB] = readFtCSV(csv_file)
    Tbl = readtable(csv_file);
    Tmax = max(Tbl.t); FtA=cell(Tmax+1,1); FtB=cell(Tmax+1,1);
    for tt=0:Tmax
        idx = find(Tbl.t==tt);
        if ~isempty(idx), FtA{tt+1}=[Tbl.a_Ebat(idx), Tbl.a_Ehv(idx), Tbl.a_Pgrid(idx)]; FtB{tt+1}=Tbl.b(idx); end
    end
end
function hvac = get_hvac_opts(opt, Eh_box_real)
    hvac.track_on = get_opt(opt,'hvac_track_on',false);
    hvac.tv_on    = get_opt(opt,'hvac_tv_on',true);
    hvac.margin_on= get_opt(opt,'hvac_margin_on',false);
    hvac.lambda_track = 0.02; hvac.lambda_tv = 0.1; hvac.delta = 2;
    mid = mean(Eh_box_real); def_ref = mid * ones(1,24); 
    hvac.Ehv_ref = get_opt(opt,'Ehv_ref', def_ref);
    if length(hvac.Ehv_ref)==1, hvac.Ehv_ref=repmat(hvac.Ehv_ref,1,24); end
end
function ev = get_ev_opts(opt)
    ev.tv_on = get_opt(opt,'ev_tv_on',true);
    ev.lambda_tv = 0.01; 
end
function ms_set_style()
    set(groot,'defaultFigureColor','w'); set(groot,'defaultAxesFontSize',11);
    set(groot,'defaultAxesBox','on'); set(groot,'defaultAxesGridAlpha',0.2);
end
function [P_ref, Cost_Display] = run_day_ahead_opt(N, dt, W_forecast, P, FtA, FtB, c_buy, c_sell, x0, hvac, ev, solver_name, c_terminal, c_ev, c_cpv, c_deg)
    P_ch = sdpvar(N,1); P_dis = sdpvar(N,1); P_hv = sdpvar(N,1); P_ev = sdpvar(N,1);
    P_cpv = sdpvar(N,1); P_cwt = sdpvar(N,1); u = binvar(N,1);
    Ebat = sdpvar(N,1); Ehv = sdpvar(N,1);
    Pgrid = sdpvar(N,1); Pimp = sdpvar(N,1); Pexp = sdpvar(N,1);
    M = sdpvar(1);
    Con = []; Cost_Real = 0;
    eta_c=P.eta_c; eta_d=P.eta_d; rho=P.rho_hv; eta_hv=P.eta_hv;
    Ebat_box=P.Ebat_box; Eh_box=P.Eh_box; Pimp_max=P.Pgrid_box(2); Pexp_max=-P.Pgrid_box(1);
    Pch_max=P.Pch_max; Pdis_max=P.Pdis_max; Phv_max=P.Phv_max; Pev_sta=P.Pev_sta;
    Rgrid=P.Rgrid; alpha_pv=P.alpha_pv; alpha_wt=P.alpha_wt;
    for k=1:N
        dat = W_forecast(:,k);
        pv_d = dat(1); wt_d = dat(2); ld_d = dat(3); 
        cev_d= dat(4); h_d  = dat(5); lev_d= dat(6);
        if k==1
            Con = [Con; Ebat(k) == x0(1) + (eta_c*P_ch(k) - P_dis(k)/eta_d)*dt];
            Con = [Con; Ehv(k)  == rho*x0(2) + (eta_hv*P_hv(k))*dt + h_d];
            Con = [Con; -Rgrid <= Pgrid(k) - x0(3) <= Rgrid];
        else
            Con = [Con; Ebat(k) == Ebat(k-1) + (eta_c*P_ch(k) - P_dis(k)/eta_d)*dt];
            Con = [Con; Ehv(k)  == rho*Ehv(k-1) + (eta_hv*P_hv(k))*dt + h_d];
            Con = [Con; -Rgrid <= Pgrid(k) - Pgrid(k-1) <= Rgrid];
        end
        Con = [Con; Pgrid(k) == ld_d + P_hv(k) + P_ch(k) - P_dis(k) + P_ev(k) - (pv_d - P_cpv(k)) - (wt_d - P_cwt(k))];
        Con = [Con; Ebat_box(1) <= Ebat(k) <= Ebat_box(2)];
        Con = [Con; Eh_box(1)   <= Ehv(k)  <= Eh_box(2)];
        Con = [Con; 0<=P_ch(k)<=Pch_max; 0<=P_dis(k)<=Pdis_max];
        Con = [Con; 0<=P_hv(k)<=Phv_max];
        Con = [Con; lev_d <= P_ev(k) <= min(cev_d, Pev_sta)];
        Con = [Con; 0<=P_cpv(k)<=alpha_pv*pv_d; 0<=P_cwt(k)<=alpha_wt*wt_d];
        Con = [Con; P_ch(k)<=u(k)*Pch_max; P_dis(k)<=(1-u(k))*Pdis_max];
        Con = [Con; Pgrid(k) == Pimp(k) - Pexp(k)];
        Con = [Con; 0<=Pimp(k)<=Pimp_max; 0<=Pexp(k)<=Pexp_max];
        Con = [Con; Pimp(k) <= M];
        A = FtA{k+1}; b = FtB{k+1};
        if ~isempty(A), Con = [Con; A * [Ebat(k); Ehv(k); Pgrid(k)] <= b ]; end
        step_cost = (c_buy(k)*Pimp(k) - c_sell(k)*Pexp(k) + c_deg*(P_ch(k)+P_dis(k)) - c_ev(k)*P_ev(k) + c_cpv*P_cpv(k) + c_cpv*P_cwt(k)) * dt; 
        Cost_Real = Cost_Real + step_cost;
    end
    Cost_Obj = Cost_Real - c_terminal * Ebat(N); 
    ops = sdpsettings('solver',solver_name,'verbose',0);
    soln = optimize(Con, Cost_Obj, ops);
    if soln.problem == 0, P_ref = value(Pgrid); Cost_Display = value(Cost_Real); else, error('Infeasible!'); end
end