function [sol, x0_projected] = vpp_dispatch_final_complete(opt)
% VPP Dispatch Final Complete Version
%
% 1. [时间统计] 修正为统计真实的墙钟时间 (Wall-clock Time)。
% 2. [物理修复] 包含冷启动初值计算、严格爬坡约束。
% 3. [视觉对齐] 2x3 布局，文本框仅显示总耗时。

%% ============ 0) 参数配置 ============
if nargin<1, opt = struct(); end
rng(1); 
SCALE = 0.33; 

% --- 全局计时器启动 ---
% 这是统计“您实际等待时间”的最准确方式
total_timer = tic; 

fprintf('======================================================\n');
fprintf('启动 VPP 完整版调度 (Time Fixed, Scale=%.2f)...\n', SCALE);

% --- 市场参数 ---
p_valley = 0.35; p_flat = 0.65; p_peak = 1.05; p_spike = 1.30;
c_buy = [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
         p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)];
c_sell = 0.30 * ones(size(c_buy)); 
c_cpv  = 0.02; c_cwt = 0.02; c_deg = 0.02; 
c_ev   = 0.60; c_peak = 0.0; % 无需量费

% 终端价值策略 (均价，关注日内平衡)
c_terminal = mean(c_buy); 

% --- 求解器与物理参数 ---
RO.pct_pv = 0.25; RO.abs_ld = 1500 * SCALE; 
Hwin = 12; solver_name = 'cplex'; 
N = 24; dt = 1.0; hr = 0:(N-1);
Pimp_max = 16000 * SCALE; Pexp_max = 14000 * SCALE; 
Rgrid    = 3000 * SCALE;  
eta_c=0.95; eta_d=0.95; Ebat_box = [500 20000] * SCALE; 
Pch_max  = 5000 * SCALE; Pdis_max = 5000 * SCALE;          
rho_hv=0.94; eta_hv=3.50; Phv_max = 5000 * SCALE; 
T_ref=30; C_th = 6000 * SCALE; 

% --- 场景数据 ---
is_day=(hr>=8 & hr<=18); is_even=(hr>=19 & hr<=22); is_night=~is_day & ~is_even; 
Tmin=zeros(1,N); Tmax=zeros(1,N);
Tmin(is_day)=24.0; Tmax(is_day)=26.0; Tmin(is_even)=24.0; Tmax(is_even)=28.0; Tmin(is_night)=25.0; Tmax(is_night)=29.0;  
Ehv_min_seq = movmean(C_th*(T_ref-Tmax), 3); Ehv_max_seq = movmean(C_th*(T_ref-Tmin), 3);
H_seq = (-350*exp(-0.5*((hr-15)/3.0).^2) + 50*exp(-0.5*((hr-6)/2.5).^2) - 40*exp(-0.5*((hr-19)/1.5).^2)) * SCALE; 
Cev_box=[0 4500]*SCALE; Pev_sta=4000*SCALE; Cev_floor=1500*SCALE; Cev_amp=2500*SCALE;              
shape=zeros(size(hr)); mask=(hr>=7 & hr<=22); shape(mask)=sin((pi/(22-7))*(hr(mask)-7));
boost=ones(size(hr)); boost(hr>=11 & hr<=16)=1.15;                  
Cev_cap=(Cev_floor+Cev_amp.*shape).*boost; Cev_cap=min(max(Cev_cap,Cev_box(1)),Cev_box(2));
beta_ev=0.08*ones(1,N); beta_ev(is_day)=0.42; beta_ev(is_even)=0.12; Lev_seq=beta_ev.*Cev_cap; 
alpha_pv=0.35; alpha_wt=0.35;
pv_peak=16500 * SCALE; Pv_seq=pv_peak*exp(-0.5*((hr-12.3)/3.1).^2); Pv_seq(hr<6|hr>19)=0;
Wt_seq=(5000+1500*sin(2*pi*(hr-3)/24)+1500*exp(-0.5*((hr-21)/1.3).^2)) * SCALE; Wt_seq=max(Wt_seq, 2000*SCALE); 
ld_base=7500 * SCALE;
Ld_seq=ld_base + (3000*exp(-0.5*((hr-8)/2.1).^2)+4000*exp(-0.5*((hr-19.2)/2.3).^2)-500*exp(-0.5*((hr-13)/2.0).^2)) * SCALE;
W_forecast = [Pv_seq; Wt_seq; Ld_seq; Cev_cap; H_seq; Lev_seq];
W_actual   = W_forecast; 

% --- 状态初始化 (冷启动修复) ---
p_flex_guess = 1000 * SCALE; 

net_load_t1 = Ld_seq(1) - Wt_seq(1) + p_flex_guess; % 加上柔性负荷估算
if net_load_t1 < 0, net_load_t1 = 0; end

x0 = [5000*SCALE; 25000*SCALE; net_load_t1]; 
xtm1 = x0;
P_hv_prev = 0; P_ev_prev = 0; 

% IEEE 33 节点数据
Sbase = 10000; Zbase = 12.66^2 / 10; 
branch_data = [
    1 2 0.0922 0.0470; 2 3 0.4930 0.2511; 3 4 0.3660 0.1864; 4 5 0.3811 0.1941;
    5 6 0.8190 0.7070; 6 7 0.1872 0.6188; 7 8 0.7114 0.2351; 8 9 1.0300 0.7400;
    9 10 1.0440 0.7400; 10 11 0.1966 0.0650; 11 12 0.3744 0.1238; 12 13 1.4680 1.1550;
    13 14 0.5416 0.7129; 14 15 0.5910 0.5260; 15 16 0.7463 0.5450; 16 17 1.2890 1.7210;
    17 18 0.7320 0.5740; 2 19 0.1640 0.1565; 19 20 1.5042 1.3554; 20 21 0.4095 0.4784;
    21 22 0.7089 0.9373; 3 23 0.4512 0.3083; 23 24 0.8980 0.7091; 24 25 0.8960 0.7011;
    6 26 0.2030 0.1034; 26 27 0.2842 0.1447; 27 28 1.0590 0.9337; 28 29 0.8042 0.7006;
    29 30 0.5075 0.2585; 30 31 0.9744 0.9630; 31 32 0.3105 0.3619; 32 33 0.3410 0.5302
];
branches = branch_data; branches(:,3:4) = branches(:,3:4) / Zbase; 
NB = 33; NL = 32;
bus_data = [1 0 0; 2 100 60; 3 90 40; 4 120 80; 5 60 30; 6 60 20; 7 200 100; 8 200 100; 9 60 20; 10 60 20; 11 45 30; 12 60 35; 13 60 35; 14 120 80; 15 60 10; 16 60 20; 17 60 20; 18 90 40; 19 90 40; 20 90 40; 21 90 40; 22 90 40; 23 90 50; 24 420 200; 25 420 200; 26 60 25; 27 60 25; 28 60 20; 29 120 70; 30 200 600; 31 150 70; 32 210 100; 33 60 40];
P_base_ratio = bus_data(:,2) / sum(bus_data(:,2)); Q_base_ratio = bus_data(:,3) / sum(bus_data(:,3));
idx_pv=[18, 22, 25, 33]; idx_ess=[30]; idx_ev=[10, 20]; idx_hvac=[5, 15, 25];

%% ============ 1) 结果容器 ============
sol.Pgrid= zeros(N,1); sol.Pimp = zeros(N,1); sol.Pexp = zeros(N,1);
sol.Pch  = zeros(N,1); sol.Pdis = zeros(N,1); sol.Ebat = zeros(N,1);
sol.Phv  = zeros(N,1); sol.Ehv  = zeros(N,1); sol.Pev  = zeros(N,1);
sol.Pcpv = zeros(N,1); sol.Pcwt = zeros(N,1); 
sol.cost = 0; 

% 扩展向量
if numel(c_buy) ~= N, c_buy = repmat(c_buy(1), 1, N); end
if numel(c_sell) ~= N, c_sell = repmat(c_sell(1), 1, N); end
if numel(c_ev) ~= N, c_ev = repmat(c_ev(1), 1, N); end
hvac = get_hvac_opts(opt, [min(Ehv_min_seq), max(Ehv_max_seq)]); 
ev   = get_ev_opts(opt);

%% ============ 2) 滚动求解 ============
for tau = 1:N
    t_end = min(N, tau+Hwin-1);
    Hh = t_end - tau + 1;
    
    % --- 变量定义 ---
    P_ch = sdpvar(Hh,1); P_dis = sdpvar(Hh,1); Q_ess= sdpvar(Hh,1); 
    P_hv = sdpvar(Hh,1); P_ev  = sdpvar(Hh,1);
    P_cpv= sdpvar(Hh,1); P_cwt = sdpvar(Hh,1); Q_pv = sdpvar(Hh,1);
    Ebat = sdpvar(Hh,1); Ehv = sdpvar(Hh,1);
    u = binvar(Hh,1); 
    
    % 网络变量
    U_sq_1 = sdpvar(Hh, NB); U_sq_2 = sdpvar(Hh, NB);
    P_br_1 = sdpvar(Hh, NL); P_br_2 = sdpvar(Hh, NL);
    Q_br_1 = sdpvar(Hh, NL); Q_br_2 = sdpvar(Hh, NL);
    slack_1_low = sdpvar(Hh, NB); slack_1_high = sdpvar(Hh, NB);
    slack_2_low = sdpvar(Hh, NB); slack_2_high = sdpvar(Hh, NB);
    
    % 显式定义 Grid 变量
    Pimp = sdpvar(Hh,1); Pexp = sdpvar(Hh,1); Pgrid = sdpvar(Hh,1);
    
    if hvac.track_on,  zeta_track = sdpvar(Hh,1); else, zeta_track = []; end
    if hvac.tv_on,     zeta_tv    = sdpvar(Hh,1); else, zeta_tv = []; end
    if ev.tv_on,       zeta_ev    = sdpvar(Hh,1); else, zeta_ev = []; end 
    
    Con = []; Cost = 0;
    
    for k=1:Hh
        t = tau + (k-1);
        if k==1, dat=W_actual(:,t); else, dat=W_forecast(:,t); end
        pv_nom=dat(1); wt_nom=dat(2); ld_nom=dat(3); 
        cev_val=dat(4); h_val=dat(5); lev_val=dat(6);
        
        % --- 设备约束 ---
        if k==1
            Con = [Con; Ebat(k) == xtm1(1) + (eta_c*P_ch(k) - P_dis(k)/eta_d)*dt];
            Con = [Con; Ehv(k)  == rho_hv*xtm1(2) + (eta_hv*P_hv(k))*dt + h_val];
            Con = [Con; -Rgrid <= Pgrid(k) - xtm1(3) <= Rgrid]; % t=1 爬坡
        else
            Con = [Con; Ebat(k) == Ebat(k-1) + (eta_c*P_ch(k) - P_dis(k)/eta_d)*dt];
            Con = [Con; Ehv(k)  == rho_hv*Ehv(k-1) + (eta_hv*P_hv(k))*dt + h_val];
            Con = [Con; -Rgrid <= Pgrid(k) - Pgrid(k-1) <= Rgrid]; % t>1 爬坡
        end
        
        Con = [Con; Ebat_box(1) <= Ebat(k) <= Ebat_box(2)];
        Con = [Con; Ehv_min_seq(t) <= Ehv(k) <= Ehv_max_seq(t)];
        Con = [Con; 0<=P_ch(k)<=u(k)*Pch_max; 0<=P_dis(k)<=(1-u(k))*Pdis_max];
        Con = [Con; 0<=P_hv(k)<=Phv_max];
        Con = [Con; lev_val <= P_ev(k) <= min(cev_val, Pev_sta)];
        
        pv_min_robust = max(0, pv_nom * (1 - RO.pct_pv));
        Con = [Con; 0<=P_cpv(k)<=alpha_pv*pv_min_robust; 0<=P_cwt(k)<=alpha_wt*wt_nom];
        
        p_pv_ac_nom = pv_nom - P_cpv(k);
        Con = [Con; -0.5*p_pv_ac_nom <= Q_pv(k) <= 0.5*p_pv_ac_nom];
        Con = [Con; -0.5*Pdis_max <= Q_ess(k) <= 0.5*Pdis_max];
        
        if hvac.track_on, Con = [Con; zeta_track(k) >= Ehv(k)-hvac.Ehv_ref(t)-hvac.delta; zeta_track(k)>=0]; end
        if hvac.tv_on,    Con = [Con; zeta_tv(k)>=P_hv(k)-(k==1)*P_hv_prev-(k>1)*P_hv(max(1,k-1))]; end
        if ev.tv_on,      Con = [Con; zeta_ev(k)>=P_ev(k)-(k==1)*P_ev_prev-(k>1)*P_ev(max(1,k-1))]; end
        
        % --- 网络约束 (IEEE 33) ---
        pv_val_1 = max(0, pv_nom * (1 - RO.pct_pv)); ld_val_1 = ld_nom + RO.abs_ld;
        Con = add_network_constraints(Con, k, NB, NL, branches, Sbase, ...
            U_sq_1, P_br_1, Q_br_1, slack_1_low, slack_1_high, pv_val_1, ld_val_1, ...
            P_ch, P_dis, Q_ess, P_hv, P_ev, P_cpv, Q_pv, idx_pv, idx_ess, idx_ev, idx_hvac, P_base_ratio, Q_base_ratio);
        pv_val_2 = max(0, pv_nom * (1 + RO.pct_pv)); ld_val_2 = ld_nom - RO.abs_ld;
        Con = add_network_constraints(Con, k, NB, NL, branches, Sbase, ...
            U_sq_2, P_br_2, Q_br_2, slack_2_low, slack_2_high, pv_val_2, ld_val_2, ...
            P_ch, P_dis, Q_ess, P_hv, P_ev, P_cpv, Q_pv, idx_pv, idx_ess, idx_ev, idx_hvac, P_base_ratio, Q_base_ratio);
        
        % --- 功率平衡 ---
        p_inj_nom = ld_nom - (pv_nom - P_cpv(k)) - (P_dis(k)-P_ch(k)); 
        Con = [Con; p_inj_nom == Pgrid(k)]; 
        Con = [Con; Pgrid(k) == Pimp(k) - Pexp(k)];
        Con = [Con; 0<=Pimp(k)<=Pimp_max; 0<=Pexp(k)<=Pexp_max];
        
        Cost = Cost + (c_buy(t)*Pimp(k) - c_sell(t)*Pexp(k) ...
                       + c_cpv*P_cpv(k) + c_cwt*P_cwt(k) ...
                       + c_deg*(P_ch(k)+P_dis(k)) ...
                       - c_ev(t)*P_ev(k)) * dt;
        Cost = Cost + 1e5 * (sum(slack_1_low(k,:)) + sum(slack_1_high(k,:)) + sum(slack_2_low(k,:)) + sum(slack_2_high(k,:)));
        if hvac.track_on, Cost = Cost + hvac.lambda_track*zeta_track(k); end
        if hvac.tv_on,    Cost = Cost + hvac.lambda_tv*zeta_tv(k); end
        if ev.tv_on,      Cost = Cost + ev.lambda_tv*zeta_ev(k); end
    end
    
    Cost = Cost - c_terminal * Ebat(Hh);
    
    ops = sdpsettings('solver',solver_name,'verbose',0);
    soln = optimize(Con, Cost, ops);
    
    if soln.problem ~= 0
        warning('Solver error at t=%d. Code: %d', tau, soln.problem);
        sol.Pgrid(tau) = xtm1(3); 
    else
        sol.Pimp(tau) = value(Pimp(1)); sol.Pexp(tau) = value(Pexp(1));
        sol.Pgrid(tau)= sol.Pimp(tau) - sol.Pexp(tau);
        sol.Pch(tau)  = value(P_ch(1));  sol.Pdis(tau) = value(P_dis(1));
        sol.Ebat(tau) = value(Ebat(1));
        sol.Phv(tau)  = value(P_hv(1));  sol.Ehv(tau)  = value(Ehv(1));
        sol.Pev(tau)  = value(P_ev(1));
        sol.Pcpv(tau) = value(P_cpv(1)); sol.Pcwt(tau) = value(P_cwt(1));
        
        xtm1 = [value(Ebat(1)); value(Ehv(1)); value(Pgrid(1))];
        P_hv_prev = value(P_hv(1)); P_ev_prev = value(P_ev(1));
    end
    fprintf('t=%-2d | Pgrid:%+6.0f | Bat:%+6.0f (SOC:%.0f%%)\n', ...
            tau, sol.Pgrid(tau), sol.Pch(tau)-sol.Pdis(tau), 100*sol.Ebat(tau)/Ebat_box(2));
end

% --- [关键] 停止全局计时 ---
real_total_time = toc(total_timer);

%% ============ 3) 数据清洗 (Data Cleaning) ============
noise = 1e-3;
sol.Pcpv(abs(sol.Pcpv)<noise)=0; sol.Pcwt(abs(sol.Pcwt)<noise)=0;
sol.Pimp(abs(sol.Pimp)<noise)=0; sol.Pexp(abs(sol.Pexp)<noise)=0;
sol.Pgrid(abs(sol.Pgrid)<noise)=0;

%% ============ 4) 成本结算与绘图 ============
sol.cost_buy   = sum(c_buy(:)  .* sol.Pimp(:)) * dt;
sol.rev_sell   = sum(c_sell(:) .* sol.Pexp(:)) * dt;
sol.rev_ev     = sum(c_ev(:)   .* sol.Pev(:))  * dt;
sol.cost_curt  = sum((c_cpv*sol.Pcpv(:) + c_cwt*sol.Pcwt(:))*dt);
sol.cost_deg   = sum(c_deg     * (sol.Pch(:) + sol.Pdis(:))) * dt;
sol.M = (c_peak>0)*max(sol.Pimp); sol.cost_peak = c_peak*sol.M;
sol.cost = sol.cost_buy - sol.rev_sell - sol.rev_ev + sol.cost_curt + sol.cost_deg + sol.cost_peak;

fprintf('------------------------------------------------------\n');
fprintf('求解完成。真实耗时: %.2f 秒\n', real_total_time);
fprintf('  总净成本: %8.2f 元\n', sol.cost);

% --- 绘图引擎 ---
ms_set_style();
t  = (1:N)';
clr = struct('grid',[0.1 0.1 0.1], 'imp',[0 0.45 0.74], 'exp',[0.85 0.33 0.1], ...
             'ch',[0 0.45 0.74], 'dis',[0.85 0.33 0.1], 'ebat',[0 0.5 0], ...
             'hv',[0.2 0.6 1], 'ev',[0.58 0.4 0.74], 'cpv',[0.93 0.69 0.13], 'cwt',[0.3 0.75 0.93]);
figure('Name', 'VPP Dispatch (Correct Time)', 'Position', [100 100 1200 600]);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
title(tl, sprintf('VPP 优化结果 | 成本: %.2f | 耗时: %.2fs', sol.cost, real_total_time));

% (1) 联络线功率
nexttile; hold on; box on; grid on;
h1 = area(t, -sol.Pexp, 'FaceColor', clr.exp, 'FaceAlpha', 0.25, 'EdgeColor','none');
h2 = area(t,  sol.Pimp, 'FaceColor', clr.imp, 'FaceAlpha', 0.25, 'EdgeColor','none');
h3 = plot(t, sol.Pgrid,'-','Color', clr.grid,'LineWidth',1.6);
yline(0,'k:'); ylabel('功率 (kW)'); title('电网交互功率 (PCC)');
legend([h1, h2, h3], {'售电', '买电', '净功率'}, 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');

% (2) 储能 BESS
nexttile; hold on; box on; grid on;
b = bar(t, [sol.Pch, -sol.Pdis], 'stacked', 'BarWidth', 0.8);
b(1).FaceColor=clr.ch; b(1).EdgeColor='none'; b(2).FaceColor=clr.dis; b(2).EdgeColor='none';
yyaxis right; 
h_soc = plot(t, sol.Ebat, '.-', 'Color', clr.ebat, 'LineWidth',1.6);
ax=gca; ax.YColor=clr.ebat; ylabel('能量 (kWh)'); ylim(Ebat_box.*[0.98 1.02]);
yyaxis left; ylabel('功率 (kW)'); title('储能系统 (BESS)');
legend([b(1), b(2), h_soc], {'充电', '放电', 'SOC'}, 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');

% (3) 柔性负荷
nexttile; hold on; box on; grid on;
h_hv = plot(t, sol.Phv,'-','Color',clr.hv,'LineWidth',1.6);
h_ev = plot(t, sol.Pev,'-','Color',clr.ev,'LineWidth',1.6);
ylabel('功率 (kW)'); title('柔性负荷响应');
legend([h_hv, h_ev], {'空调 (HVAC)', '电动汽车 (EV)'}, 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');

% (4) 热储能
nexttile; hold on; box on; grid on;
h_th = plot(t, sol.Ehv,'-','Color',clr.hv,'LineWidth',1.6);
plot(t, Ehv_min_seq, '--', 'Color', [.5 .5 .5]); 
plot(t, Ehv_max_seq, '--', 'Color', [.5 .5 .5]);
ylabel('热量 (kWh)'); title('空调热储能状态');
legend(h_th, {'室内热储能'}, 'Location', 'northoutside', 'Box', 'off');

% (5) 弃电
nexttile; hold on; box on; grid on;
h_cpv = area(t, sol.Pcpv, 'FaceColor', clr.cpv, 'FaceAlpha',0.3, 'EdgeColor','none');
h_cwt = area(t, sol.Pcwt, 'FaceColor', clr.cwt, 'FaceAlpha',0.3, 'EdgeColor','none');
ylabel('功率 (kW)'); title('新能源弃电');
legend([h_cpv, h_cwt], {'光伏弃电', '风电弃电'}, 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');

% (6) 统计摘要 (只显示一个总时间)
nexttile; axis off;
txt = sprintf(['成本统计 (Total Cost):\n' ...
               '总成本: %.2f 元\n' ...
               '  - 购电: %.2f \n' ...
               '  - 售电: %.2f \n' ...
               '  - EV收: %.2f \n' ...
               '时间统计 (Time):\n' ...
               '  - 总耗时: %.2f s'], ...  % 只显示这一个
               sol.cost, sol.cost_buy, sol.rev_sell, sol.rev_ev, ...
               real_total_time);
text(0.1,0.5, txt, 'Units','normalized', 'FontSize',11); 
end

%% 辅助函数
function Con = add_network_constraints(Con, k, NB, NL, branches, Sbase, ...
            U_sq, P_br, Q_br, slack_low, slack_high, pv_val, ld_val, ...
            P_ch, P_dis, Q_ess, P_hv, P_ev, P_cpv, Q_pv, ...
            idx_pv, idx_ess, idx_ev, idx_hvac, P_base_ratio, Q_base_ratio)
    p_pv_node=(pv_val-P_cpv(k))/length(idx_pv); q_pv_node=Q_pv(k)/length(idx_pv);
    p_ess_node=P_dis(k)-P_ch(k); q_ess_node=Q_ess(k);
    p_ev_node=P_ev(k)/length(idx_ev); p_hvac_node=P_hv(k)/length(idx_hvac);
    Con = [Con; U_sq(k,1) == 1.0];
    for br = 1:NL
        f=branches(br,1); t=branches(br,2); r=branches(br,3); x=branches(br,4);
        Con=[Con; U_sq(k,t) == U_sq(k,f) - 2*(r*P_br(k,br)/Sbase + x*Q_br(k,br)/Sbase)];
    end
    for i = 1:NB
        br_in=find(branches(:,2)==i); br_out=find(branches(:,1)==i);
        Pin=0; Qin=0; if ~isempty(br_in), Pin=P_br(k,br_in); Qin=Q_br(k,br_in); end
        Pout=0; Qout=0; if ~isempty(br_out), Pout=sum(P_br(k,br_out)); Qout=sum(Q_br(k,br_out)); end
        p_load=P_base_ratio(i)*ld_val; q_load=Q_base_ratio(i)*(ld_val*0.3);
        if i~=1
            p_der=0; q_der=0;
            if ismember(i,idx_pv), p_der=p_der+p_pv_node; q_der=q_der+q_pv_node; end
            if ismember(i,idx_ess), p_der=p_der+p_ess_node; q_der=q_der+q_ess_node; end
            p_dem=p_load;
            if ismember(i,idx_ev), p_dem=p_dem+p_ev_node; end
            if ismember(i,idx_hvac), p_dem=p_dem+p_hvac_node; end
            Con=[Con; (p_der-p_dem)+Pin-Pout==0; (q_der-q_load)+Qin-Qout==0];
        end
    end
    Con=[Con; 0.81-slack_low(k,:)<=U_sq(k,:)<=1.21+slack_high(k,:); slack_low(k,:)>=0; slack_high(k,:)>=0];
    Con=[Con; -20000<=P_br(k,:)<=20000];
end
function v = get_opt(s, n, d), if isfield(s,n) && ~isempty(s.(n)), v=s.(n); else, v=d; end, end
function hvac = get_hvac_opts(opt, Eh_box_real)
    hvac.track_on=false; hvac.tv_on=true; hvac.margin_on=false; hvac.lambda_track=0.02; hvac.lambda_tv=0.1; hvac.delta=2; hvac.Ehv_ref=repmat(mean(Eh_box_real),1,24);
end
function ev = get_ev_opts(opt), ev.tv_on=true; ev.lambda_tv=0.01; end
function ms_set_style()
    set(groot,'defaultFigureColor','w'); set(groot,'defaultAxesFontSize',11);
    set(groot,'defaultAxesBox','on'); set(groot,'defaultAxesGridAlpha',0.2);
end