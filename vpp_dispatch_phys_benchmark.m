function [sol, x0_projected] = vpp_dispatch_robust_benchmark(opt)
% VPP Rolling Dispatch (Online Robust Benchmark - Final Fix 2)
%
% 修复日志：
%   1. [变量定义] 补回了漏掉的 'c_peak' 定义 (第27行)，解决 Cost 计算报错。
%   2. [完整性] 确认 P_hv_prev, P_ev_prev 已包含。

%% ============ 0) 参数定义 ============
if nargin<1, opt = struct(); end
rng(1); 

% --- 1. 鲁棒参数 (Box Uncertainty) ---
RO.pct_pv = 0.10;      % 光伏波动 ±10%
RO.pct_wt = 0.10;      % 风电波动 ±10%
RO.abs_ld = 1500;      % 负荷波动 ±1500 kW
RO.abs_ce = 400;       % EV容量波动
RO.abs_h  = 40;        % 热扰动波动
RO.abs_lev= 200;       % EV离网电量波动

fprintf('[Robust Benchmark] 正在初始化 (Robust Box Margins)...\n');

% --- 2. 基础参数 ---
N = 24; dt = 1.0; hr = 0:(N-1);       
p_valley=0.35; p_flat=0.65; p_peak=1.05; p_spike=1.30;
c_buy_base = [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
              p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)];
c_buy = c_buy_base; c_sell = 0.30*ones(size(c_buy));

% [核心修复] 补全 c_peak 定义
c_cpv=0.02; c_cwt=0.02; c_deg=0.02; c_peak=0.00; c_ev=0.60; c_terminal=p_peak; 

Pimp_max=16000; Pexp_max=14000; Rgrid=10000;    
eta_c=0.95; eta_d=0.95; Ebat_box=[500 20000]; Pch_max=5000; Pdis_max=5000;          
rho_hv=0.94; eta_hv=3.50; Phv_max=5000; T_ref=30; C_th=6000;         
is_day=(hr>=8 & hr<=18); is_even=(hr>=19 & hr<=22); is_night=~is_day & ~is_even; 
Tmin=zeros(1,N); Tmax=zeros(1,N);
Tmin(is_day)=24.0; Tmax(is_day)=26.0;  
Tmin(is_even)=24.0; Tmax(is_even)=28.0;  
Tmin(is_night)=25.0; Tmax(is_night)=29.0;  
Ehv_min_seq = smoothdata(C_th*(T_ref-Tmax),'movmean',3);
Ehv_max_seq = smoothdata(C_th*(T_ref-Tmin),'movmean',3);
H_seq = -350*exp(-0.5*((hr-15)/3.0).^2) + 50*exp(-0.5*((hr-6)/2.5).^2) - 40*exp(-0.5*((hr-19)/1.5).^2); 
Cev_box=[0 4500]; Pev_sta=4000;              
Cev_floor=1500; Cev_amp=2500;              
shape=zeros(size(hr)); mask=(hr>=7 & hr<=22); shape(mask)=sin((pi/(22-7))*(hr(mask)-7));
boost=ones(size(hr)); boost(hr>=11 & hr<=16)=1.15;                  
Cev_cap=(Cev_floor+Cev_amp.*shape).*boost; Cev_cap=min(max(Cev_cap,Cev_box(1)),Cev_box(2));
beta_ev=0.08*ones(1,N); beta_ev(is_day)=0.42; beta_ev(is_even)=0.12;      
Lev_seq=beta_ev.*Cev_cap; 
alpha_pv=0.35; alpha_wt=0.35;
pv_peak=16500; Pv_seq=pv_peak*exp(-0.5*((hr-12.3)/3.1).^2); Pv_seq(hr<6|hr>19)=0;
Wt_seq=5000+1500*sin(2*pi*(hr-3)/24)+1500*exp(-0.5*((hr-21)/1.3).^2); Wt_seq=max(Wt_seq,2000); 
ld_base=7500;
Ld_seq=ld_base+3000*exp(-0.5*((hr-8)/2.1).^2)+4000*exp(-0.5*((hr-19.2)/2.3).^2)-500*exp(-0.5*((hr-13)/2.0).^2);

W_forecast = [Pv_seq; Wt_seq; Ld_seq; Cev_cap; H_seq; Lev_seq];
W_actual   = W_forecast; 

Hwin = 12; solver_name = 'cplex'; 
x0 = [5000; 25000; 0]; 
xtm1 = x0; 

% 初始化上一时刻功率
P_hv_prev = 0; 
P_ev_prev = 0; 

% 扩展向量
if numel(c_buy) ~= N, c_buy = repmat(c_buy(1), 1, N); end
if numel(c_sell) ~= N, c_sell = repmat(c_sell(1), 1, N); end
if numel(c_ev) ~= N, c_ev = repmat(c_ev(1), 1, N); end

hvac = get_hvac_opts(opt, [min(Ehv_min_seq), max(Ehv_max_seq)]); 
ev   = get_ev_opts(opt);

%% ============ 1) 容器初始化 ============
sol.Pgrid= zeros(N,1); sol.Pimp = zeros(N,1); sol.Pexp = zeros(N,1);
sol.Pch  = zeros(N,1); sol.Pdis = zeros(N,1); sol.Phv  = zeros(N,1); sol.Pev  = zeros(N,1);
sol.Pcpv = zeros(N,1); sol.Pcwt = zeros(N,1);
sol.Ebat = zeros(N,1); sol.Ehv  = zeros(N,1);
sol.cost = 0;
sol.solver_time = zeros(N,1); 

%% ============ 2) 在线鲁棒滚动求解 ============
fprintf('开始滚动优化 (Online Robust, Box Uncertainty)...\n');
total_timer = tic;

for tau = 1:N
    t_end = min(N, tau+Hwin-1);
    Hh = t_end - tau + 1;
    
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

    for k=1:Hh
        t = tau + (k-1);
        dat = W_forecast(:,t);
        pv_nom=dat(1); wt_nom=dat(2); ld_nom=dat(3); 
        cev_nom=dat(4); h_nom=dat(5); lev_nom=dat(6);
        
        % --- 计算鲁棒裕度 (Robust Margins) ---
        m_net = RO.abs_ld + RO.pct_pv*pv_nom + RO.pct_wt*wt_nom;
        m_h = RO.abs_h;
        m_ce = RO.abs_ce;
        m_lev = RO.abs_lev;
        m_pv = RO.pct_pv * pv_nom;
        m_wt = RO.pct_wt * wt_nom;

        % --- 构建约束 ---
        
        % 1. 动力学
        if k==1
            Con = [Con; Ebat(k) == xtm1(1) + (eta_c*P_ch(k) - P_dis(k)/eta_d)*dt];
            Con = [Con; Ehv(k)  == rho_hv*xtm1(2) + (eta_hv*P_hv(k))*dt + h_nom];
            Con = [Con; -Rgrid <= Pgrid(k) - xtm1(3) <= Rgrid];
        else
            Con = [Con; Ebat(k) == Ebat(k-1) + (eta_c*P_ch(k) - P_dis(k)/eta_d)*dt];
            Con = [Con; Ehv(k)  == rho_hv*Ehv(k-1) + (eta_hv*P_hv(k))*dt + h_nom];
            Con = [Con; -Rgrid <= Pgrid(k) - Pgrid(k-1) <= Rgrid];
        end
        
        % 2. 功率平衡
        Con = [Con; Pgrid(k) == ld_nom + P_hv(k) + P_ch(k) - P_dis(k) + P_ev(k) ...
                               - (pv_nom - P_cpv(k)) - (wt_nom - P_cwt(k))];
        
        % 3. 物理边界缩紧 (Tightened Bounds)
        Con = [Con; Ebat_box(1) <= Ebat(k) <= Ebat_box(2)];
        
        % HVAC 缩紧
        Con = [Con; Ehv_min_seq(t) + m_h <= Ehv(k) <= Ehv_max_seq(t) - m_h];
        
        % BESS 功率预留
        Con = [Con; 0 <= P_ch(k)  <= Pch_max  - m_net];
        Con = [Con; 0 <= P_dis(k) <= Pdis_max - m_net];
        
        % HVAC 功率
        Con = [Con; 0 <= P_hv(k) <= Phv_max];
        
        % EV 约束缩紧
        Con = [Con; lev_nom + m_lev <= P_ev(k) <= min(cev_nom - m_ce, Pev_sta)];
        
        % 弃电约束
        Con = [Con; 0 <= P_cpv(k) <= alpha_pv * (pv_nom - m_pv)];
        Con = [Con; 0 <= P_cwt(k) <= alpha_wt * (wt_nom - m_wt)];
        
        % 互斥
        Con = [Con; P_ch(k)<=u(k)*Pch_max; P_dis(k)<=(1-u(k))*Pdis_max];
        
        % 电网交互
        Con = [Con; Pgrid(k) == Pimp(k) - Pexp(k)];
        Con = [Con; 0<=Pimp(k)<=Pimp_max; 0<=Pexp(k)<=Pexp_max];
        Con = [Con; Pimp(k) <= M];

        % 4. 成本
        Cost = Cost + (c_buy(t)*Pimp(k) - c_sell(t)*Pexp(k) ...
                       + c_cpv*P_cpv(k) + c_cwt*P_cwt(k) ...
                       + c_deg*(P_ch(k)+P_dis(k)) ...
                       - c_ev(t)*P_ev(k)) * dt;
        
        % 平滑
        if hvac.track_on
            Con = [Con; zeta_track(k) >= Ehv(k)-hvac.Ehv_ref(t)-hvac.delta; zeta_track(k)>=0]; 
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
    Cost = Cost + c_peak * M; % 这里就是之前报错的地方
    
    ops = sdpsettings('solver',solver_name,'verbose',0);
    step_timer = tic;
    soln = optimize(Con, Cost, ops);
    solve_time = toc(step_timer);
    sol.solver_time(tau) = solve_time;
    
    if soln.problem ~= 0
        warning('Infeasible at t=%d. (Robust constraints too tight?)', tau);
        sol.Pgrid(tau)=0; sol.Ebat(tau)=xtm1(1); sol.Ehv(tau)=xtm1(2);
    else
        sol.Pgrid(tau) = value(Pgrid(1)); sol.Ebat(tau)  = value(Ebat(1)); sol.Ehv(tau)   = value(Ehv(1));
        sol.Pimp(tau)  = value(Pimp(1));  sol.Pexp(tau) = value(Pexp(1));
        sol.Pch(tau)   = value(P_ch(1));  sol.Pdis(tau) = value(P_dis(1));
        sol.Phv(tau)   = value(P_hv(1));  sol.Pev(tau)  = value(P_ev(1));
        sol.Pcpv(tau)  = value(P_cpv(1)); sol.Pcwt(tau)= value(P_cwt(1));
        xtm1 = [value(Ebat(1)); value(Ehv(1)); value(Pgrid(1))];
        
        P_hv_prev = value(P_hv(1)); 
        P_ev_prev = value(P_ev(1));
    end
    
    fprintf('t=%-2d | Time: %.4f s | Grid:%+6.0f | Bat:%+6.0f | Status: %s\n', ...
            tau, solve_time, sol.Pgrid(tau), sol.Pch(tau)-sol.Pdis(tau), yalmiperror(soln.problem));
end

total_time = toc(total_timer);
avg_time = mean(sol.solver_time);
fprintf('------------------------------------------------\n');
fprintf('求解完成 (Online Robust)。\n');
fprintf('总计耗时: %.4f s\n', total_time);
fprintf('------------------------------------------------\n');

%% ============ 3) 数据清洗 ============
noise_threshold = 1e-3;
sol.Pcpv(abs(sol.Pcpv) < noise_threshold) = 0;
sol.Pcwt(abs(sol.Pcwt) < noise_threshold) = 0;
sol.Pimp(abs(sol.Pimp) < noise_threshold) = 0;
sol.Pexp(abs(sol.Pexp) < noise_threshold) = 0;
sol.Pgrid(abs(sol.Pgrid)< noise_threshold) = 0;

sol.cost_buy   = sum(c_buy(:) .* sol.Pimp(:) * dt);
sol.rev_sell   = sum(c_sell(:) .* sol.Pexp(:) * dt);
sol.rev_ev     = sum(c_ev(:) .* sol.Pev (:) * dt);
sol.cost_curt  = sum((c_cpv*sol.Pcpv(:) + c_cwt*sol.Pcwt(:))*dt);
sol.cost_deg   = sum(c_deg*(sol.Pch(:)+sol.Pdis(:))*dt);
sol.M = (c_peak>0)*max(sol.Pimp); sol.cost_peak = c_peak*sol.M;
sol.cost = sol.cost_buy - sol.rev_sell - sol.rev_ev + sol.cost_curt + sol.cost_deg + sol.cost_peak;

%% ============ 4) 简单绘图 ============
ms_set_style();
t = 1:N;
figure('Name', 'Online Robust Benchmark', 'Position', [150 150 1200 600]);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
title(tl, sprintf('在线鲁棒调度 (Online Robust) | Cost: %.2f', sol.cost));

nexttile; hold on; area(t, -sol.Pexp, 'FaceAlpha',0.3); area(t, sol.Pimp, 'FaceAlpha',0.3); 
plot(t, sol.Pgrid, 'k-', 'LineWidth', 1.5); title('PCC'); grid on;

nexttile; hold on; bar(t, [sol.Pch, -sol.Pdis], 'stacked'); 
yyaxis right; plot(t, sol.Ebat, 'LineWidth', 2); ylim(Ebat_box.*[0.9 1.1]); title('BESS');

nexttile; plot(t, [sol.Phv, sol.Pev], 'LineWidth', 1.5); legend('HVAC','EV'); title('Flex Load'); grid on;

nexttile; plot(t, sol.Ehv, 'LineWidth', 1.5); 
hold on; plot(t, Ehv_min_seq, 'r--'); plot(t, Ehv_max_seq, 'r--'); title('Ehv (Comfort)');

nexttile; area(t, [sol.Pcpv, sol.Pcwt]); title('Curtailment');

nexttile; axis off;
txt = sprintf('Robustness:\nBox Uncertainty\nCost: %.2f', sol.cost);
text(0.1,0.5, txt, 'FontSize', 12);

end

function v = get_opt(s, n, d), if isfield(s,n) && ~isempty(s.(n)), v=s.(n); else, v=d; end, end
function hvac = get_hvac_opts(opt, Eh_box_real)
    hvac.track_on = get_opt(opt,'hvac_track_on',false);
    hvac.tv_on    = get_opt(opt,'hvac_tv_on',true);
    hvac.margin_on= get_opt(opt,'hvac_margin_on',false);
    hvac.lambda_track = 0.02; hvac.lambda_tv = 0.1; hvac.delta = 2;
    hvac.m_dn = 5; hvac.m_up = 5;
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