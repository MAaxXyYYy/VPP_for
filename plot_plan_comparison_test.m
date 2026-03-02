function plot_significant_results()
% VPP Significant Visualization [完全一致版]
% 修改：强制将物理参数对齐到 10MWh/12MW 标准，确保与之前的 IEEE 图表曲线一致。

clc; clear; close all;

%% 1. 准备工作
N = 24; dt = 1;
mat_file = fullfile('xndcFOR', 'WDRO_FOR_test.mat');
if ~exist(mat_file, 'file'), error('请检查路径: %s', mat_file); end
load(mat_file); 

if exist('WDDBG', 'var'), P = WDDBG.params; W = WDDBG.w_seq;
elseif exist('DETDBG', 'var'), P = DETDBG.params; W = DETDBG.w_seq; end

% =======================================================
% [关键修改] 强制参数对齐 (Override Params)
% 即使 mat 文件是 20MWh 的，这里也强制按 10MWh 计算 SOC，
% 保证与之前的 IEEE 论文图表一致。
% =======================================================
fprintf('正在强制对齐物理参数 (10MWh Battery / 12MW Export)...\n');
P.Ebat_box  = [500, 10000];  % 强制 10MWh
P.Pgrid_box = [-12000, 16000]; % 强制 12MW 出口
P.Pch_max   = 5000;
P.Pdis_max  = 5000;
% =======================================================

% 价格
p_valley = 0.35; p_peak = 1.05; p_flat = 0.65; p_spike = 1.30;
c_buy = [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
         p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)];
c_sell = 0.30 * ones(size(c_buy));
c_deg = 0.17; c_ev = 0.60; c_cpv = 10.0; x0 = [5000; 25000; 0]; 

modes = {'DET', 'RO', 'WDRO'};
files = {
    fullfile('xndcFOR', 'DET_FOR.csv'), ...
    fullfile('xndcFOR', 'RO_FOR.csv'), ...
    fullfile('xndcFOR', 'WDRO_FOR_test.csv') 
};
colors = {[0.2 0.4 0.8], [0.8 0.2 0.2], [0.2 0.7 0.3]}; 

%% 2. 计算最优轨迹 (提取 E_bat)
E_bat_plans = zeros(N, 3);
fprintf('正在计算 SOC 轨迹...\n');
for i = 1:3
    if ~exist(files{i}, 'file'), continue; end
    [~, FtA, FtB] = readFtCSV(files{i});
    [~, ~, e_bat_sol] = run_core_logic(N, dt, W, P, FtA, FtB, c_buy, c_sell, x0, c_deg, c_ev, c_cpv);
    E_bat_plans(:, i) = e_bat_sol;
end

%% 3. 计算功率包络 (Flexibility Envelope)
fprintf('正在计算功率可行域包络...\n');
env_max = zeros(N, 3);
env_min = zeros(N, 3);
ops = optimoptions('linprog','Display','off');

for i = 1:3
    if ~exist(files{i}, 'file'), continue; end
    [~, FtA, FtB] = readFtCSV(files{i});
    
    for t = 1:N
        A = FtA{t+1}; b = FtB{t+1};
        if isempty(A) 
            env_max(t,i) = P.Pgrid_box(2); env_min(t,i) = P.Pgrid_box(1);
            continue; 
        end
        
        lb = [P.Ebat_box(1); P.Eh_box(1); P.Pgrid_box(1)];
        ub = [P.Ebat_box(2); P.Eh_box(2); P.Pgrid_box(2)];
        
        % Solve Max
        [~, fval_max] = linprog([0;0;-1], A, b, [], [], lb, ub, ops);
        env_max(t,i) = -fval_max;
        
        % Solve Min
        [~, fval_min] = linprog([0;0;1], A, b, [], [], lb, ub, ops);
        env_min(t,i) = fval_min;
    end
end

%% 4. 绘图 A: 电池 SOC 行为差异
figure('Units', 'pixels', 'Position', [100, 300, 600, 400], 'Color', 'w');
hold on; grid on; box on;
t_ax = 1:N;

% [关键] SOC 计算基准必须是 P.Ebat_box(2) (即我们强制设定的 10000)
SOC_plans = E_bat_plans / P.Ebat_box(2) * 100;

plot(t_ax, SOC_plans(:,2), 'o-', 'Color', colors{2}, 'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', 'RO (Conservative)');
plot(t_ax, SOC_plans(:,3), 's-', 'Color', colors{3}, 'LineWidth', 2.0, 'MarkerSize', 4, 'DisplayName', 'WDRO (Aggressive)');
plot(t_ax, SOC_plans(:,1), '--', 'Color', colors{1}, 'LineWidth', 1.0, 'DisplayName', 'DET Reference');

ylabel('Battery SOC (\%)', 'FontWeight', 'bold'); 
xlabel('Hour', 'FontWeight', 'bold');
title('Battery Dispatch Strategy Comparison', 'FontSize', 12);
legend('Location', 'best');
text(N/2, 50, 'RO stays centered', 'Color', colors{2}, 'HorizontalAlignment', 'center', 'FontSize', 10);
print('Significant_SOC_Compare', '-dpng', '-r300');

%% 5. 绘图 B: 功率包络 (Flexibility Tube)
figure('Units', 'pixels', 'Position', [720, 300, 800, 500], 'Color', 'w');
hold on; grid on; box on;
t_fill = [t_ax, fliplr(t_ax)];

% 1. 绘制 WDRO 区域 (宽)
fill_wdro = [env_max(:,3)', fliplr(env_min(:,3)')];
h_wdro = fill(t_fill, fill_wdro, colors{3}, 'FaceAlpha', 0.3, 'EdgeColor', colors{3}, 'LineStyle', '-', 'DisplayName', 'WDRO Feasible Range');

% 2. 绘制 RO 区域 (窄)
fill_ro = [env_max(:,2)', fliplr(env_min(:,2)')];
h_ro = fill(t_fill, fill_ro, colors{2}, 'FaceAlpha', 0.6, 'EdgeColor', colors{2}, 'LineStyle', '-', 'DisplayName', 'RO Feasible Range');

xlabel('Hour', 'FontWeight', 'bold');
ylabel('Grid Power Capability (kW)', 'FontWeight', 'bold');
title('Flexibility Envelope Comparison (WDRO vs RO)', 'FontSize', 14);
subtitle('Comparison of Dispatchable Range under Uncertainty');
legend([h_wdro, h_ro], {'WDRO Range', 'RO Range'}, 'Location', 'best');

print('Significant_Envelope_Tube', '-dpng', '-r300');
fprintf('绘图完成！图片已保存。\n');
end

%% === 辅助函数 ===
function [P_ref, Cost_Display, E_bat_traj] = run_core_logic(N, dt, W_forecast, P, FtA, FtB, c_buy, c_sell, x0, c_deg, c_ev, c_cpv)
    import yalmip.*;
    P_ch = sdpvar(N,1); P_dis = sdpvar(N,1); P_hv = sdpvar(N,1); P_ev = sdpvar(N,1);
    P_cpv = sdpvar(N,1); P_cwt = sdpvar(N,1); 
    Ebat = sdpvar(N,1); Ehv = sdpvar(N,1);
    Pgrid = sdpvar(N,1); Pimp = sdpvar(N,1); Pexp = sdpvar(N,1);
    Con = []; Cost = 0;
    
    for k=1:N
        dat = W_forecast(:,k);
        if k==1
            Con=[Con; Ebat(k)==x0(1)+(P.eta_c*P_ch(k)-P_dis(k)/P.eta_d)*dt];
            Con=[Con; Ehv(k)==P.rho_hv*x0(2)+(P.eta_hv*P_hv(k))*dt+dat(5)];
        else
            Con=[Con; Ebat(k)==Ebat(k-1)+(P.eta_c*P_ch(k)-P_dis(k)/P.eta_d)*dt];
            Con=[Con; Ehv(k)==P.rho_hv*Ehv(k-1)+(P.eta_hv*P_hv(k))*dt+dat(5)];
        end
        Con=[Con; Pgrid(k)==dat(3)+P_hv(k)+P_ch(k)-P_dis(k)+P_ev(k)-(dat(1)-P_cpv(k))-(dat(2)-P_cwt(k))];
        Con=[Con; P.Ebat_box(1)<=Ebat(k)<=P.Ebat_box(2)];
        Con=[Con; 0<=P_ch(k)<=P.Pch_max; 0<=P_dis(k)<=P.Pdis_max; 0<=P_hv(k)<=P.Phv_max];
        Con=[Con; dat(6)<=P_ev(k)<=min(dat(4),P.Pev_sta)];
        Con=[Con; 0<=P_cpv(k)<=dat(1); 0<=P_cwt(k)<=dat(2)];
        Con=[Con; Pgrid(k)==Pimp(k)-Pexp(k); Pimp(k)>=0; Pexp(k)>=0];
        
        % 限制出口 (Pexp) 和 进口 (Pimp)
        Con=[Con; Pimp(k)<=P.Pgrid_box(2); Pexp(k)<=-P.Pgrid_box(1)];

        if ~isempty(FtA{k+1}), Con=[Con; FtA{k+1}*[Ebat(k);Ehv(k);Pgrid(k)]<=FtB{k+1}]; end
        Cost=Cost+(c_buy(k)*Pimp(k)-c_sell(k)*Pexp(k)+c_deg*(P_ch(k)+P_dis(k))-c_ev*P_ev(k))*dt;
    end
    ops=sdpsettings('solver','cplex','verbose',0);
    sol=optimize(Con,Cost,ops);
    if sol.problem==0
        P_ref=value(Pgrid); Cost_Display=value(Cost); E_bat_traj=value(Ebat);
    else
        P_ref=zeros(N,1); Cost_Display=0; E_bat_traj=zeros(N,1);
    end
end

function [Tbl, FtA, FtB] = readFtCSV(csv_file)
    Tbl = readtable(csv_file); Tmax = max(Tbl.t); FtA=cell(Tmax+1,1); FtB=cell(Tmax+1,1);
    for tt=0:Tmax, idx=find(Tbl.t==tt); if ~isempty(idx), FtA{tt+1}=[Tbl.a_Ebat(idx), Tbl.a_Ehv(idx), Tbl.a_Pgrid(idx)]; FtB{tt+1}=Tbl.b(idx); end; end
end