    function show_region_advantage()
% SHOW_REGION_ADVANTAGE [IEEE 分块布局版]
% 修改：将成本对比独立为一张子图 (Subplot C)，形成 "上1下2" 的布局。
% 风格：IEEE Transactions 标准排版

clc; clear; close all;

% ==================== 0. 全局绘图设置 ====================
set(0, 'DefaultAxesFontName', 'Times New Roman');
set(0, 'DefaultTextFontName', 'Times New Roman');
set(0, 'DefaultAxesFontSize', 11);     
set(0, 'DefaultTextInterpreter', 'latex'); 
set(0, 'DefaultLegendInterpreter', 'latex');
set(0, 'DefaultAxesTickLabelInterpreter', 'latex');
set(0, 'DefaultLineLineWidth', 1.5);

% 色卡
CLR_RO   = [0.850, 0.325, 0.098]; % 砖红 (RO)
CLR_WDRO = [0.000, 0.447, 0.741]; % 深蓝 (WDRO)
CLR_PRICE= [0.600, 0.600, 0.600]; % 灰色 (Price)
CLR_LIM  = [0.200, 0.200, 0.200]; % 深灰 (Limit)

fprintf('正在生成分块布局对比图...\n');

% ==================== 1. 数据计算 ====================
file_cfgs.RO.csv   = 'RO_FOR.csv';    
file_cfgs.WDRO.csv = 'WDRO_FOR_test.csv'; 
param_file = 'WDRO_FOR_test.mat';

if ~exist(param_file, 'file'), error('请先运行 wdro_for_test.m'); end
tmp = load(param_file);
if isfield(tmp, 'WDDBG'), dat = tmp.WDDBG; else, dat = tmp.DETDBG; end
PARAMS = dat.params; W_forecast = dat.w_seq; N = 24; dt = 1;
PARAMS.Ebat_box = [500, 10000]; PARAMS.Pch_max = 5000; PARAMS.Pdis_max = 5000;

modes = {'RO', 'WDRO'}; plans = struct();
for i = 1:length(modes)
    mode = modes{i};
    csv_file = file_cfgs.(mode).csv;
    if ~exist(csv_file, 'file'), continue; end
    [~, FtA, FtB] = readFtCSV(csv_file);
    [P_ref, Cost, Sol] = run_day_ahead_opt(N, dt, W_forecast, PARAMS, FtA, FtB);
    plans.(mode).P_ref = P_ref; plans.(mode).Cost = Cost; plans.(mode).Sol = Sol;
end
if ~isfield(plans, 'RO') || ~isfield(plans, 'WDRO'), error('缺少数据文件'); end

cost_ro = plans.RO.Cost; cost_wdro = plans.WDRO.Cost;
saving_pct = ((cost_ro - cost_wdro) / cost_ro) * 100;

% ==================== 2. 开始绘图 (2x2 布局) ====================
figure('Units', 'centimeters', 'Position', [5, 5, 19, 14], 'Color', 'w');
t = 1:N;

% --- 子图 A: 功率计划 (占据上半部分) ---
% 使用 subplot(2,2, [1 2]) 让它横跨第一行
ax1 = subplot(2, 2, [1 2]);
set(ax1, 'Position', [0.08, 0.58, 0.88, 0.37]); % 手动微调位置 [left bottom width height]
box on; hold on; grid on; ax1.GridAlpha = 0.15;

% [右轴] 电价
yyaxis right;
c_buy = [0.35*ones(1,8), 1.05*ones(1,3), 0.65*ones(1,3), 1.05*ones(1,3), 1.30*ones(1,5), 0.65*ones(1,2)];
area(t, c_buy, 'FaceColor', CLR_PRICE, 'EdgeColor', 'none', 'FaceAlpha', 0.12);
ylabel('Price (RMB)', 'Color', 'k', 'FontSize', 10);
ax1.YAxis(2).Color = 'k'; ylim([0 1.8]);
lgd_price = plot(nan,nan,'s','MarkerFaceColor',CLR_PRICE,'MarkerEdgeColor','none','Color',[0.9 0.9 0.9]);

% [左轴] 功率
yyaxis left;
p_ro = plot(t, plans.RO.P_ref, '--o', 'Color', CLR_RO, 'MarkerSize', 4, 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
p_wdro = plot(t, plans.WDRO.P_ref, '-s', 'Color', CLR_WDRO, 'MarkerSize', 5, 'MarkerFaceColor', CLR_WDRO, 'LineWidth', 1.5);

ylabel('Power $P_{\mathrm{grid}}$ (kW)');
xlim([0.5, 24.5]); xticks(1:2:24); ax1.XTickLabel = []; % 隐藏 X 轴刻度，因为下面有图
ax1.YColor = 'k';

title('Impact of Operating Region on Day-Ahead Dispatch', 'FontSize', 12, 'FontWeight', 'bold');
text(0.02, 0.95, '(a)', 'Units', 'normalized', 'FontWeight', 'bold');

legend(ax1, [p_wdro, p_ro, lgd_price], ...
    {'WDRO Plan', 'RO Plan', 'Price'}, ...
    'Location', 'north', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 10);


% --- 子图 B: SOC 轨迹 (占据左下角) ---
ax2 = subplot(2, 2, 3);
set(ax2, 'Position', [0.08, 0.10, 0.40, 0.36]); % 左下位置
box on; hold on; grid on; ax2.GridAlpha = 0.15;

yline(PARAMS.Ebat_box(1), ':', 'Color', CLR_LIM, 'LineWidth', 1.2);
yline(PARAMS.Ebat_box(2), ':', 'Color', CLR_LIM, 'LineWidth', 1.2);

plot(t, plans.RO.Sol.Ebat, '--', 'Color', CLR_RO, 'LineWidth', 1.5);
plot(t, plans.WDRO.Sol.Ebat, '-', 'Color', CLR_WDRO, 'LineWidth', 2);

% 填充
x_fill = [t, fliplr(t)];
y_fill = [plans.WDRO.Sol.Ebat', fliplr(plans.RO.Sol.Ebat')];
fill(x_fill, y_fill, CLR_WDRO, 'FaceAlpha', 0.08, 'EdgeColor', 'none');

ylabel('Energy $E_{\mathrm{bat}}$ (kWh)');
xlabel('Time (Hour)');
xlim([0.5, 24.5]); ylim([0 11000]); xticks(1:6:24);
text(0.02, 0.95, '(b)', 'Units', 'normalized', 'FontWeight', 'bold');
title('SOC Trajectory', 'FontWeight', 'normal', 'FontSize', 11);


% --- 子图 C: 成本对比 (占据右下角) ---
% 这就是您要求的独立子图
ax3 = subplot(2, 2, 4);
set(ax3, 'Position', [0.57, 0.10, 0.39, 0.36]); % 右下位置
box on; hold on; grid on; ax3.GridAlpha = 0.15;

% 绘制柱状图
b = bar([1, 2], [cost_ro, cost_wdro], 0.6);
b.FaceColor = 'flat';
b.CData(1,:) = CLR_RO;   % 红色 RO
b.CData(2,:) = CLR_WDRO; % 蓝色 WDRO

% 设置坐标轴
set(gca, 'XTick', [1 2], 'XTickLabel', {'RO', 'WDRO'}, 'FontSize', 10, 'FontName', 'Arial');
ylabel('Total Cost (RMB)');
xlim([0.4, 2.6]);
% 自动调整 Y 轴范围，使顶部留出写字的空间
ylim([0, max(cost_ro, cost_wdro) * 1.25]); 

% 标注数值 (在柱子内部或顶部)
text(1, cost_ro*0.95, sprintf('%.0f', cost_ro), 'Horiz','center', 'Color','w', 'FontSize',9, 'FontWeight','bold', 'VerticalAlignment','top');
text(2, cost_wdro*0.95, sprintf('%.0f', cost_wdro), 'Horiz','center', 'Color','w', 'FontSize',9, 'FontWeight','bold', 'VerticalAlignment','top');

% 标注节省比例 (画箭头或横线)
h_line = max(cost_ro, cost_wdro) * 1.05;
plot([1, 2], [h_line, h_line], 'k-', 'LineWidth', 1); % 连接线
text(1.5, h_line, sprintf('\\textbf{Save %.1f\\%%}', saving_pct), ...
    'Color', [0 0.5 0], 'FontSize', 10, 'Horiz', 'center', 'VerticalAlignment','bottom');

text(0.02, 0.95, '(c)', 'Units', 'normalized', 'FontWeight', 'bold');
title('Economic Comparison', 'FontWeight', 'normal', 'FontSize', 11);

end

% ==================== 辅助函数 (保持不变) ====================
function [P_ref, Cost, Sol] = run_day_ahead_opt(N, dt, W_forecast, P, FtA, FtB)
    P_ch = sdpvar(N,1); P_dis = sdpvar(N,1); P_hv = sdpvar(N,1); P_ev = sdpvar(N,1);
    P_cpv = sdpvar(N,1); P_cwt = sdpvar(N,1); u = binvar(N,1);
    Ebat = sdpvar(N,1); Ehv = sdpvar(N,1);
    Pgrid = sdpvar(N,1); Pimp = sdpvar(N,1); Pexp = sdpvar(N,1);
    
    p_valley = 0.35; p_flat = 0.65; p_peak = 1.05; p_spike = 1.30;
    c_buy = [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
             p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)];
    c_sell = 0.30 * ones(1,N); 
    Con = []; Cost = 0;
    x0 = [5000; 25000; 0];
    for k=1:N
        dat = W_forecast(:,k);
        if k==1
            Con = [Con; Ebat(k) == x0(1) + (P.eta_c*P_ch(k) - P_dis(k)/P.eta_d)*dt];
            Con = [Con; Ehv(k)  == P.rho_hv*x0(2) + (P.eta_hv*P_hv(k))*dt + dat(5)];
        else
            Con = [Con; Ebat(k) == Ebat(k-1) + (P.eta_c*P_ch(k) - P_dis(k)/P.eta_d)*dt];
            Con = [Con; Ehv(k)  == P.rho_hv*Ehv(k-1) + (P.eta_hv*P_hv(k))*dt + dat(5)];
        end
        Con = [Con; Pgrid(k) == dat(3) + P_hv(k) + P_ch(k) - P_dis(k) + P_ev(k) - (dat(1) - P_cpv(k)) - (dat(2) - P_cwt(k))];
        A = FtA{k+1}; b = FtB{k+1};
        if ~isempty(A), Con = [Con; A * [Ebat(k); Ehv(k); Pgrid(k)] <= b ]; end
        Con = [Con; P.Ebat_box(1) <= Ebat(k) <= P.Ebat_box(2)];
        Con = [Con; 0<=P_ch(k)<=P.Pch_max; 0<=P_dis(k)<=P.Pdis_max];
        Con = [Con; P_ch(k)<=u(k)*P.Pch_max; P_dis(k)<=(1-u(k))*P.Pdis_max];
        Con = [Con; Pgrid(k) == Pimp(k) - Pexp(k)];
        Con = [Con; 0<=Pimp(k)<=P.Pgrid_box(2); 0<=Pexp(k)<=-P.Pgrid_box(1)];
        Con = [Con; 0<=P_hv(k)<=P.Phv_max];
        Con = [Con; 0<=P_ev(k)<=P.Pev_sta];
        Con = [Con; 0<=P_cpv(k)<=dat(1); 0<=P_cwt(k)<=dat(2)];
        Cost = Cost + (c_buy(k)*Pimp(k) - c_sell(k)*Pexp(k) + 0.17*(P_ch(k)+P_dis(k))) * dt;
    end
    ops = sdpsettings('solver','cplex','verbose',0);
    soln = optimize(Con, Cost, ops);
    P_ref = value(Pgrid); Cost = value(Cost); Sol.Ebat = value(Ebat);
end
function [Tbl, FtA, FtB] = readFtCSV(csv_file)
    Tbl = readtable(csv_file);
    Tmax = max(Tbl.t); FtA=cell(Tmax+1,1); FtB=cell(Tmax+1,1);
    for tt=0:Tmax
        idx = find(Tbl.t==tt);
        if ~isempty(idx), FtA{tt+1}=[Tbl.a_Ebat(idx), Tbl.a_Ehv(idx), Tbl.a_Pgrid(idx)]; FtB{tt+1}=Tbl.b(idx); end
    end
end