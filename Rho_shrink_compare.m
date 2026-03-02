%% ========================================================================
%  Compare_Three_Methods.m
%  功能：三方案深度对比 (Double Adaptive vs. Rho Adaptive vs. Fixed)
% =========================================================================
clear; clc; close all;
rng(1); % 确保三次调用的随机噪声一致

%% 1. 批量计算三个算例
% 模式定义:
% 1 = Double Adaptive (全自适应: 形状+大小)
% 2 = Rho Adaptive Only (仅半径自适应: 仅大小)
% 3 = Fixed Benchmark (固定基准)

fprintf('>>> 计算 Case 3: Fixed Benchmark (Baseline)...\n');
[V3, ~] = WDRO_Core(3);

fprintf('\n>>> 计算 Case 2: Adaptive Rho Only (Size)...\n');
[V2, ~] = WDRO_Core(2);

fprintf('\n>>> 计算 Case 1: Adaptive Double-Norm (Shape + Size)...\n');
[V1, DBG] = WDRO_Core(1);

fprintf('\n----------------------------------------\n');
fprintf('全部计算完成，开始绘图分析...\n');

%% 2. 数据处理
N = length(V1)-1;
vol_1 = get_volume_seq(V1); % Double
vol_2 = get_volume_seq(V2); % Rho Only
vol_3 = get_volume_seq(V3); % Fixed

%% 3. [图1] 绝对体积轨迹 (Volume Trajectory)
figure('Name','Volume Trajectory Comparison','Position',[100 200 1000 500],'Color','w');
hold on; grid on;

% 绘制区域填充 (体现波动性影响)
x = 0:N-1;
plot(x, vol_3, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Fixed Benchmark');
plot(x, vol_2, 'b-o', 'LineWidth', 1.5, 'MarkerSize',4, 'DisplayName', 'Adaptive \rho_\infty Only');
plot(x, vol_1, 'r-s', 'LineWidth', 2.0, 'MarkerFaceColor','r', 'MarkerSize',5, 'DisplayName', 'Adaptive Double-Norm (Proposed)');

xlabel('Time (h)'); ylabel('Feasible Region Volume (m^3 equivalent)');
title('Feasible Region Volume Dynamics under Different Mechanisms');
legend('Location','best');

% 标注高波动区域
idx_low = find(DBG.vol_idx < 0.05);
if ~isempty(idx_low)
    xline(idx_low(1), ':', 'Night (Low Vol)', 'LabelVerticalAlignment','top');
end

%% 4. [图2] 相对增益分解 (Decomposition of Gains)
% 我们想展示：
% (1) 从 Fixed -> Rho Adaptive 带来的改变 (Base Gain)
% (2) 从 Rho Adaptive -> Double Adaptive 带来的额外改变 (Shape Gain)

figure('Name','Gain Decomposition','Position',[150 150 1000 450],'Color','w');

% 计算相对 Fixed 的变化率
diff_rho = (vol_2 - vol_3) ./ vol_3 * 100;        % 仅半径自适应的贡献
diff_double = (vol_1 - vol_3) ./ vol_3 * 100;     % 总贡献
diff_shape = diff_double - diff_rho;              % 形状(L1 cut)的额外贡献

% 准备堆叠柱状图数据
% 注意：为了处理正负值混合的堆叠，通常比较复杂。
% 这里我们简化策略：画两个并列柱子，或者画叠加线
b = bar(x, [diff_rho(:), diff_shape(:)], 'stacked', 'EdgeColor','none');
b(1).FaceColor = [0.2 0.6 0.8]; % 蓝色：半径缩放贡献
b(2).FaceColor = [0.9 0.4 0.3]; % 橙色：L1切角贡献

yline(0, 'k-', 'LineWidth', 1);
ylabel('Volume Change Relative to Benchmark (%)');
xlabel('Time (h)');
legend({'Contribution of Adaptive \rho_\infty (Size)', 'Contribution of Adaptive \rho_1 (Shape)'}, ...
       'Location','northoutside', 'Orientation','horizontal');
title('Decomposition of Feasible Region Expansion/Shrinkage');

% 右轴：显示波动率，解释原因
yyaxis right
plot(x, DBG.vol_idx, 'Color',[0.5 0.5 0.5], 'LineStyle','--', 'LineWidth',1.5);
ylabel('System Volatility Index');
set(gca, 'YColor', [0.4 0.4 0.4]);

%% 子函数：体积计算
function vol = get_volume_seq(V)
    N = length(V)-1;
    vol = zeros(1,N);
    for t=1:N
        if ~isempty(V{t}) && size(V{t},1)>=4
            try [~,v]=convhulln(V{t}); vol(t)=v; catch, vol(t)=0; end
        end
    end
end