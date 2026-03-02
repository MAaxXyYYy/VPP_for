function Calibrate_Rho_10MW()
%% ========================================================================
%  Calibrate_Rho_10MW.m (IEEE 绘图版)
%  功能：计算满足 95% 可靠性的最佳 Wasserstein 半径 (rho)
%  输出：推荐半径数值 + IEEE 格式的高质量插图
% =========================================================================
clear; clc; rng(1);

%% 1. 参数配置
w_typical = [
    16500;  % PV (取峰值)
    6000;   % WT
    7500;   % Load
    2000;   % EV Capacity
    0;      % H
    500     % EV Leaving
];

WD = struct();
WD.Nsamp = 5000;       
WD.scale = 'mad';      
WD.sig_rel_pv = 0.15;  % 光伏波动 15%
WD.sig_rel_wt = 0.15;  % 风电波动 15%
WD.sig_abs_ld = 500;   % 负荷波动 500 kW
WD.sig_abs_ce = 800;   
WD.sig_abs_h  = 80;    
WD.sig_abs_lev= 1000;   
WD.R = [ 1.00  0.25 -0.40  0.10  0.00;
         0.25  1.00 -0.25  0.05  0.00;
        -0.40 -0.25  1.00  0.25 -0.20;
         0.10  0.05  0.25  1.00  0.00;
         0.00  0.00 -0.20  0.00  1.00 ];

% 边界盒
Pv_box  = [0, 20000]; 
Wt_box  = [0, 10000]; 
Ld_box  = [0, 15000]; 
Ce_box  = [0, 5000]; 
H_box   = [-500, 500]; 
Lev_box = [0, 5000];

%% 2. 生成合成历史数据
fprintf('Generating samples...\n');
Xi_history = wd_local_synth(w_typical.', WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box);
Error_history = Xi_history - w_typical.';

%% 3. 执行校准
fprintf('Calibrating Rho using K-Fold validation...\n');
target_reliability = 0.95; 
[rho_opt, cv_curve] = calibrate_rho_core(Error_history, target_reliability);

%% 4. 输出结果与 IEEE 格式绘图
fprintf('--------------------------------------\n');
fprintf('Recommended Rho: %.4f\n', rho_opt);
fprintf('--------------------------------------\n');

% 定义 IEEE 标准色卡
clr_blue   = [0.000, 0.447, 0.741]; % 主曲线
clr_red    = [0.850, 0.325, 0.098]; % 目标线
clr_green  = [0.466, 0.674, 0.188]; % 选中点
clr_grey   = [0.500, 0.500, 0.500]; % 辅助线

% 创建图形窗口：宽度 8.8cm (IEEE 单栏标准)，高度 7cm
figure('Units', 'centimeters', 'Position', [10, 10, 8.8, 7], 'Color', 'w');

% 绘制主曲线
plot(cv_curve(:,1), cv_curve(:,2), '-o', ...
    'Color', clr_blue, 'LineWidth', 1.2, ...
    'MarkerSize', 3.5, 'MarkerFaceColor', 'w', 'DisplayName', 'Reliability Curve');
hold on; box on; grid on;

% 设置坐标轴网格透明度
ax = gca;
ax.GridAlpha = 0.15;
ax.MinorGridAlpha = 0.1;

% 绘制目标线 (Target 95%)
yline(target_reliability, '--', ...
    'Color', clr_red, 'LineWidth', 1.2, 'DisplayName', 'Target (95\%)');

% 绘制选中的 Rho 垂线
plot([rho_opt, rho_opt], [0, target_reliability], '--', ...
    'Color', clr_green, 'LineWidth', 1.2, 'HandleVisibility', 'off');

% 标记最佳点 (交点)
plot(rho_opt, target_reliability, 'p', ...
    'MarkerSize', 9, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', [0.929 0.694 0.125], ...
    'DisplayName', sprintf('Optimal $\\rho=%.2f$', rho_opt));

% 坐标轴标签 (使用 LaTeX)
xlabel('Wasserstein Radius ($\rho$)', 'Interpreter', 'latex', 'FontSize', 10);
ylabel('Reliability Level ($1-\beta$)', 'Interpreter', 'latex', 'FontSize', 10);

% 坐标轴设置
set(gca, 'FontName', 'Times New Roman', 'FontSize', 9); % 刻度字体
ylim([0.8, 1.02]); % 聚焦于高可靠性区域
xlim([0, max(cv_curve(:,1))]);

% 图例设置 (放置在右下角，无边框，更紧凑)
legend('Location', 'southeast', 'Interpreter', 'latex', 'FontSize', 8, 'Box', 'off');

% 添加文字标注 (Annotation)
txt_str = sprintf('\\textbf{Selected} $\\rho=%.2f$\nReliability $\\ge 0.95$', rho_opt);
text(rho_opt + 0.1, target_reliability - 0.05, txt_str, ...
    'Interpreter', 'latex', 'FontSize', 8, 'Color', 'k', ...
    'BackgroundColor', 'w', 'EdgeColor', 'none', 'Margin', 0.1);

% 打印提示
fprintf('绘图完成。建议使用 "exportgraphics(gcf, ''Calibrate_Result.png'', ''Resolution'', 300)" 保存。\n');

end

%% ========================================================================
%  核心算法与 Helper 函数
% ========================================================================
function [rho_opt, cv_curve] = calibrate_rho_core(samples, target_rel)
    N_s = size(samples, 1);
    rho_list = 0.05 : 0.05 : 2.5; 
    n_folds = 5;                  
    
    c = 1.4826;
    sc = c * median(abs(samples - median(samples)), 1);
    sc = max(sc, 1e-6); 
    
    indices = zeros(N_s, 1);
    rand_idx = randperm(N_s);
    fold_size = floor(N_s / n_folds);
    for k = 1:n_folds
        start_idx = (k-1) * fold_size + 1;
        if k == n_folds, end_idx = N_s; else, end_idx = k * fold_size; end
        indices(rand_idx(start_idx:end_idx)) = k;
    end
    
    reliability_scores = zeros(length(rho_list), 1);
    
    for i = 1:length(rho_list)
        rho = rho_list(i);
        fold_reliabilities = zeros(n_folds, 1);
        for k = 1:n_folds
            test_idx = (indices == k);
            train_idx = ~test_idx;
            X_test  = samples(test_idx, :);
            X_train = samples(train_idx, :);
            
            is_covered = false(size(X_test, 1), 1);
            for t = 1:size(X_test, 1)
                xi = X_test(t, :);
                % 简化的覆盖判断：距离最近样本的马氏/加权距离是否 < rho
                % 注意：这里是简化逻辑，为了计算速度。实际 WDRO 约束更复杂。
                % 但作为半径校准，测量“覆盖率”是合理的。
                diff = abs(X_train - xi) ./ sc;
                dist_vals = max(diff, [], 2); % Inf-norm distance
                if min(dist_vals) <= rho
                    is_covered(t) = true;
                end
            end
            fold_reliabilities(k) = mean(is_covered);
        end
        reliability_scores(i) = mean(fold_reliabilities);
    end
    
    valid_idx = find(reliability_scores >= target_rel);
    if isempty(valid_idx)
        rho_opt = max(rho_list);
    else
        rho_opt = rho_list(valid_idx(1));
    end
    cv_curve = [rho_list(:), reliability_scores(:)];
end

function Xi = wd_local_synth(w_nom, WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box)
    Ns = WD.Nsamp;
    s_pv  = max(1, w_nom(1))*WD.sig_rel_pv;
    s_wt  = max(1, w_nom(2))*WD.sig_rel_wt;
    s_ld  = WD.sig_abs_ld;
    s_ce  = WD.sig_abs_ce;
    s_h   = WD.sig_abs_h;
    s_lev = WD.sig_abs_lev;
    S = diag([s_pv, s_wt, s_ld, s_ce, s_h, s_lev]);
    R = WD.R; if size(R,1)~=6, R = blkdiag(R, 1); end
    Sigma = S * R * S.';  
    A = (Sigma+Sigma.')/2 + 1e-12*eye(6);
    [U,pd] = chol(A,'lower');
    if pd>0, U = chol(diag(max(diag(A),1e-9)),'lower'); end
    Z  = randn(Ns,6) * U.';       
    Xi = w_nom(:).' + Z;
    boxes = [Pv_box; Wt_box; Ld_box; Ce_box; H_box; Lev_box];
    for k=1:6, Xi(:,k) = min(max(Xi(:,k), boxes(k,1)), boxes(k,2)); end
end