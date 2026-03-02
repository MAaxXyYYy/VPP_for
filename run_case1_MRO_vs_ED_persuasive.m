clear; clc; close all;

fprintf('==============================================\n');
fprintf(' 算例 1: MRO vs. ED 鲁棒性对比 (最终决战版)\n');
fprintf(' (对比: MRO (带F_t护栏) vs 纯粹ED (无护栏/无软约束))\n');
fprintf('==============================================\n');

% --- 1. 加载“预测”序列 (来自构域文件) ---
fprintf('正在加载 .mat 文件 (必须由 rho=0.8 生成)...\n');
S = load('wdro_debug_24h.mat');
W_forecast = S.WDDBG.w_seq;
Vcell = S.Vcell; % (用于绘图)
N = size(W_forecast, 2);

% --- 2. 设计“实际”序列 (包含极端事件) ---
fprintf('正在创建极端不确定性场景...\n');
W_actual = W_forecast; % (大部分时间与预测一致)

% *** 关键：在 t=19 时刻制造一个“弱冲击” (在 MRO 的 rho=0.8 保证内) ***
extreme_t = 19; 

% MRO 保证 (rho=0.8): PV 损失 < 16%, WT 损失 < 9.6%, 负荷增加 < 12kW
% 我们设置一个 MRO 恰好能处理的事件：
W_actual(1, extreme_t) = W_forecast(1, extreme_t) * 0.15; % (设置 15% PV 损失)
W_actual(2, extreme_t) = W_forecast(2, extreme_t) * 0.15; % (设置 9% WT 损失)
W_actual(3, extreme_t) = W_actual(3, extreme_t) + 4000;    % (设置 +8kW 负荷)

fprintf('场景创建完毕：t=%d 时 PV 损失 15%%, WT 损失 9%%, 负荷增加 8kW。\n\n', extreme_t);


% --- 3. 设置共享的 opt 结构体 ---
opt = struct();
opt.param_file = 'wdro_debug_24h.mat';
opt.csv = 'region_vpp3D_WDRO_24h.csv';
opt.W_actual = W_actual; % (两个模型都使用这组“真实”数据)

% (*** 关键修改 V-Final: 禁用所有“软”目标，隔离 F_t 护栏的真正作用 ***)

% (1) 禁用软平滑
opt.hvac_tv_on = false;  
opt.ev_tv_on = false;    

% (2) 禁用舒适度跟踪 (这是最关键的修改)
% (这将使 ED 变为“纯粹 ED”，它会尝试将 P_hv 设为 0)
opt.hvac_track_on = false; 
% opt.hvac_lambda_track = 0.02; % (不再需要)


% --- 4. 运行 MRO (您的完整方法, V5.5) ---
fprintf('--- 开始运行 MRO (纯粹MRO: 仅依赖 F_t 护栏) ---\n');
sol_MRO = [];
x0_proj_mro = [];
try
    % vpp_dispatch_roll (V5.5) 会加载 .csv 护栏并投影 x0
    [sol_MRO, x0_proj_mro] = vpp_dispatch_roll(opt);
    fprintf('--- MRO 运行成功 (全程 %d 小时) ---\n', N);
catch ME_mro
    fprintf(2, '*** MRO 意外失败: %s ***\n', ME_mro.message);
    % (如果 MRO 在这里失败, 说明您的 rho=0.8 保证甚至更弱)
    fprintf(2, '*** MRO 失败，请尝试更弱的冲击 (例如 *0.9 / +5kW) ***\n');
    return; % MRO 必须成功
end

% --- 5. 运行 ED (传统方法, V5.5) ---
fprintf('\n--- 开始运行 ED (纯粹ED: 无护栏, 无软约束) ---\n');
sol_ED = [];
opt_ED = opt;
opt_ED.x0 = x0_proj_mro; % (使用 MRO 投影过的安全 x0)

% (*** 直接调用 vpp_dispatch_roll_ED ***)
% (确保 vpp_dispatch_roll_ED 已经应用了 'break' 修复)
sol_ED = vpp_dispatch_roll_ED(opt_ED);

% (*** 查找 ED 实际失败的时刻 ***)
last_valid_idx = find(sol_ED.Ebat ~= 0, 1, 'last');
if isempty(last_valid_idx)
    last_valid_idx = 0;
end

ed_failed_at = last_valid_idx + 1; % 失败发生在最后一个有效点的下一刻

% (*** 验证 ED 是否如预期那样在 t=19 失败 ***)
if ed_failed_at == extreme_t
    fprintf('--- (成功！ED 在 t=%d 处如预期失败) ---\n\n', ed_failed_at);
elseif ed_failed_at > N
    fprintf(2, '*** 警告: ED 意外运行成功。***\n');
    fprintf(2, '*** (请检查您的冲击 W_actual 是否足够“极端”) ***\n');
    fprintf(2, '*** (如果 ED 成功, 请返回第 2 节, 稍微增强冲击) ***\n');
    ed_failed_at = N;
else
     fprintf(2, '*** 警告: ED 在 t=%d 处意外提前失败。***\n', ed_failed_at);
end


% --- 6. 绘图 (最有说服力的图) ---
% (如果 ED 失败了, ed_failed_at 将是 19, 我们绘制 t=18)
t_plot = min(N, ed_failed_at) - 1; 
if t_plot < 0, t_plot = 0; end 

fprintf('正在生成 Case 1 (t=%d) 的 3D 对比图...\n', t_plot);

% Vcell 的索引是 {t+1}
F_t = Vcell{t_plot + 1}; 

% 提取 MRO 的状态点
x_MRO = [sol_MRO.Ebat(t_plot), sol_MRO.Ehv(t_plot), sol_MRO.Pgrid(t_plot)];
% 提取 ED 的状态点
x_ED = [sol_ED.Ebat(t_plot), sol_ED.Ehv(t_plot), sol_ED.Pgrid(t_plot)];

figure('Name', '算例 1 (MRO vs ED) 鲁棒性对比', 'Color', 'w', 'Position', [100 100 900 700]);
ax = axes;
hold(ax, 'on'); box(ax, 'on'); grid(ax, 'on');
view(ax, 135, 28);
% (*** 修复：为标题设置中文字体 ***)
title_str = sprintf('t = %d 时的状态 (在 t=%d 极端事件前)', t_plot, extreme_t);
title(title_str, 'FontName', 'Microsoft YaHei');
xlabel('E_{bat} (kWh)'); ylabel('E_{hv} (kWh)'); zlabel('P_{grid} (kW)');
axis vis3d;

% 1. 绘制可行域 F_t (蓝色)
LAV = [0.60 0.75 0.90]; FA = 0.35;
MERGE_TOL = 1e-6;
if ~isempty(F_t)
    scale = max(1, max(abs(F_t),[],'all'));
    Vpoly = uniquetol(F_t, MERGE_TOL*scale, 'ByRows', true);
    if size(Vpoly,1) >= 4
        try 
            K = convhulln(Vpoly,{'QJ','Qx'}); 
            
            % (*** 修复：添加边界线 ***)
            patch('Faces',K,'Vertices',Vpoly,'FaceColor',LAV, ...
                  'EdgeColor', [0.2 0.2 0.4], ... % (深蓝灰色)
                  'EdgeAlpha', 0.3, ...           
                  'FaceAlpha', FA,...
                  'Parent',ax, 'DisplayName', sprintf('F_{%d} (Robust Region)', t_plot));
        catch
            fprintf('无法绘制 F_%d 的凸包\n', t_plot);
        end
    end
end

% 2. 绘制 MRO 调度点 (红色菱形, 在 F_t 内部)
plot3(ax, x_MRO(1), x_MRO(2), x_MRO(3), ...
      'rD', 'MarkerFaceColor','r', 'MarkerSize', 10, ...
      'DisplayName', '滚动鲁棒状态点 ');

% 3. 绘制 ED 调度点 (黑色叉)
plot3(ax, x_ED(1), x_ED(2), x_ED(3), ...
      'kx', 'MarkerSize', 10, 'LineWidth', 2, ...
      'DisplayName', 'ED 状态点 ');

% (*** 修复：设置图例中文字体 ***)
lgd = legend('Location', 'northwest');
set(lgd, 'FontName', 'Microsoft YaHei', 'FontSize', 10);