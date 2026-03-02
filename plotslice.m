function plot_slices_10MW_Final_Rev4()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  plot_slices_10MW_Final_Rev4.m
%  修改反馈：最内层颜色“再浅一点”。
%  视觉效果：
%  1. 内层：鲜亮的皇家蓝 (Bright Royal Blue) -> 实心但明快。
%  2. 中层：清澈的天蓝 (Clear Sky Blue) -> 半透。
%  3. 外层：淡雅的云灰蓝 (Pale Blue Gray) -> 骨架。
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear; clc; close all;

%% ======================== 1. 加载数据 ========================
files = {'DET_FOR.mat', 'WDRO_FOR_test.mat', 'RO_FOR.mat'};
names = {'Deterministic (Outer)', 'WDRO (Middle)', 'Robust Opt (Inner)'};

% --- 配色方案 (Rev4: 全面提亮) ---
% 1. Det: 非常浅的灰蓝，作为背景轮廓
% 2. WDRO: 中间层，明亮的天蓝
% 3. RO: 核心层，提亮后的鲜艳蓝 (不再是黑压压的深蓝)
colors = [0.75 0.80 0.85;   % Det: Pale Blue Gray
          0.40 0.75 0.95;   % WDRO: Bright Sky Blue
          0.28 0.55 0.90];  % RO: Royal Blue (Lighter & Vibrant)

% --- 透明度策略 ---
% Inner = 1.0: 依然保持实心，否则会和外面两层混色变脏
% Middle = 0.30: 通透，能看见里面的亮蓝色核心
% Outer = 0.10: 稍微有点存在感，但主要看框
f_alphas = [0.10, 0.30, 1.00]; 

% --- 边框策略 ---
e_alphas = [0.40, 0.60, 1.00]; 

data = struct();
exist_flags = [false, false, false];
fprintf('正在加载数据...\n');
for i = 1:3
    if exist(files{i}, 'file')
        tmp = load(files{i}, 'Vcell');
        data(i).Vcell = tmp.Vcell;
        data(i).name  = names{i};
        exist_flags(i) = true;
    else
        warning('未找到 %s，将跳过。', files{i});
        data(i).Vcell = {};
    end
end
if ~any(exist_flags), error('无数据文件。'); end

%% ======================== 2. 绘制体积曲线 ========================
N = 24; 
vols = zeros(N, 3);
for i = 1:3
    if ~exist_flags(i), continue; end
    for t = 1:N
        if t > length(data(i).Vcell), continue; end
        V = data(i).Vcell{t};
        if size(V,1) >= 4
            try
                [~, v_val] = convhulln(V, {'QJ', 'Pp'}); 
                vols(t, i) = v_val;
            catch
                vols(t, i) = 0;
            end
        end
    end
end

figure('Name','Feasible Region Volume','Position',[100 500 1000 400], 'Color','w');
hold on; grid on; box on;
hrs = 0:(N-1);
for i = 1:3
    if ~exist_flags(i), continue; end
    plot(hrs, vols(:,i), '-o', 'Color', colors(i,:), ...
        'LineWidth', 2, 'MarkerFaceColor', colors(i,:), 'DisplayName', names{i});
end
title('Feasible Region Volume');
legend('Location','best'); xlim([0 23]);

%% ======================== 3. 绘制 3D 切片 (亮色工程风) ========================
slices_to_plot = [6, 12]; 
num_slices = length(slices_to_plot);
figure('Name','3D Slices Rev4','Position',[50 50 600*num_slices 600], 'Color', [1 1 1]);

% 绘制顺序：内 -> 中 -> 外
draw_order = [3, 2, 1]; 

for k = 1:num_slices
    target_t = slices_to_plot(k);
    idx_t = target_t + 1;
    
    ax = subplot(1, num_slices, k); 
    hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    
    set(ax, 'GridColor', [0.6 0.6 0.6], 'GridAlpha', 0.3, 'LineWidth', 0.8);
    view(ax, 135, 25);
    
    all_V = [];
    
    for sys_idx = draw_order
        if ~exist_flags(sys_idx), continue; end
        if idx_t > length(data(sys_idx).Vcell), continue; end
        
        V = data(sys_idx).Vcell{idx_t};
        if isempty(V), continue; end
        
        all_V = [all_V; V]; %#ok<AGROW>
        
        scale_plot = max(max(abs(V),[],1)); 
        if scale_plot==0, scale_plot=1; end
        V_draw = uniquetol(V, 1e-6*scale_plot, 'ByRows', true);
        
        if size(V_draw, 1) >= 4
            try
                K = convhulln(V_draw, {'QJ', 'Pp'});
                
                % 边框设置
                if sys_idx == 1 % 外层
                    edge_col = [0.6 0.6 0.6]; % 稍深的灰边框，勾勒轮廓
                    l_width = 0.8;
                elseif sys_idx == 2 % 中层
                    edge_col = colors(sys_idx,:) * 0.8; % 同色系边框
                    l_width = 1.0;
                else % 内层 (实心)
                    edge_col = 'none'; % 保持无边框，纯净
                    l_width = 0.5;
                end
                
                patch('Vertices', V_draw, 'Faces', K, ...
                      'FaceColor', colors(sys_idx,:), ...
                      'EdgeColor', edge_col, ...
                      'FaceAlpha', f_alphas(sys_idx), ...     
                      'EdgeAlpha', e_alphas(sys_idx), ...     
                      'LineWidth', l_width, ... 
                      'Parent', ax);
            catch ME
                fprintf('  [Warn] t=%d %s Patch 失败\n', target_t, names{sys_idx});
            end
        end
    end
    
    % === 调整坐标轴 ===
    if ~isempty(all_V)
        margin = 0.1; 
        min_v = min(all_V); max_v = max(all_V);
        range_v = max_v - min_v; range_v(range_v==0) = 1;
        xlim(ax, [min_v(1)-margin*range_v(1), max_v(1)+margin*range_v(1)]);
        ylim(ax, [min_v(2)-margin*range_v(2), max_v(2)+margin*range_v(2)]);
        zlim(ax, [min_v(3)-margin*range_v(3), max_v(3)+margin*range_v(3)]);
    else
        text(ax, 0.5, 0.5, 'No Data', 'HorizontalAlignment','center');
    end
    
    xlabel(ax, 'E_{bat} (kWh)'); ylabel(ax, 'E_{hv} (kWh)'); zlabel(ax, 'P_{grid} (kW)');
    title(ax, sprintf('Hour %d', target_t), 'FontSize', 12, 'FontWeight', 'bold');
    
    % === Lighting Flat (关键: 保持这个设置) ===
    lighting(ax, 'flat'); 
    camlight(ax, 'headlight'); 
    material(ax, 'dull'); 
end

% Legend
L = legend(ax, names(exist_flags), 'Orientation','horizontal');
L.Position = [0.2 0.01 0.6 0.05]; 
end