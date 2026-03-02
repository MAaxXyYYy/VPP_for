function plot_trajectory_in_regions(opt)
% PLOT_TRAJECTORY_IN_REGIONS - 运行 MRO 调度，
% 并在 3D 可行域上绘制 MRO 的实际运行轨迹。
% (对标论文 Fig. 20)
%
% *** 版本 4 (增加清晰的边界线) ***
%   - 绘制半透明的 patch (面)
%   - 提取 patch 的边，并用 plot3 覆盖一层不透明的线框

if nargin < 1
    opt = struct(); % 使用默认设置
end

% --- 1. 加载离线可行域 (Vcell) ---
param_file = get_opt(opt, 'param_file', 'WDRO_FOR.mat');
csv_file   = get_opt(opt, 'csv', 'WDRO_FOR.csv');
assert(exist(param_file,'file')==2, '未找到 %s', param_file);
S = load(param_file);
assert(isfield(S, 'Vcell'), '未在 .mat 文件中找到 Vcell');
Vcell = S.Vcell;
N = 24; % 假设 N=24

% --- 2. 运行在线 MRO 调度 (获取 sol 和 x0_projected) ---
opt.csv = csv_file;
opt.param_file = param_file;
fprintf('[Plotter] 正在运行 MRO 调度以获取轨迹...\n');
[sol, x0_projected] = vpp_dispatch_roll(opt); 
fprintf('[Plotter] MRO 调度完成。\n');

% --- 3. 提取 MRO 轨迹 (和 x0_projected) ---
mro_trajectory = [sol.Ebat, sol.Ehv, sol.Pgrid];
x0_point_projected = x0_projected(1:3).'; 

fprintf('[Plotter] 开始绘制 MRO 轨迹与 3D 可行域对比图...\n');

figure('Name','MRO Trajectory vs. Robust Feasible Regions (t=0..11)',...
       'Position',[100 100 1400 700],'Color','w');
   
% --- 颜色和透明度参数 ---
% (面 Face)
LAV = [0.60 0.75 0.90];  % 浅蓝色 面颜色
FA  = 0.35;              % 面透明度
% (线框 Wireframe) - *** 新增 ***
WIRE_COLOR = [0.25 0.40 0.60]; % 较深的蓝色/灰色
WIRE_WIDTH = 0.7;              % 线宽

% (MRO 轨迹点)
MRO_MARKER_COLOR = 'r';
MRO_MARKER_TYPE  = 'D';
MRO_MARKER_SIZE  = 9;

MERGE_TOL = 1e-6;

% --- 统一坐标轴 (使用 x0_projected 和 mro_trajectory) ---
all_region_pts = vertcat(Vcell{:});
all_plot_pts = [all_region_pts; x0_point_projected; mro_trajectory];
allPtsValid = all_plot_pts(all(isfinite(all_plot_pts), 2), :);

if isempty(allPtsValid)
    xlim_all = [0 1]; ylim_all = [0 1]; zlim_all = [0 1];
else
    xlim_all = [min(allPtsValid(:,1)) max(allPtsValid(:,1))];
    ylim_all = [min(allPtsValid(:,2)) max(allPtsValid(:,2))];
    zlim_all = [min(allPtsValid(:,3)) max(allPtsValid(:,3))];
    if diff(xlim_all)<1e-3, xlim_all = xlim_all + [-1 1]; else, xlim_all = xlim_all + diff(xlim_all)*[-0.05 0.05]; end
    if diff(ylim_all)<1e-3, ylim_all = ylim_all + [-1 1]; else, ylim_all = ylim_all + diff(ylim_all)*[-0.05 0.05]; end
    if diff(zlim_all)<1e-3, zlim_all = zlim_all + [-1 1]; else, zlim_all = zlim_all + diff(zlim_all)*[-0.05 0.05]; end
end


% --- 4. 循环绘图 ---
rows = 2; cols = 6;
for tt = 0:(rows*cols - 1)
    if tt >= N
        subplot(rows, cols, tt+1); axis off;
        continue;
    end
    
    Vpoly = Vcell{tt+1}; % 可行域 F_t
    
    if tt == 0
        x_mro_t = x0_point_projected; % t=0 (已投影)
    else
        x_mro_t = mro_trajectory(tt, :); % t>0
    end

    ax = subplot(rows, cols, tt+1); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
    view(ax,135,28);
    
    if mod(tt, cols) == 0, ylabel(ax,'E_{hv} (kWh)'); end
    if floor(tt/cols) == (rows-1), xlabel(ax,'E_{bat} (kWh)'); end
    if tt == 0, zlabel(ax,'P_{grid} (kW)'); end
    
    title(ax, sprintf('F_t (t = %d)', tt));
    axis(ax,'vis3d'); axis(ax,'tight');
    
    xlim(ax, xlim_all); ylim(ax, ylim_all); zlim(ax, zlim_all);
    
    % --- 绘图步骤 (顺序: 面 -> 点 -> 线) ---
    K = []; % 初始化 K
    if ~isempty(Vpoly)
        scale = max(1, max(abs(Vpoly),[],'all'));
        Vpoly = uniquetol(Vpoly, MERGE_TOL*scale, 'ByRows', true);
        if size(Vpoly,1) >= 4
            try K = convhulln(Vpoly,{'QJ','Qx'}); catch, K = []; end
        end
    end
    
    % 1. 绘制半透明的面 (Face)
    if ~isempty(K)
        patch('Faces',K,'Vertices',Vpoly,'FaceColor',LAV, ...
              'EdgeColor', LAV, ... % *** 修改: 边颜色与面相同
              'FaceAlpha',FA,'EdgeAlpha',0.1,'LineWidth',0.5,... % *** 修改: 边透明度设为 0.1
              'Parent',ax, 'HandleVisibility','off');
    end
    
    % 2. 绘制 MRO 轨迹点 (Point)
    plot3(ax, x_mro_t(1), x_mro_t(2), x_mro_t(3), ...
          MRO_MARKER_TYPE, 'MarkerFaceColor',MRO_MARKER_COLOR, 'MarkerSize', MRO_MARKER_SIZE, ...
          'Color', MRO_MARKER_COLOR, ...
          'DisplayName', 'MRO Dispatch Point');
          
    % 3. 绘制清晰的边界线 (Wireframe) - *** 新增 ***
    if ~isempty(K)
        % 提取所有唯一的边
        edges = [K(:,[1 2]); K(:,[2 3]); K(:,[3 1])];
        edges = sort(edges, 2);
        unique_edges = unique(edges, 'rows');
        
        % 获取所有边的 x, y, z 坐标
        v1_idx = unique_edges(:, 1);
        v2_idx = unique_edges(:, 2);
        
        % 格式: [x1_e1, x2_e1; x1_e2, x2_e2; ...]
        x_coords = [Vpoly(v1_idx, 1), Vpoly(v2_idx, 1)]';
        y_coords = [Vpoly(v1_idx, 2), Vpoly(v2_idx, 2)]';
        z_coords = [Vpoly(v1_idx, 3), Vpoly(v2_idx, 3)]';
        
        % 一次性绘制所有线
        plot3(ax, x_coords, y_coords, z_coords, ...
              'Color', WIRE_COLOR, ...
              'LineWidth', WIRE_WIDTH, ...
              'HandleVisibility', 'off');
    end
end

% 添加一个统一的图例
subplot(rows, cols, 1);
legend('Location','northwest');
fprintf('[Plotter] MRO 轨迹对比图完成。\n');

end

%% ============ 辅助函数 (Auxiliary Functions) ============

function v = get_opt(s, name, default)
    if isfield(s,name) && ~isempty(s.(name))
        v = s.(name); 
    else
        v = default; 
    end
end