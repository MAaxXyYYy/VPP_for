function fig4_final_longer_arrow()
    % fig4_final_longer_arrow.m
    % 1. [箭头调整] 将中央箭头拉长 (坐标范围扩大到 0.46 -> 0.54)。
    % 2. [核心保留] 使用 axes 替代 subplot 以允许重叠；背景透明；Z-fighting 修复；高度一致。
    
    clc; clear; close all;
    
    %% 1. 几何定义
    V_box = [
        0 0 0; 1 0 0; 1 1 0; 0 1 0;
        0 0 1; 1 0 1; 1 1 1; 0 1 1
    ];
    
    F_box = [
        1 2 6 5; 2 3 7 6; 3 4 8 7; 
        4 1 5 8; 1 2 3 4; 5 6 7 8
    ];
    
    % 切点与新几何
    k1 = [0.4, 1.0, 1.0];
    k2 = [1.0, 0.4, 1.0];
    k3 = [1.0, 1.0, 0.4];
    V_new = [k1; k2; k3];
    
    V_kept_cloud = [V_box(1:6,:); V_box(8,:); V_new];
    K_kept = convhull(V_kept_cloud);
    
    % 切平面
    center = mean(V_new);
    normal = [1; 1; 1] / norm([1; 1; 1]);
    u = [-1; 1; 0]; u = u/norm(u);
    v = cross(normal, u);
    plane_size = 0.6; 
    
    Plane_Corners = [
        center' + plane_size*u + plane_size*v, ...
        center' - plane_size*u + plane_size*v, ...
        center' - plane_size*u - plane_size*v, ...
        center' + plane_size*u - plane_size*v
    ]'; 

    % 修复 Z-fighting (防闪烁)
    offset_dist = 0.01; 
    Plane_Corners = Plane_Corners + normal' * offset_dist;

    %% 2. 绘图通用参数
    f = figure('Color', 'w', 'Position', [100, 200, 1200, 500]);
    
    C_BODY = [1.0, 0.8, 0.35];
    C_PLANE = [0.2, 0.6, 1.0];
    C_DOT_RED = [0.85, 0.1, 0.1];
    C_DOT_BLUE = [0, 0.3, 0.8];
    
    AZ = 135; EL = 25; 
    
    % 统一坐标轴范围
    COMMON_XLIM = [-0.6, 1.5];
    COMMON_YLIM = [-0.2, 1.5];
    COMMON_ZLIM = [-0.2, 1.8]; 
    
    %% 3. 左图 (a) - 使用 axes
    % Position: [left, bottom, width, height]
    ax1 = axes('Parent', f, 'Position', [0.15, 0.15, 0.42, 0.75]);
    set(ax1, 'Color', 'none'); % 背景透明
    hold on; axis equal; axis off;
    
    patch('Vertices', V_box, 'Faces', F_box, ...
        'FaceColor', C_BODY, 'FaceAlpha', 0.9, ...
        'EdgeColor', 'k', 'LineWidth', 1.2);
    
    scatter3(V_box(:,1), V_box(:,2), V_box(:,3), 45, C_DOT_BLUE, 'LineWidth', 1.5);
    
    view(AZ, EL);
    xlim(COMMON_XLIM); ylim(COMMON_YLIM); zlim(COMMON_ZLIM);
    
    %% 4. 右图 (b) - 使用 axes
    % Position: 重叠布局
    ax2 = axes('Parent', f, 'Position', [0.43, 0.15, 0.42, 0.75]);
    set(ax2, 'Color', 'none'); % 背景透明
    hold on; axis equal; axis off;
    
    patch('Vertices', V_kept_cloud, 'Faces', K_kept, ...
        'FaceColor', C_BODY, 'FaceAlpha', 0.9, ...
        'EdgeColor', 'k', 'LineWidth', 1.2);
        
    plot3([1 k1(1)], [1 k1(2)], [1 k1(3)], 'k--', 'LineWidth', 0.8);
    plot3([1 k2(1)], [1 k2(2)], [1 k2(3)], 'k--', 'LineWidth', 0.8);
    plot3([1 k3(1)], [1 k3(2)], [1 k3(3)], 'k--', 'LineWidth', 0.8);
    
    patch('Vertices', Plane_Corners, 'Faces', [1 2 3 4], ...
        'FaceColor', C_PLANE, 'FaceAlpha', 0.6, ...
        'EdgeColor', C_PLANE, 'LineWidth', 1.0, ...
        'FaceLighting', 'none'); 
        
    plot3([k1(1) k2(1)], [k1(2) k2(2)], [k1(3) k2(3)], 'b-', 'LineWidth', 1.5);
    plot3([k2(1) k3(1)], [k2(2) k3(2)], [k2(3) k3(3)], 'b-', 'LineWidth', 1.5);
    plot3([k3(1) k1(1)], [k3(2) k1(2)], [k3(3) k1(3)], 'b-', 'LineWidth', 1.5);
    
    scatter3(V_new(:,1), V_new(:,2), V_new(:,3), 50, C_DOT_RED, 'filled', 'MarkerEdgeColor', 'k');
    
    % 标注
    txt_pos = [-0.5, 1.2, 1.7]; 
    text(txt_pos(1), txt_pos(2), txt_pos(3), 'Generated cutting plane $H_t$', ...
        'Interpreter', 'latex', 'Color', [0, 0.2, 0.7], 'FontSize', 14, ...
        'HorizontalAlignment', 'right');
    
    view(AZ, EL);
    xlim(COMMON_XLIM); ylim(COMMON_YLIM); zlim(COMMON_ZLIM);
    
    %% 5. 中央箭头 (加长版)
    % 从 0.46 到 0.54 (跨度 0.08)
    annotation('arrow', [0.46 0.54], [0.5 0.5], ...
        'Color', [0.8 0.6 0.2], 'LineWidth', 4, 'HeadWidth', 12, 'HeadStyle', 'plain');
end