function plot_trajectory_in_regions(opt)
% PLOT_TRAJECTORY_IN_REGIONS
% 运行 MRO 调度，并在 3D 可行域上绘制 MRO 的实际运行轨迹（对标论文 Fig.20/运行域-轨迹图）
%
% ====== 本版本特性（重点修复） ======
% 1) sol 字段名兼容：自动识别 Ebat/E_bat/... , Ehv/E_hvac/... , Pgrid/P_grid/...
% 2) 自动对齐“时刻索引”：识别 sol 是否包含 x0（N+1）并对齐到 Vcell(t)
% 3) 可选修正：
%    - opt.region_perm = [1 2 3]  % 若 Vcell 的列顺序不是 [Ebat,Ehv,Pgrid]，可置换
%    - opt.flip_pgrid  = true     % 若在线 Pgrid 与离线域 Pgrid 正负号约定相反，可翻转
% 4) 可选诊断：检查点是否在凸包内（linprog/lsqlin 可用则启用）
%
% ====== 输入 opt 常用项 ======
% opt.param_file : 'WDRO_FOR.mat'
% opt.csv        : 'WDRO_FOR.csv'
% opt.x0         : 初始点（可选）
% opt.region_perm: 域列置换（可选）
% opt.flip_pgrid : 是否翻转 Pgrid（可选）
% opt.force_has_x0_in_sol : 强制认为 sol 含 x0（可选，true/false）
% opt.check_in_hull : 是否做“点在凸包内”数值检查（默认 true）
%
% Maxy / VPP_FOR project

if nargin < 1, opt = struct(); end

% ---------- 1) 加载离线可行域 Vcell ----------
param_file = get_opt(opt, 'param_file', 'WDRO_FOR.mat');
csv_file   = get_opt(opt, 'csv',        'WDRO_FOR.csv');
assert(exist(param_file,'file')==2, '未找到 %s', param_file);

S = load(param_file);
assert(isfield(S, 'Vcell'), '未在 .mat 文件中找到 Vcell');
Vcell = S.Vcell;
assert(iscell(Vcell), 'Vcell must be a cell array.');

Nv = numel(Vcell);
fprintf('[Plotter] Loaded Vcell with Nv = %d\n', Nv);

% ---------- 2) 运行在线 MRO 调度（获取 sol） ----------
opt.csv        = csv_file;
opt.param_file = param_file;

fprintf('[Plotter] 正在运行 MRO 调度以获取轨迹...\n');

sol = [];
try
    % 旧版可能返回 [sol, x0_projected]，新版仅 sol
    [sol, ~] = vpp_dispatch_roll(opt);
catch
    sol = vpp_dispatch_roll(opt);
end
fprintf('[Plotter] MRO 调度完成。\n');

% 方便你调试：把 sol 导出到 base workspace
try, assignin('base','sol_plot',sol); catch, end

% ---------- 3) 获取/恢复 x0_projected ----------
x0_point_projected = get_x0_projected(opt, S);   % 1x3 row [Ebat, Ehv, Pgrid]

% ---------- 4) 从 sol 提取轨迹（字段名兼容） ----------
Ebat  = pick_field(sol, {'Ebat','E_bat','E_BAT','E_bess','E_BESS','E_storage','E_sto'});
Ehv   = pick_field(sol, {'Ehv','E_hv','Ehvac','E_hvac','E_HVAC','E_tcl','E_TCL'});
Pgrid = pick_field(sol, {'Pgrid','P_grid','PGrid','P_GRID','P_pcc','PCC','P_PCC','Pcc'});

Ebat  = Ebat(:);
Ehv   = Ehv(:);
Pgrid = Pgrid(:);

% 可选：翻转 Pgrid 号（若离线域与在线定义相反）
if get_opt(opt,'flip_pgrid',false)
    Pgrid = -Pgrid;
end

% 轨迹矩阵（注意：这里是 sol 给的序列；是否含 x0，下一步对齐）
traj_raw = [Ebat, Ehv, Pgrid];
Nt = size(traj_raw,1);

fprintf('[Plotter] Extracted sol trajectory length Nt = %d\n', Nt);

% ---------- 5) 域列顺序置换（若 Vcell 不是 [Ebat,Ehv,Pgrid]） ----------
region_perm = get_opt(opt,'region_perm',[1 2 3]);
assert(numel(region_perm)==3 && all(sort(region_perm)==[1 2 3]), ...
    'opt.region_perm 必须是 [1 2 3] 的一个置换');

% ---------- 6) 自动对齐 “t 的含义” ----------
% 目标：绘图时，tt=0 用 x0；tt>=1 用与 Vcell{tt+1} 对应的点
%
% 常见两类：
% A) sol 存的是 x_1..x_N（长度 Nv 或 Nv-?） -> tt 对应 idx=tt
% B) sol 存的是 x_0..x_N（长度 Nv+1） -> tt 对应 idx=tt+1
%
% 自动判别：Nt==Nv+1 => has_x0_in_sol = true
% 也允许 opt.force_has_x0_in_sol 覆盖
if isfield(opt,'force_has_x0_in_sol') && ~isempty(opt.force_has_x0_in_sol)
    has_x0_in_sol = logical(opt.force_has_x0_in_sol);
else
    has_x0_in_sol = (Nt == Nv + 1);
end
fprintf('[Plotter] has_x0_in_sol = %d (Nt=%d, Nv=%d)\n', has_x0_in_sol, Nt, Nv);

% ---------- 7) 统一坐标轴范围（收集所有点） ----------
all_region_pts = [];
for k = 1:Nv
    Vk = Vcell{k};
    if isempty(Vk), continue; end
    Vk = Vk(:,region_perm);
    Vk = Vk(all(isfinite(Vk),2),:);
    all_region_pts = [all_region_pts; Vk]; %#ok<AGROW>
end

% 轨迹也按绘图坐标系（Ebat,Ehv,Pgrid）加入
all_plot_pts = [all_region_pts; x0_point_projected; traj_raw];
allPtsValid = all_plot_pts(all(isfinite(all_plot_pts), 2), :);

if isempty(allPtsValid)
    xlim_all = [0 1]; ylim_all = [0 1]; zlim_all = [0 1];
else
    xlim_all = pad_lim([min(allPtsValid(:,1)) max(allPtsValid(:,1))]);
    ylim_all = pad_lim([min(allPtsValid(:,2)) max(allPtsValid(:,2))]);
    zlim_all = pad_lim([min(allPtsValid(:,3)) max(allPtsValid(:,3))]);
end

% ---------- 8) 绘图参数 ----------
LAV = [0.60 0.75 0.90];
FA  = 0.35;
WIRE_COLOR = [0.25 0.40 0.60];
WIRE_WIDTH = 0.7;

MRO_MARKER_COLOR = 'r';
MRO_MARKER_TYPE  = 'D';
MRO_MARKER_SIZE  = 9;

MERGE_TOL = 1e-6;

check_in_hull = get_opt(opt,'check_in_hull',false);

% ---------- 9) 绘图（2x6 子图，tt=0..11） ----------
figure('Name','MRO Trajectory vs. Robust Feasible Regions', ...
    'Position',[100 100 1400 700],'Color','w');

rows = 2; cols = 6;
nSub = rows*cols;

fprintf('[Plotter] 开始绘制...\n');

for tt = 0:(nSub - 1)
    ax = subplot(rows, cols, tt+1); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
    view(ax,135,28);

    if tt >= Nv
        axis(ax,'off');
        continue;
    end

    % 当前可行域
    Vpoly = Vcell{tt+1};
    if ~isempty(Vpoly)
        Vpoly = Vpoly(:,region_perm);
    end

    % 当前点：tt=0 用 x0；tt>=1 用 sol 轨迹对齐后的 idx
    if tt == 0
        x_mro_t = x0_point_projected;
    else
        idx = tt + 1+ has_x0_in_sol;  % has_x0_in_sol=1 => tt=1取idx=2
        idx = min(max(idx,1), Nt);
        x_mro_t = traj_raw(idx,:);
    end

    % 坐标标签（按你的习惯：左列标 y、下排标 x、第一张标 z）
    if mod(tt, cols) == 0
        ylabel(ax,'E_{hv} (kWh)','Interpreter','none');
    end
    if floor(tt/cols) == (rows-1)
        xlabel(ax,'E_{bat} (kWh)','Interpreter','none');
    end
    if tt == 0
        zlabel(ax,'P_{grid} (kW)','Interpreter','none');
    end

    title(ax, sprintf('F_t (t = %d)', tt), 'Interpreter','none');
    axis(ax,'vis3d'); axis(ax,'tight');
    xlim(ax, xlim_all); ylim(ax, ylim_all); zlim(ax, zlim_all);

    % --- 计算凸包 ---
    K = [];
    Vplot = Vpoly;
    if ~isempty(Vplot)
        scale = max(1, max(abs(Vplot),[],'all'));
        Vplot = uniquetol(Vplot, MERGE_TOL*scale, 'ByRows', true);
        if size(Vplot,1) >= 4
            try
                K = convhulln(Vplot, {'QJ','Qx'});
            catch
                K = [];
            end
        end
    end

    % --- 面片 ---
    if ~isempty(K)
        patch('Faces',K,'Vertices',Vplot,'FaceColor',LAV, ...
            'EdgeColor', LAV, ...
            'FaceAlpha',FA,'EdgeAlpha',0.1,'LineWidth',0.5, ...
            'Parent',ax, 'HandleVisibility','off');
    end

    % --- 线框 ---
    if ~isempty(K)
        edges = [K(:,[1 2]); K(:,[2 3]); K(:,[3 1])];
        edges = sort(edges, 2);
        unique_edges = unique(edges, 'rows');

        v1 = unique_edges(:, 1);
        v2 = unique_edges(:, 2);

        x_coords = [Vplot(v1,1), Vplot(v2,1)]';
        y_coords = [Vplot(v1,2), Vplot(v2,2)]';
        z_coords = [Vplot(v1,3), Vplot(v2,3)]';

        plot3(ax, x_coords, y_coords, z_coords, ...
            'Color', WIRE_COLOR, 'LineWidth', WIRE_WIDTH, ...
            'HandleVisibility', 'off');
    end

    % --- 点 ---
    plot3(ax, x_mro_t(1), x_mro_t(2), x_mro_t(3), ...
        MRO_MARKER_TYPE, ...
        'MarkerFaceColor',MRO_MARKER_COLOR, ...
        'MarkerSize', MRO_MARKER_SIZE, ...
        'Color', MRO_MARKER_COLOR, ...
        'DisplayName', 'MRO Dispatch Point');

    % --- 可选：数值诊断（点是否在凸包内） ---
    if check_in_hull && ~isempty(Vplot) && size(Vplot,1) >= 4
        [inside, err, method] = in_hull_convexcombo(Vplot, x_mro_t, 1e-6);
        if ~isempty(method)
            % 在标题后加一个小标识（不影响整体风格）
            if inside
                subtitle_str = sprintf('in-hull(%s), err=%.2e', method, err);
            else
                subtitle_str = sprintf('OUT(%s), err=%.2e', method, err);
            end
            % 尽量不挤标题：用 text 放右上角
            try
                text(ax, 0.02, 0.98, subtitle_str, 'Units','normalized', ...
                    'HorizontalAlignment','left','VerticalAlignment','top', ...
                    'FontSize',8,'Color',[0.2 0.2 0.2]);
            catch
            end
        end
    end

    % 字体（有则用）
    try, set(ax,'FontName','Microsoft YaHei'); catch, end
end

% 图例
subplot(rows, cols, 1);
lg = legend('Location','northwest');
set(lg,'Interpreter','none');
try, set(lg,'FontName','Microsoft YaHei'); catch, end

fprintf('[Plotter] 完成。\n');

end

%% ===================== 辅助函数 =====================

function v = get_opt(s, name, default)
if isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

function lim2 = pad_lim(lim2)
if diff(lim2) < 1e-3
    lim2 = lim2 + [-1 1];
else
    lim2 = lim2 + diff(lim2)*[-0.05 0.05];
end
end

function v = pick_field(sol, names)
% 从 struct / table / timetable 里按候选名字提取字段
v = [];

if isstruct(sol)
    for k = 1:numel(names)
        if isfield(sol, names{k})
            v = sol.(names{k});
            return;
        end
    end
end

if istable(sol) || istimetable(sol)
    vars = sol.Properties.VariableNames;
    for k = 1:numel(names)
        if any(strcmp(vars, names{k}))
            v = sol.(names{k});
            return;
        end
    end
end

error('plot_trajectory_in_regions:fieldMissing', ...
    'sol 中找不到字段/变量：%s', strjoin(names, ', '));
end

function x0p = get_x0_projected(opt, S)
% 返回 1x3 的投影点 [Ebat, Ehv, Pgrid]
% 优先：opt.x0；否则：S.WDDBG.params.x0；否则：box中点；最后兜底 0
x0 = [];

if isfield(opt,'x0') && ~isempty(opt.x0)
    x0 = opt.x0(:);
end

if isempty(x0)
    if isfield(S,'WDDBG') && isfield(S.WDDBG,'params') && isfield(S.WDDBG.params,'x0')
        x0 = S.WDDBG.params.x0(:);
    end
end

% 取 box
Ebat_box = []; Eh_box = []; Pgrid_box = [];
if isfield(S,'WDDBG') && isfield(S.WDDBG,'params')
    P = S.WDDBG.params;
    if isfield(P,'Ebat_box'),  Ebat_box  = P.Ebat_box;  end
    if isfield(P,'Eh_box'),    Eh_box    = P.Eh_box;    end
    if isfield(P,'Pgrid_box'), Pgrid_box = P.Pgrid_box; end
end

% 兜底：box 中点
if isempty(x0)
    if ~isempty(Ebat_box) && ~isempty(Eh_box) && ~isempty(Pgrid_box)
        x0 = [mean(Ebat_box); mean(Eh_box); mean(Pgrid_box)];
    else
        x0 = [0;0;0];
    end
end

% 只取前三维
if numel(x0) < 3
    x0 = [x0(:); zeros(3-numel(x0),1)];
else
    x0 = x0(1:3);
end

% 投影到 box（若 box 缺失则不投影）
x0p = x0(:);

if ~isempty(Ebat_box) && numel(Ebat_box)==2
    x0p(1) = clip(x0p(1), Ebat_box(1), Ebat_box(2));
end
if ~isempty(Eh_box) && numel(Eh_box)==2
    x0p(2) = clip(x0p(2), Eh_box(1), Eh_box(2));
end
if ~isempty(Pgrid_box) && numel(Pgrid_box)==2
    x0p(3) = clip(x0p(3), Pgrid_box(1), Pgrid_box(2));
end

x0p = x0p(:).';
end

function y = clip(x, lo, hi)
y = min(max(x, lo), hi);
end

function [inside, err, method] = in_hull_convexcombo(V, x, tol)
% 判断 x 是否在 V 的凸包内（凸组合可行性）
% 返回：
%  inside: true/false
%  err   : 近似残差（若无法求解返回 NaN）
%  method: 使用的方法 'linprog' / 'lsqlin' / ''
%
% 依赖：Optimization Toolbox（linprog 或 lsqlin 任一可用）
inside = false;
err = NaN;
method = '';

m = size(V,1);
if m < 4, return; end

Aeq = [ones(1,m); V'];
beq = [1; x(:)];
lb  = zeros(m,1);

% 优先 linprog：找一个满足 Aeq*lam=beq, lam>=0 的可行解
if exist('linprog','file') == 2
    method = 'linprog';
    f = zeros(m,1);
    opts = optimoptions('linprog','Display','off');
    try
        lam = linprog(f, [], [], Aeq, beq, lb, [], opts);
        if ~isempty(lam)
            xhat = (V' * lam).';
            err = norm(xhat - x, 2);
            inside = (err <= tol);
            return;
        end
    catch
        % fallthrough
    end
end

% 次选 lsqlin：最小二乘满足等式+非负
if exist('lsqlin','file') == 2
    method = 'lsqlin';
    opts = optimoptions('lsqlin','Display','off');
    try
        lam = lsqlin(eye(m), zeros(m,1), [], [], Aeq, beq, lb, [], [], opts);
        if ~isempty(lam)
            xhat = (V' * lam).';
            err = norm(xhat - x, 2);
            inside = (err <= tol);
            return;
        end
    catch
        % fallthrough
    end
end

method = '';  % 无工具箱/无法求解
end