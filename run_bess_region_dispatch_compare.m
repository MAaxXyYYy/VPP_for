function R = run_bess_region_dispatch_compare(user_opt)
% run_bess_region_dispatch_compare
% ------------------------------------------------------------
% 正式版：对不同储能配置 k_bat
%   1) 先重构运行域（生成新的 .mat / .csv）
%   2) 再调用调度代码
%   3) 输出综合表格与两张核心算例图
%
% 图1：不同储能配置下的成本分量对比
% 图2：储能能量轨迹与成本指标
%
% 需要：
%   - WDRO_FOR.m
%   - MRO_dispatch.m
%
% 前提：
%   WDRO_FOR 已支持：
%       user_opt.Ebat_box / Pch_max / Pdis_max
%
% 用法：
%   R = run_bess_region_dispatch_compare();
%   R = run_bess_region_dispatch_compare(struct('k_list',[0.5 0.75 1 1.25 1.5]));

if nargin < 1, user_opt = struct(); end

%% ======================== 0) 基本设置 ========================
k_list      = get_opt_local(user_opt,'k_list',[0.5 0.75 1.0 1.25 1.5]);
save_prefix = get_opt_local(user_opt,'save_prefix','cmp_bess_region_dispatch');

% 基准参考 mat（用于读取基准参数）
base_mat_ref = get_opt_local(user_opt,'base_mat_ref','WDRO_FOR.mat');

% 调度统一参数
dispatch_solver = get_opt_local(user_opt,'solver','gurobi');
Hwin            = get_opt_local(user_opt,'Hwin',12);
beta_tail       = get_opt_local(user_opt,'beta_tail',0.5);
c_deg           = get_opt_local(user_opt,'c_deg',0.15);
use_Ft_stage1   = get_opt_local(user_opt,'use_Ft_stage1',true);
use_Ft_stage2   = get_opt_local(user_opt,'use_Ft_stage2',true);

show_region_plot   = get_opt_local(user_opt,'show_region_plot',false);
show_dispatch_plot = get_opt_local(user_opt,'show_dispatch_plot',false);

% 基准初始状态
base_x0 = get_opt_local(user_opt,'x0',[5000;25000;0]);
base_x0 = base_x0(:);

% 运行域生成选项（除了储能参数外，其余参数沿用）
region_common = get_opt_local(user_opt,'region_common',struct());

%% ======================== 1) 读取基准参数 ========================
if exist(base_mat_ref,'file') == 2
    S0 = load(base_mat_ref);
    assert(isfield(S0,'WDDBG') && isfield(S0.WDDBG,'params'), ...
        '基准 mat 文件必须包含 WDDBG.params');
    P0 = S0.WDDBG.params;

    base_Ebat_box = P0.Ebat_box(:).';
    base_Pch_max  = P0.Pch_max;
    base_Pdis_max = P0.Pdis_max;
    dt0           = P0.dt;
else
    warning('未找到 %s，采用 WDRO_FOR 中的默认储能参数。', base_mat_ref);
    base_Ebat_box = [500 20000];
    base_Pch_max  = 5000;
    base_Pdis_max = 5000;
    dt0           = 1.0;
end

% 保持相同初始 SOC 比例
soc0 = (base_x0(1) - base_Ebat_box(1)) / max(1e-9, (base_Ebat_box(2)-base_Ebat_box(1)));
soc0 = min(max(soc0,0),1);

nk = numel(k_list);

% 运行域函数所在目录（导出的文件会保存到它自己的目录）
region_fun_path = fileparts(which('WDRO_FOR'));
if isempty(region_fun_path)
    region_fun_path = pwd;
end

%% ======================== 2) 结果容器 ========================
sol_cell   = cell(nk,1);
regioninfo = cell(nk,1);

Scale       = nan(nk,1);
EbatMax     = nan(nk,1);
PchMax      = nan(nk,1);
PdisMax     = nan(nk,1);
Ebat0       = nan(nk,1);

RegionTime  = nan(nk,1);
MeanVertex  = nan(nk,1);
MeanPlane   = nan(nk,1);

CostOp          = nan(nk,1);
CostBuy         = nan(nk,1);
RevSell         = nan(nk,1);
RevEV           = nan(nk,1);
CostDeg         = nan(nk,1);
CostCurt        = nan(nk,1);
PeakImport      = nan(nk,1);
CurtEnergy      = nan(nk,1);
DispTime        = nan(nk,1);
ChargeEnergy    = nan(nk,1);
DischargeEnergy = nan(nk,1);

fprintf('\n================ BESS Region + Dispatch Comparison ================\n');

%% ======================== 3) 循环：重构运行域 + 调度 ========================
for i = 1:nk
    k = k_list(i);

    % ---- 新储能参数 ----
    new_Ebat_box = k * base_Ebat_box;
    new_Pch_max  = k * base_Pch_max;
    new_Pdis_max = k * base_Pdis_max;

    x0_i = base_x0;
    x0_i(1) = new_Ebat_box(1) + soc0 * (new_Ebat_box(2)-new_Ebat_box(1));

    tag = sprintf('b%03d', round(100*k));
    mat_name = sprintf('WDRO_FOR_%s.mat', tag);
    csv_name = sprintf('WDRO_FOR_%s.csv', tag);

    mat_path = fullfile(region_fun_path, mat_name);
    csv_path = fullfile(region_fun_path, csv_name);

    fprintf('\n[%d/%d] k_bat = %.2f | E=[%.1f, %.1f] | Pch=%.1f | Pdis=%.1f\n', ...
        i, nk, k, new_Ebat_box(1), new_Ebat_box(2), new_Pch_max, new_Pdis_max);

    % ==================== 3.1 重构运行域 ====================
    opt_region = region_common;
    opt_region.Ebat_box = new_Ebat_box;
    opt_region.Pch_max  = new_Pch_max;
    opt_region.Pdis_max = new_Pdis_max;
    opt_region.mat_name = mat_name;
    opt_region.csv_name = csv_name;
    opt_region.do_plot  = show_region_plot;

    WDRO_FOR(opt_region);

    % 读取新运行域结果
    Sreg = load(mat_path,'WDDBG','Vcell','planes');
    WDDBG  = Sreg.WDDBG;
    Vcell  = Sreg.Vcell;
    planes = Sreg.planes;

    regioninfo{i} = WDDBG;

    vnum = cellfun(@(V) size(V,1), Vcell(1:end-1));
    pnum = zeros(numel(planes)-1,1);
    for tt = 1:numel(planes)-1
        if isempty(planes{tt})
            pnum(tt) = 0;
        else
            pnum(tt) = size(planes{tt},1);
        end
    end

    % ==================== 3.2 调度 ====================
    opt_disp = struct();
    opt_disp.param_file      = mat_path;
    opt_disp.csv             = csv_path;
    opt_disp.x0              = x0_i;
    opt_disp.solver          = dispatch_solver;
    opt_disp.Hwin            = Hwin;
    opt_disp.beta_tail       = beta_tail;
    opt_disp.c_deg           = c_deg;
    opt_disp.use_Ft_stage1   = use_Ft_stage1;
    opt_disp.use_Ft_stage2   = use_Ft_stage2;
    opt_disp.noplot          = ~show_dispatch_plot;

    sol = MRO_dispatch(opt_disp);
    sol_cell{i} = sol;

    % ==================== 3.3 记录指标 ====================
    Scale(i)      = k;
    EbatMax(i)    = new_Ebat_box(2);
    PchMax(i)     = new_Pch_max;
    PdisMax(i)    = new_Pdis_max;
    Ebat0(i)      = x0_i(1);

    RegionTime(i) = WDDBG.time_total_all;
    MeanVertex(i) = mean(vnum);
    MeanPlane(i)  = mean(pnum);

    CostOp(i)          = sol.cost_op;
    CostBuy(i)         = sol.cost_buy;
    RevSell(i)         = sol.rev_sell;
    RevEV(i)           = sol.rev_ev;
    CostDeg(i)         = sol.cost_deg;
    CostCurt(i)        = sol.cost_curt;
    PeakImport(i)      = max(sol.Pimp);
    CurtEnergy(i)      = sum(sol.Pcpv(:) + sol.Pcwt(:)) * dt0;
    DispTime(i)        = sum(sol.solver_time);
    ChargeEnergy(i)    = sum(sol.Pch(:))  * dt0;
    DischargeEnergy(i) = sum(sol.Pdis(:)) * dt0;
end

%% ======================== 4) 汇总表 ========================
T = table(Scale,EbatMax,PchMax,PdisMax,Ebat0, ...
          RegionTime,MeanVertex,MeanPlane, ...
          CostOp,CostBuy,RevSell,RevEV,CostDeg,CostCurt, ...
          PeakImport,CurtEnergy,DispTime,ChargeEnergy,DischargeEnergy);

R = struct();
R.table      = T;
R.sol_cell   = sol_cell;
R.regioninfo = regioninfo;
R.k_list     = k_list;

disp(' ');
disp(T);

writetable(T, [save_prefix '_summary.csv']);
save([save_prefix '_results.mat'],'R');

%% ======================== 5) 图1：不同储能配置下的成本分量对比 ========================
ms_set_style_local();

fig1 = figure('Name','成本分量对比','Color','w', ...
    'Units','centimeters','Position',[2 2 18.2 8.5], ...
    'Renderer','painters');

ax = axes(fig1); hold(ax,'on'); box(ax,'on'); grid(ax,'on');

Y = [CostBuy, -RevSell, -RevEV, CostDeg, CostCurt];
hb = bar(ax, Scale, Y, 'stacked', 'BarWidth',0.72, 'LineWidth',0.6);

hb(1).FaceColor = [0.0000 0.4470 0.7410];
hb(2).FaceColor = [0.8500 0.3250 0.0980];
hb(3).FaceColor = [0.4660 0.6740 0.1880];
hb(4).FaceColor = [0.4940 0.1840 0.5560];
hb(5).FaceColor = [0.9290 0.6940 0.1250];

xlabel(ax,'储能配置系数 k_{bat}','Interpreter','tex');
ylabel(ax,'成本分量 / 元');
title(ax,'不同储能配置下的成本分量对比','FontWeight','bold');
legend(ax, {'购电成本','售电收益(-)','EV收益(-)', ...
            '电池退化成本','弃电惩罚'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off');
ax.TickDir = 'out';

exportgraphics(fig1,[save_prefix '_fig_cost_stack.png'],'Resolution',600);
exportgraphics(fig1,[save_prefix '_fig_cost_stack.pdf'],'ContentType','vector');

%% ======================== 6) 图2：储能能量轨迹与成本指标 ========================
[~, idx_base] = min(abs(Scale-1.0));
idx_show = unique([1, idx_base, nk]);

clr_case = [
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.4660 0.6740 0.1880
];

fig2 = figure('Name','储能能量轨迹与成本指标','Color','w', ...
    'Units','centimeters','Position',[2 2 18.2 9.2], ...
    'Renderer','painters');

tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% (a) 储能能量轨迹
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
for m = 1:numel(idx_show)
    ii = idx_show(m);
    sol = sol_cell{ii};
    plot(ax, 1:numel(sol.Ebat), sol.Ebat, '-', ...
        'LineWidth',1.8, ...
        'Color', clr_case(m,:), ...
        'DisplayName', sprintf('k_{bat}=%.2f', Scale(ii)));
end
xlabel(ax,'时段 t');
ylabel(ax,'储能电量 / kWh');
title(ax,'(a) 储能能量轨迹','FontWeight','normal');
legend(ax,'Location','best','Box','off');
xlim(ax,[1 24]);
xticks(ax,1:3:24);
ax.TickDir = 'out';

% (b) 成本指标
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
plot(ax, Scale, CostOp, '-o', ...
    'LineWidth',1.8, 'MarkerSize',6, ...
    'Color',[0.0000 0.4470 0.7410], 'MarkerFaceColor','w', ...
    'DisplayName','运行成本');
plot(ax, Scale, CostBuy, '-s', ...
    'LineWidth',1.8, 'MarkerSize',6, ...
    'Color',[0.8500 0.3250 0.0980], 'MarkerFaceColor','w', ...
    'DisplayName','购电成本');
plot(ax, Scale, CostDeg, '-d', ...
    'LineWidth',1.8, 'MarkerSize',6, ...
    'Color',[0.4940 0.1840 0.5560], 'MarkerFaceColor','w', ...
    'DisplayName','电池退化成本');
xlabel(ax,'储能配置系数 k_{bat}','Interpreter','tex');
ylabel(ax,'成本 / 元');
title(ax,'(b) 成本指标变化趋势','FontWeight','normal');
legend(ax,'Location','best','Box','off');
xlim(ax,[min(Scale) max(Scale)]);
xticks(ax,Scale);
ax.TickDir = 'out';

title(tl,'储能能量轨迹与成本指标', 'FontWeight','bold');

exportgraphics(fig2,[save_prefix '_fig_traj_cost.png'],'Resolution',600);
exportgraphics(fig2,[save_prefix '_fig_traj_cost.pdf'],'ContentType','vector');

%% ======================== 输出提示 ========================
fprintf('\n结果已保存：\n');
fprintf('  %s\n', [save_prefix '_summary.csv']);
fprintf('  %s\n', [save_prefix '_results.mat']);
fprintf('  %s\n', [save_prefix '_fig_cost_stack.png']);
fprintf('  %s\n', [save_prefix '_fig_cost_stack.pdf']);
fprintf('  %s\n', [save_prefix '_fig_traj_cost.png']);
fprintf('  %s\n', [save_prefix '_fig_traj_cost.pdf']);

end

%% ======================== helpers ========================
function v = get_opt_local(s, name, default)
if isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

function ms_set_style_local()
set(groot,'defaultFigureColor','w');
set(groot,'defaultAxesFontName','Microsoft YaHei');
set(groot,'defaultTextFontName','Microsoft YaHei');
set(groot,'defaultAxesFontSize',10);
set(groot,'defaultTextFontSize',10);
set(groot,'defaultAxesLineWidth',0.9);
set(groot,'defaultLineLineWidth',1.4);
set(groot,'defaultAxesGridAlpha',0.14);
set(groot,'defaultAxesMinorGridAlpha',0.08);
set(groot,'defaultAxesXGrid','on');
set(groot,'defaultAxesYGrid','on');
set(groot,'defaultAxesXMinorGrid','off');
set(groot,'defaultAxesYMinorGrid','off');
set(groot,'defaultAxesBox','on');
set(groot,'defaultTextInterpreter','none');
set(groot,'defaultLegendInterpreter','none');
set(groot,'defaultAxesTickLabelInterpreter','none');
end