function R = run_resource_config_dispatch_compare(user_opt)
% run_resource_config_dispatch_compare
% ------------------------------------------------------------
% 多资源协同补充算例（MRO 固定）：
%   1) 重构运行域
%   2) 调用 MRO 调度
%   3) 输出成本分量图 + 状态轨迹图 + 功率轨迹图
%
% 根源修改：
%   - 去掉弱/强储能场景（储能敏感性已在前文单独完成）
%   - 固定 k_bat = 1，仅考察“负荷柔性 + 可再生 + 协同”影响
%   - 场景精简为 4 个：基准 / 单资源柔性增强 / 可再生增强 / 高协同
%   - 状态图展示 4 个场景；功率图仅展示 3 个场景，避免过乱
%   - 统一采用更稳的线型与线宽，不再使用点线 ':'
%
% 依赖：
%   - WDRO_FOR.m
%   - MRO_dispatch.m
%
% 用法：
%   R = run_resource_config_dispatch_compare();
%   R = run_resource_config_dispatch_compare(struct('flex_mode','hvac'));
%   R = run_resource_config_dispatch_compare(struct('flex_mode','ev'));

if nargin < 1, user_opt = struct(); end

%% ======================== 0) 基本设置 ========================
save_prefix  = get_opt_local(user_opt,'save_prefix','cmp_resource_synergy');
base_mat_ref = get_opt_local(user_opt,'base_mat_ref','WDRO_FOR.mat');

dispatch_solver = get_opt_local(user_opt,'solver','gurobi');
Hwin            = get_opt_local(user_opt,'Hwin',12);
beta_tail       = get_opt_local(user_opt,'beta_tail',0.5);
c_deg           = get_opt_local(user_opt,'c_deg',0.15);
use_Ft_stage1   = get_opt_local(user_opt,'use_Ft_stage1',true);
use_Ft_stage2   = get_opt_local(user_opt,'use_Ft_stage2',true);

show_region_plot   = get_opt_local(user_opt,'show_region_plot',false);
show_dispatch_plot = get_opt_local(user_opt,'show_dispatch_plot',false);

base_x0 = get_opt_local(user_opt,'x0',[5000;25000;0]);
base_x0 = base_x0(:);

region_common = get_opt_local(user_opt,'region_common',struct());

% 单资源柔性增强类型：'hvac' 或 'ev'
flex_mode = lower(string(get_opt_local(user_opt,'flex_mode','hvac')));

%% ======================== 1) 默认场景 ========================
case_defs = default_case_defs_local(flex_mode);
nc = numel(case_defs);


%% ======================== 2) 读取基准参数 ========================
if exist(base_mat_ref,'file') == 2
    S0 = load(base_mat_ref);
    assert(isfield(S0,'WDDBG') && isfield(S0.WDDBG,'params'), ...
        '基准 mat 文件必须包含 WDDBG.params');
    P0 = S0.WDDBG.params;

    base_Ebat_box = P0.Ebat_box(:).';
    base_Eh_box   = P0.Eh_box(:).';
else
    warning('未找到 %s，采用默认基准边界。', base_mat_ref);
    base_Ebat_box = [500 20000];
    base_Eh_box   = [0 40000];
end

soc_b0 = (base_x0(1) - base_Ebat_box(1)) / max(1e-9, diff(base_Ebat_box));
soc_b0 = min(max(soc_b0,0),1);

soc_h0 = (base_x0(2) - base_Eh_box(1)) / max(1e-9, diff(base_Eh_box));
soc_h0 = min(max(soc_h0,0),1);

region_fun_path = fileparts(which('WDRO_FOR'));
if isempty(region_fun_path)
    region_fun_path = pwd;
end

%% ======================== 3) 结果容器 ========================
sol_cell   = cell(nc,1);
regioninfo = cell(nc,1);

CaseID       = strings(nc,1);
CaseName     = strings(nc,1);
CaseShort    = strings(nc,1);

Kbat   = nan(nc,1);
Khvac  = nan(nc,1);
Kev    = nan(nc,1);
Kres   = nan(nc,1);

CostOp            = nan(nc,1);
CostBuy           = nan(nc,1);
RevSell           = nan(nc,1);
RevEV             = nan(nc,1);
CostDeg           = nan(nc,1);
CostCurt          = nan(nc,1);
PeakImport        = nan(nc,1);
CurtEnergy        = nan(nc,1);
GridImportEnergy  = nan(nc,1);   
ChargeEnergy      = nan(nc,1);
DischargeEnergy   = nan(nc,1);

fprintf('\n================ Multi-Resource Synergy Supplementary Cases ================\n');

%% ======================== 4) 循环：运行域 + 调度 ========================
for i = 1:nc
    cc = case_defs(i);

    CaseID(i)    = string(cc.tag);
    CaseName(i)  = string(cc.name);
    CaseShort(i) = string(cc.short);

    Kbat(i)  = cc.k_bat;
    Khvac(i) = cc.k_hvac;
    Kev(i)   = cc.k_ev;
    Kres(i)  = cc.k_res;

    mat_name = sprintf('WDRO_FOR_%s.mat', cc.tag);
    csv_name = sprintf('WDRO_FOR_%s.csv', cc.tag);

    mat_path = fullfile(region_fun_path, mat_name);
    csv_path = fullfile(region_fun_path, csv_name);

    fprintf('\n[%d/%d] %s | k_bat=%.2f, k_hvac=%.2f, k_ev=%.2f, k_res=%.2f\n', ...
        i, nc, cc.name, cc.k_bat, cc.k_hvac, cc.k_ev, cc.k_res);

    % ========== 4.1 运行域 ==========
    opt_region = region_common;
    opt_region.k_bat    = cc.k_bat;
    opt_region.k_hvac   = cc.k_hvac;
    opt_region.k_ev     = cc.k_ev;
    opt_region.k_res    = cc.k_res;
    opt_region.mat_name = mat_name;
    opt_region.csv_name = csv_name;
    opt_region.do_plot  = show_region_plot;

    WDRO_FOR(opt_region);

    Sreg = load(mat_path,'WDDBG');
    P = Sreg.WDDBG.params;
    regioninfo{i} = Sreg.WDDBG;

    % ========== 4.2 初始状态按比例映射 ==========
    x0_i = base_x0;
    x0_i(1) = P.Ebat_box(1) + soc_b0 * (P.Ebat_box(2)-P.Ebat_box(1));
    x0_i(2) = P.Eh_box(1)   + soc_h0 * (P.Eh_box(2)-P.Eh_box(1));
    x0_i(3) = base_x0(3);

    % ========== 4.3 调度 ==========
    opt_disp = struct();
    opt_disp.param_file    = mat_path;
    opt_disp.csv           = csv_path;
    opt_disp.x0            = x0_i;
    opt_disp.solver        = dispatch_solver;
    opt_disp.Hwin          = Hwin;
    opt_disp.beta_tail     = beta_tail;
    opt_disp.c_deg         = c_deg;
    opt_disp.use_Ft_stage1 = use_Ft_stage1;
    opt_disp.use_Ft_stage2 = use_Ft_stage2;
    opt_disp.noplot        = ~show_dispatch_plot;

    sol = MRO_dispatch(opt_disp);
    sol_cell{i} = sol;

    % ========== 4.4 指标 ==========
    CostOp(i)            = sol.cost_op;
CostBuy(i)           = sol.cost_buy;
RevSell(i)           = sol.rev_sell;
RevEV(i)             = sol.rev_ev;
CostDeg(i)           = sol.cost_deg;
CostCurt(i)          = sol.cost_curt;
PeakImport(i)        = max(sol.Pimp);
CurtEnergy(i)        = sum(sol.Pcpv(:) + sol.Pcwt(:)) * P.dt;
GridImportEnergy(i)  = sum(sol.Pimp(:)) * P.dt;   
ChargeEnergy(i)      = sum(sol.Pch(:))  * P.dt;
DischargeEnergy(i)   = sum(sol.Pdis(:)) * P.dt;
end

%% ======================== 5) 汇总表 ========================
T = table(CaseID,CaseName,CaseShort,Kbat,Khvac,Kev,Kres, ...
          CostOp,CostBuy,RevSell,RevEV,CostDeg,CostCurt, ...
          PeakImport,CurtEnergy,GridImportEnergy,ChargeEnergy,DischargeEnergy);

R = struct();
R.table      = T;
R.sol_cell   = sol_cell;
R.regioninfo = regioninfo;
R.case_defs  = case_defs;

disp(' ');
disp(T);

writetable(T, [save_prefix '_summary.csv']);
save([save_prefix '_results.mat'],'R');

%% ======================== 6) 图1：成本分量对比 ========================
ms_set_style_local();

fig1 = figure('Name','成本分量对比','Color','w', ...
    'Units','centimeters','Position',[2 2 19.2 8.2], ...
    'Renderer','painters');

ax = axes(fig1); hold(ax,'on'); box(ax,'on');

x = 1:nc;
Y = [CostBuy, -RevSell, -RevEV, CostDeg, CostCurt];

hb = bar(ax, x, Y, 'stacked', 'BarWidth',0.68, 'LineWidth',0.6);
hb(1).FaceColor = [0.0000 0.4470 0.7410];
hb(2).FaceColor = [0.8500 0.3250 0.0980];
hb(3).FaceColor = [0.4660 0.6740 0.1880];
hb(4).FaceColor = [0.4940 0.1840 0.5560];
hb(5).FaceColor = [0.9290 0.6940 0.1250];

hl = plot(ax, x, CostOp, 'o-k', ...
    'LineWidth',1.25, 'MarkerSize',5.4, ...
    'MarkerFaceColor','k', 'DisplayName','净运行成本');

yline(ax, 0, '-', 'Color',[0.35 0.35 0.35], 'LineWidth',0.8);

ax.XLim = [0.45, nc+0.55];
ax.XTick = x;
ax.XTickLabel = cellstr(CaseShort);
ax.XTickLabelRotation = 20;
ax.TickDir = 'out';
ax.XGrid = 'off';
ax.YGrid = 'on';
ax.GridAlpha = 0.10;
ax.MinorGridAlpha = 0.05;
ax.Layer = 'top';

ylabel(ax,'成本分量 / 元');
title(ax,'不同资源配置场景下的成本分量对比','FontWeight','bold');

legend(ax, [hb(1),hb(2),hb(3),hb(4),hb(5),hl], ...
    {'购电成本','售电收益(-)','EV收益(-)','电池退化成本','弃电惩罚','净运行成本'}, ...
    'Location','northoutside','Orientation','horizontal','NumColumns',3,'Box','off');

exportgraphics(fig1,[save_prefix '_fig_cost_stack.png'],'Resolution',600);
exportgraphics(fig1,[save_prefix '_fig_cost_stack.pdf'],'ContentType','vector');


%% ======================== 7) 图2：关键指标对比（替代轨迹图） ========================
% 这部分不再展示全状态/全功率轨迹，而是展示更适合补充算例的关键指标：
%   (a) 净运行成本
%   (b) 峰值购电
%   (c) 日总购电量

CostOp_Wan           = CostOp / 1e4;             % 元 -> 万元
PeakImport_MW        = PeakImport / 1000;        % kW -> MW
GridImportEnergy_MWh = GridImportEnergy / 1000;  % kWh -> MWh

fig2 = figure('Name','关键指标对比','Color','w', ...
    'Units','centimeters','Position',[2 2 18.5 6.8], ...
    'Renderer','painters');

tl2 = tiledlayout(fig2,1,3,'TileSpacing','compact','Padding','loose');

% ---------- (a) 净运行成本 ----------
ax1 = nexttile(tl2); hold(ax1,'on'); box(ax1,'on');
bar(ax1, 1:nc, CostOp_Wan, 0.62, ...
    'FaceColor',[0.0000 0.4470 0.7410], 'LineWidth',0.6);
yline(ax1,0,'-','Color',[0.35 0.35 0.35],'LineWidth',0.8);

ax1.XTick = 1:nc;
ax1.XTickLabel = cellstr(CaseShort);
ax1.XTickLabelRotation = 18;
ax1.TickDir = 'out';
ax1.XGrid = 'off';
ax1.YGrid = 'on';
ax1.GridAlpha = 0.10;
ax1.MinorGridAlpha = 0.05;
ax1.Layer = 'top';

% 顶部留白
yl = ylim(ax1);
yr = yl(2) - yl(1);
ylim(ax1, [yl(1), yl(2) + 0.14*yr]);

ylabel(ax1,'万元');
title(ax1,'(a) 净运行成本','FontWeight','normal');
add_bar_labels_local(ax1, 1:nc, CostOp_Wan, '%.2f');

% ---------- (b) 峰值购电 ----------
ax2 = nexttile(tl2); hold(ax2,'on'); box(ax2,'on');
bar(ax2, 1:nc, PeakImport_MW, 0.62, ...
    'FaceColor',[0.8500 0.3250 0.0980], 'LineWidth',0.6);

ax2.XTick = 1:nc;
ax2.XTickLabel = cellstr(CaseShort);
ax2.XTickLabelRotation = 18;
ax2.TickDir = 'out';
ax2.XGrid = 'off';
ax2.YGrid = 'on';
ax2.GridAlpha = 0.10;
ax2.MinorGridAlpha = 0.05;
ax2.Layer = 'top';

% 顶部留白
yl = ylim(ax2);
yr = yl(2) - yl(1);
ylim(ax2, [yl(1), yl(2) + 0.14*yr]);

ylabel(ax2,'MW');
title(ax2,'(b) 峰值购电','FontWeight','normal');
add_bar_labels_local(ax2, 1:nc, PeakImport_MW, '%.2f');

% ---------- (c) 日总购电量 ----------
ax3 = nexttile(tl2); hold(ax3,'on'); box(ax3,'on');
bar(ax3, 1:nc, GridImportEnergy_MWh, 0.62, ...
    'FaceColor',[0.4660 0.6740 0.1880], 'LineWidth',0.6);

ax3.XTick = 1:nc;
ax3.XTickLabel = cellstr(CaseShort);
ax3.XTickLabelRotation = 18;
ax3.TickDir = 'out';
ax3.XGrid = 'off';
ax3.YGrid = 'on';
ax3.GridAlpha = 0.10;
ax3.MinorGridAlpha = 0.05;
ax3.Layer = 'top';

% 顶部留白
yl = ylim(ax3);
yr = yl(2) - yl(1);
ylim(ax3, [yl(1), yl(2) + 0.14*yr]);

ylabel(ax3,'MWh');
title(ax3,'(c) 日总购电量','FontWeight','normal');
add_bar_labels_local(ax3, 1:nc, GridImportEnergy_MWh, '%.2f');
%% ======================== 输出提示 ========================
fprintf('\n结果已保存：\n');
fprintf('  %s\n', [save_prefix '_summary.csv']);
fprintf('  %s\n', [save_prefix '_results.mat']);
fprintf('  %s\n', [save_prefix '_fig_cost_stack.png']);
fprintf('  %s\n', [save_prefix '_fig_cost_stack.pdf']);
fprintf('  %s\n', [save_prefix '_fig_key_metrics.png']);
fprintf('  %s\n', [save_prefix '_fig_key_metrics.pdf']);

end

%% ======================== helpers ========================
function defs = default_case_defs_local(flex_mode)
defs = struct([]);

% 1) 基准
defs(1).tag    = 'base';
defs(1).name   = '基准场景';
defs(1).short  = '基准';
defs(1).k_bat  = 1.0;
defs(1).k_hvac = 1.0;
defs(1).k_ev   = 1.0;
defs(1).k_res  = 1.0;

% 2) 单资源柔性增强（HVAC 或 EV 二选一）
if flex_mode == "ev"
    defs(2).tag    = 'strongE';
    defs(2).name   = '强EV灵活性场景';
    defs(2).short  = '强EV';
    defs(2).k_bat  = 1.0;
    defs(2).k_hvac = 1.0;
    defs(2).k_ev   = 1.5;
    defs(2).k_res  = 1.0;
else
    defs(2).tag    = 'strongH';
    defs(2).name   = '强空调柔性场景';
    defs(2).short  = '强空调';
    defs(2).k_bat  = 1.0;
    defs(2).k_hvac = 1.5;
    defs(2).k_ev   = 1.0;
    defs(2).k_res  = 1.0;
end

% 3) 可再生增强
defs(3).tag    = 'highRES';
defs(3).name   = '高可再生场景';
defs(3).short  = '高RES';
defs(3).k_bat  = 1.0;
defs(3).k_hvac = 1.0;
defs(3).k_ev   = 1.0;
defs(3).k_res  = 1.3;

% 4) 高协同
defs(4).tag    = 'highRESflex';
defs(4).name   = '高可再生强协同场景';
defs(4).short  = '高协同';
defs(4).k_bat  = 1.0;
defs(4).k_hvac = 1.25;
defs(4).k_ev   = 1.25;
defs(4).k_res  = 1.3;
end

function v = get_opt_local(s, name, default)
if isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

function ms_set_style_local()
set(groot,'defaultFigureColor','w');

% 字体：优先宋体；若本机无宋体，可手动改为 Microsoft YaHei
set(groot,'defaultAxesFontName','SimSun');
set(groot,'defaultTextFontName','SimSun');

set(groot,'defaultAxesFontSize',10);
set(groot,'defaultTextFontSize',10);
set(groot,'defaultAxesLineWidth',0.9);
set(groot,'defaultLineLineWidth',1.2);

set(groot,'defaultAxesGridAlpha',0.10);
set(groot,'defaultAxesMinorGridAlpha',0.05);

set(groot,'defaultAxesXGrid','off');
set(groot,'defaultAxesYGrid','on');
set(groot,'defaultAxesXMinorGrid','off');
set(groot,'defaultAxesYMinorGrid','off');

set(groot,'defaultAxesBox','on');
set(groot,'defaultTextInterpreter','none');
set(groot,'defaultLegendInterpreter','none');
set(groot,'defaultAxesTickLabelInterpreter','none');
end

function apply_pub_axis_local(ax, T)
ax.TickDir   = 'out';
ax.XGrid     = 'off';
ax.YGrid     = 'on';
ax.GridAlpha = 0.10;
ax.MinorGridAlpha = 0.05;
ax.Layer     = 'top';

ax.XLim = [1 T];
ax.XTick = make_xticks_local(T);
end

function xt = make_xticks_local(T)
if T <= 12
    xt = 1:T;
elseif T <= 24
    xt = unique([1, 4:3:T, T]);
else
    step = max(1, round(T/8));
    xt = unique([1, 1+step:step:T, T]);
end
end

function [clr_case, ls_case, lw_case] = get_case_style_local(n)
base_clr = [
    0.0000 0.4470 0.7410   % 蓝
    0.8500 0.3250 0.0980   % 橙
    0.4660 0.6740 0.1880   % 绿
    0.4940 0.1840 0.5560   % 紫
    0.6350 0.0780 0.1840
    0.3010 0.7450 0.9330
];

% 不再使用点线 ':'，避免缩印后发毛
base_ls = {'-','--','-.','-'};
base_lw = [1.25, 1.25, 1.25, 1.45];

clr_case = zeros(n,3);
ls_case  = cell(n,1);
lw_case  = zeros(n,1);

for i = 1:n
    clr_case(i,:) = base_clr(mod(i-1,size(base_clr,1))+1,:);
    ls_case{i}    = base_ls{mod(i-1,numel(base_ls))+1};
    lw_case(i)    = base_lw(mod(i-1,numel(base_lw))+1);
end
end
function add_bar_labels_local(ax, x, y, fmt)
yl = ylim(ax);
dy = 0.02 * (yl(2) - yl(1));
if dy <= 0
    dy = 0.03;
end

for i = 1:numel(y)
    if y(i) >= 0
        yy = y(i) + dy;
        va = 'bottom';
    else
        yy = y(i) - dy;
        va = 'top';
    end
    text(ax, x(i), yy, sprintf(fmt, y(i)), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment',va, ...
        'FontSize',8.5);
end
end