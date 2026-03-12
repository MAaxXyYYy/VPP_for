function Results = run_compare_4methods()
% run_compare_4methods
% -------------------------------------------------------------------------
% 同时运行四种方法并进行统一比较：
%   1) ED
%   2) ED-ROLL
%   3) TRO
%   4) MRO
%
% 当前统一比较口径（按你的要求）：
%   主比较指标 CompareCost = cost_op_net
%   即：含期末残值的运行成本，不加入 settle
%
% 说明：
%   1) settle / total / total_net 仅保留用于观察，不参与主比较与排名
%   2) 追踪计划 P_ref 仅用于观察，不作为四方法统一经济性对比口径
%   3) 若你要看“计划执行一致性”，单独看 CostSettle 列即可
% -------------------------------------------------------------------------

clc;

%% ======================== 0) 全局统一设置 ========================
cfg = struct();

% ---------- 文件 ----------
cfg.param_file = 'WDRO_FOR.mat';
cfg.csv_file   = 'WDRO_FOR.csv';

% ---------- 求解器 ----------
cfg.solver = 'gurobi';   % 'gurobi' / 'cplex'

% ---------- 初值 ----------
cfg.x0 = [5000; 25000; 0];

% ---------- 滚动窗口 ----------
cfg.Hwin = 12;

% ---------- 是否绘图 ----------
cfg.noplot_each = true;   % 单个方法内部图是否关闭
cfg.plot_compare = true;  % 是否画综合对比图

% ---------- 价格 ----------
p_valley = 0.35; p_flat = 0.65; p_peak = 1.05; p_spike = 1.30;
cfg.c_buy  = [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
              p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)];
cfg.c_sell = 0.30 * ones(size(cfg.c_buy));
cfg.c_cpv  = 10.0;
cfg.c_cwt  = 10.0;
cfg.c_deg  = 0.17;
cfg.c_peak = 0.00;

% 统一调 EV 收益的地方：建议 0.35~0.45 之间试
cfg.c_ev   = 0.40;

% ---------- terminal value ----------
cfg.pi_end = 0.8 * max(cfg.c_buy);

% ---------- settlement 指标 ----------
% 保留观察，但不参与主比较
cfg.price_real_penalty = 1.20;

% ---------- 是否统一使用 Ft ----------
cfg.ED_use_Ft      = false;
cfg.EDROLL_use_Ft  = false;
cfg.TRO_use_Ft_S1  = false;
cfg.TRO_use_Ft_S2  = false;
cfg.MRO_use_Ft_S1  = true;
cfg.MRO_use_Ft_S2  = true;

% ---------- HVAC / EV penalties ----------
cfg.hvac_track_on      = true;
cfg.hvac_tv_on         = true;
cfg.hvac_margin_on     = false;
cfg.hvac_delta         = 200;
cfg.hvac_lambda_track  = 0.08;
cfg.hvac_lambda_margin = 0.01;
cfg.hvac_lambda_tv     = 0.03;
cfg.hvac_m_dn          = 5;
cfg.hvac_m_up          = 5;

cfg.ev_tv_on           = true;
cfg.ev_lambda_tv       = 0.01;

% ---------- TRO 参数 ----------
cfg.tro_S      = 30;
cfg.tro_seed   = 1;
cfg.tro_obj    = 'worst';
cfg.tro_sigma  = 0.15;

cfg.tro2_S      = 20;
cfg.tro2_seed   = 11;
cfg.tro2_obj    = 'worst';
cfg.tro2_sigma  = 0.05;
cfg.tro2_use_Xi = true;

% ---------- MRO debug ----------
cfg.ft_debug = false;

% ---------- ED open-loop execute ----------
cfg.ed_execute_on_actual = true;
cfg.ed_actual_saturate   = true;

% ---------- 可选：实际数据 ----------
cfg.use_custom_actual = false;
cfg.W_actual = [];

%% ======================== 1) 组织统一 opt ========================
opt_base = struct();

opt_base.param_file = cfg.param_file;
opt_base.csv        = cfg.csv_file;
opt_base.solver     = cfg.solver;
opt_base.Hwin       = cfg.Hwin;
opt_base.x0         = cfg.x0;
opt_base.noplot     = cfg.noplot_each;

opt_base.c_buy   = cfg.c_buy;
opt_base.c_sell  = cfg.c_sell;
opt_base.c_cpv   = cfg.c_cpv;
opt_base.c_cwt   = cfg.c_cwt;
opt_base.c_deg   = cfg.c_deg;
opt_base.c_peak  = cfg.c_peak;
opt_base.c_ev    = cfg.c_ev;
opt_base.pi_end  = cfg.pi_end;

opt_base.price_real_penalty = cfg.price_real_penalty;

% HVAC / EV
opt_base.hvac_track_on      = cfg.hvac_track_on;
opt_base.hvac_tv_on         = cfg.hvac_tv_on;
opt_base.hvac_margin_on     = cfg.hvac_margin_on;
opt_base.hvac_delta         = cfg.hvac_delta;
opt_base.hvac_lambda_track  = cfg.hvac_lambda_track;
opt_base.hvac_lambda_margin = cfg.hvac_lambda_margin;
opt_base.hvac_lambda_tv     = cfg.hvac_lambda_tv;
opt_base.hvac_m_dn          = cfg.hvac_m_dn;
opt_base.hvac_m_up          = cfg.hvac_m_up;

opt_base.ev_tv_on           = cfg.ev_tv_on;
opt_base.ev_lambda_tv       = cfg.ev_lambda_tv;

% ED-specific
opt_base.ed_execute_on_actual = cfg.ed_execute_on_actual;
opt_base.ed_actual_saturate   = cfg.ed_actual_saturate;

if cfg.use_custom_actual
    opt_base.W_actual = cfg.W_actual;
end

%% ======================== 2) 分别运行四方法 ========================
Results = struct();
Results.cfg = cfg;

% ---------- ED ----------
fprintf('\n============================================================\n');
fprintf('Running ED ...\n');
fprintf('============================================================\n');
opt_ed = opt_base;
opt_ed.ed_use_Ft = cfg.ED_use_Ft;

t0 = tic;
sol_ED = vpp_dispatch_ED(opt_ed);
Results.ED.wall_time = toc(t0);
Results.ED.sol = sol_ED;

% ---------- ED-ROLL ----------
fprintf('\n============================================================\n');
fprintf('Running ED-ROLL ...\n');
fprintf('============================================================\n');
opt_edr = opt_base;
opt_edr.edroll_use_Ft = cfg.EDROLL_use_Ft;

t0 = tic;
sol_EDR = vpp_dispatch_ED_roll(opt_edr);
Results.ED_ROLL.wall_time = toc(t0);
Results.ED_ROLL.sol = sol_EDR;

% ---------- TRO ----------
fprintf('\n============================================================\n');
fprintf('Running TRO ...\n');
fprintf('============================================================\n');
opt_tro = opt_base;
opt_tro.tro_S      = cfg.tro_S;
opt_tro.tro_seed   = cfg.tro_seed;
opt_tro.tro_obj    = cfg.tro_obj;
opt_tro.tro_sigma  = cfg.tro_sigma;

opt_tro.tro2_S      = cfg.tro2_S;
opt_tro.tro2_seed   = cfg.tro2_seed;
opt_tro.tro2_obj    = cfg.tro2_obj;
opt_tro.tro2_sigma  = cfg.tro2_sigma;
opt_tro.tro2_use_Xi = cfg.tro2_use_Xi;

opt_tro.tro_use_Ft_stage1 = cfg.TRO_use_Ft_S1;
opt_tro.tro_use_Ft_stage2 = cfg.TRO_use_Ft_S2;

t0 = tic;
sol_TRO = vpp_dispatch_TRO(opt_tro);
Results.TRO.wall_time = toc(t0);
Results.TRO.sol = sol_TRO;

% ---------- MRO ----------
fprintf('\n============================================================\n');
fprintf('Running MRO ...\n');
fprintf('============================================================\n');
opt_mro = opt_base;
opt_mro.use_Ft_stage1 = cfg.MRO_use_Ft_S1;
opt_mro.use_Ft_stage2 = cfg.MRO_use_Ft_S2;
opt_mro.ft_debug      = cfg.ft_debug;

t0 = tic;
sol_MRO = vpp_dispatch_roll(opt_mro);
Results.MRO.wall_time = toc(t0);
Results.MRO.sol = sol_MRO;

%% ======================== 3) 汇总表 ========================
names = {'ED'; 'ED_ROLL'; 'TRO'; 'MRO'};
Sols  = {sol_ED; sol_EDR; sol_TRO; sol_MRO};
Walls = [Results.ED.wall_time; Results.ED_ROLL.wall_time; Results.TRO.wall_time; Results.MRO.wall_time];

Method        = strings(4,1);
CompareCost   = nan(4,1);

CostOp        = nan(4,1);
CostOpNet     = nan(4,1);
CostBuy       = nan(4,1);
RevSell       = nan(4,1);
RevEV         = nan(4,1);
CostCurt      = nan(4,1);
CostDeg       = nan(4,1);
CostPeak      = nan(4,1);

SalvageValue  = nan(4,1);
EbatEnd       = nan(4,1);

CostSettle    = nan(4,1);   % 仅观察
CostTotal     = nan(4,1);   % 仅观察
CostTotalNet  = nan(4,1);   % 仅观察

WallTime      = Walls;
SolverMean    = nan(4,1);
SolverSum     = nan(4,1);
PgridMax      = nan(4,1);
PgridMean     = nan(4,1);
EbatMin       = nan(4,1);
EbatMax       = nan(4,1);

for i = 1:4
    sol = Sols{i};
    Method(i) = names{i};

    CostOp(i)       = get_field_or(sol, 'cost_op', get_field_or(sol,'cost',nan));
    CostOpNet(i)    = get_field_or(sol, 'cost_op_net', CostOp(i));
    CostBuy(i)      = get_field_or(sol, 'cost_buy', nan);
    RevSell(i)      = get_field_or(sol, 'rev_sell', nan);
    RevEV(i)        = get_field_or(sol, 'rev_ev', nan);
    CostCurt(i)     = get_field_or(sol, 'cost_curt', nan);
    CostDeg(i)      = get_field_or(sol, 'cost_deg', nan);
    CostPeak(i)     = get_field_or(sol, 'cost_peak', nan);

    SalvageValue(i) = get_field_or(sol, 'salvage_value', nan);
    EbatEnd(i)      = get_field_or(sol, 'Ebat_end', nan);

    % 这些只保留观察，不参与 CompareCost
    CostSettle(i)   = get_field_or(sol,'cost_settle', 0);
    CostTotal(i)    = get_field_or(sol,'cost_total', CostOp(i));
    CostTotalNet(i) = get_field_or(sol,'cost_total_net', CostOpNet(i));

    % ---------- 主比较口径：不加 settle ----------
    CompareCost(i) = CostOpNet(i);

    if isfield(sol,'solver_time') && ~isempty(sol.solver_time)
        vv = sol.solver_time(isfinite(sol.solver_time));
        if ~isempty(vv)
            SolverMean(i) = mean(vv);
            SolverSum(i)  = sum(vv);
        end
    end

    % 对 ED 这种 one-shot 没有 solver_time 的情况，用 wall_time 代替
    if ~isfinite(SolverMean(i)) || ~isfinite(SolverSum(i))
        SolverMean(i) = WallTime(i);
        SolverSum(i)  = WallTime(i);
    end

    if isfield(sol,'Pgrid') && ~isempty(sol.Pgrid)
        PgridMax(i)  = max(sol.Pgrid);
        PgridMean(i) = mean(sol.Pgrid);
    end

    if isfield(sol,'Ebat') && ~isempty(sol.Ebat)
        EbatMin(i) = min(sol.Ebat);
        EbatMax(i) = max(sol.Ebat);
    end
end

SummaryTable = table(Method, CompareCost, ...
                     CostOp, CostOpNet, ...
                     CostBuy, RevSell, RevEV, CostCurt, CostDeg, CostPeak, ...
                     SalvageValue, EbatEnd, ...
                     CostSettle, CostTotal, CostTotalNet, ...
                     WallTime, SolverMean, SolverSum, ...
                     PgridMax, PgridMean, EbatMin, EbatMax);

Results.SummaryTable = SummaryTable;

fprintf('\n==================== Summary Table ====================\n');
disp(SummaryTable);

%% ======================== 4) 打印简明结论 ========================
fprintf('\n==================== Quick Comparison ====================\n');
fprintf('Main metric = COST_OP_NET  (不含 settle，仅含期末残值)\n');
for i = 1:4
    fprintf(['%-8s | Compare=%.3f | CostOp=%.3f | CostOpNet=%.3f | ' ...
             'Settle(obs)=%.3f | TotalNet(obs)=%.3f | Wall=%.3fs | SolverSum=%.3fs\n'], ...
        Method(i), CompareCost(i), CostOp(i), CostOpNet(i), ...
        CostSettle(i), CostTotalNet(i), WallTime(i), SolverSum(i));
end

[best_val, best_idx] = min(CompareCost);
fprintf('\nBest by CompareCost (cost_op_net): %s  (%.3f)\n', Method(best_idx), best_val);

%% ======================== 5) 综合绘图 ========================
if cfg.plot_compare
    plot_compare_costs(SummaryTable);
    plot_compare_pgrid(Sols, names);
    plot_compare_ebat(Sols, names);
end

end


%% ========================================================================
function v = get_field_or(s, name, default)
if isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

%% ========================================================================
function plot_compare_costs(T)
figure('Name','4-method cost comparison','Position',[120 120 980 430]);

bar(categorical(cellstr(T.Method)), T.CompareCost);
grid on; box on;
ylabel('Cost(op, net)');
title('4-method Comparison by Cost(op, net)');

for i = 1:height(T)
    text(i, T.CompareCost(i), sprintf('%.1f', T.CompareCost(i)), ...
        'HorizontalAlignment','center', 'VerticalAlignment','bottom');
end
end

%% ========================================================================
function plot_compare_pgrid(Sols, names)
figure('Name','4-method Pgrid comparison','Position',[140 140 980 420]);
hold on; box on; grid on;

for i = 1:numel(Sols)
    sol = Sols{i};
    if isfield(sol,'Pgrid') && ~isempty(sol.Pgrid)
        plot(sol.Pgrid, 'LineWidth', 1.4, 'DisplayName', names{i});
    end
end

xlabel('t');
ylabel('Pgrid');
title('Pgrid comparison');
legend('Location','best');
end

%% ========================================================================
function plot_compare_ebat(Sols, names)
figure('Name','4-method Ebat comparison','Position',[160 160 980 420]);
hold on; box on; grid on;

for i = 1:numel(Sols)
    sol = Sols{i};
    if isfield(sol,'Ebat') && ~isempty(sol.Ebat)
        plot(sol.Ebat, 'LineWidth', 1.4, 'DisplayName', names{i});
    end
end

xlabel('t');
ylabel('Ebat');
title('Battery energy comparison');
legend('Location','best');
end