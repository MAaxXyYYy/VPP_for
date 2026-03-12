function Results = run_mc_compare_4methods(opt)
% run_mc_compare_4methods
% =========================================================================
% 四方法蒙特卡洛外样本比较（ROOT-CLEAN, JOURNAL STYLE, NATIVE ONLY）
%
% 比较对象：
%   1) ED
%   2) ED-ROLL
%   3) TRO
%   4) MRO
%
% 固定比较口径（native only）：
%   - ED / ED-ROLL / TRO : 不带 Ft
%   - MRO                : 带 Ft
%
% 主展示指标（不使用 cost_total，不使用 settle）：
%   - CostOpNetMean / CostOpNetP95
%       = 含期末残值的净运行成本统计
%   - FailRate      : 场景级违约率（某样本任一时段违反真实物理约束则记 1）
%   - ViolRate      : 时段级违约率（所有样本所有时段的违反比例）
%   - OutFtRate     : 运行域越界率（事后统一检验）
%   - SolveFailRate : 求解失败率（未完整求到 N 个时段）
%   - WallTimeMean  : 平均总耗时
%
% 观察项：
%   - CostOpMean / CostOpP95
%   - SalvageMean
%   - EbatEndMean
%
% 说明：
%   1) 本版本固定为 native，不再提供 sameFt；
%   2) 真实物理检验已补充：
%        - 电池状态递推一致性
%        - HVAC 状态递推一致性
%   3) 成本口径强制使用各方法统一输出的 cost_op_net
%
% 依赖：
%   vpp_dispatch_ED.m
%   vpp_dispatch_ED_roll.m
%   vpp_dispatch_TRO.m
%   vpp_dispatch_roll.m
%
% 输出：
%   Results.SummaryTable
%   Results.Raw
%   Results.Config
%   Results.MethodFt
%   Results.W_samples
%
% =========================================================================

%% ======================== 0) Defaults ========================
if nargin < 1
    opt = struct();
end

cfg = struct();

% ---------- files ----------
cfg.param_file = get_opt(opt,'param_file','WDRO_FOR.mat');
cfg.csv_file   = get_opt(opt,'csv','WDRO_FOR.csv');

% ---------- compare mode (fixed) ----------
tmp_mode = get_opt(opt,'compare_mode','native');
assert(strcmpi(tmp_mode,'native'), ...
    '本版本固定为 native：ED/ED-ROLL/TRO 不带 Ft，MRO 带 Ft。');
cfg.compare_mode = 'native';

% ---------- MC ----------
cfg.Nmc      = get_opt(opt,'Nmc',50);
cfg.seed     = get_opt(opt,'seed',20020426);
cfg.mc_mode  = get_opt(opt,'mc_mode','Xi');     % 'Xi' or 'noise'
cfg.mc_sigma = get_opt(opt,'mc_sigma',0.08);    % Xi缺失时的相对扰动强度

% ---------- solver ----------
cfg.solver = get_opt(opt,'solver','gurobi');
cfg.Hwin   = get_opt(opt,'Hwin',12);

% ---------- initial state ----------
cfg.x0 = get_opt(opt,'x0',[5000;25000;0]);

% ---------- per-method plotting ----------
cfg.noplot_each = get_opt(opt,'noplot_each',true);

% ---------- save figures ----------
cfg.save_fig = get_opt(opt,'save_fig',false);
cfg.fig_dir  = get_opt(opt,'fig_dir','fig_mc_compare_4methods_journal');

% ---------- command line progress ----------
cfg.verbose_mc      = get_opt(opt,'verbose_mc',true);
cfg.verbose_every_k = get_opt(opt,'verbose_every_k',1);

% ---------- tolerance ----------
cfg.tol_box   = get_opt(opt,'tol_box',1e-6);
cfg.tol_eq    = get_opt(opt,'tol_eq',1e-4);
cfg.tol_ft    = get_opt(opt,'tol_ft',1e-6);
cfg.tol_solve = get_opt(opt,'tol_solve',1e-9);

% ---------- Prices ----------
p_valley = 0.35; p_flat = 0.65; p_peak = 1.05; p_spike = 1.30;
cfg.c_buy  = get_opt(opt,'c_buy', ...
    [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
     p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)]);
cfg.c_sell = get_opt(opt,'c_sell', 0.30 * ones(size(cfg.c_buy)));
cfg.c_cpv  = get_opt(opt,'c_cpv', 10.0);
cfg.c_cwt  = get_opt(opt,'c_cwt', 10.0);
cfg.c_deg  = get_opt(opt,'c_deg', 0.17);
cfg.c_peak = get_opt(opt,'c_peak', 0.00);
cfg.c_ev   = get_opt(opt,'c_ev',   0.40);

% ---------- terminal value ----------
cfg.pi_end = get_opt(opt,'pi_end', 0.8*max(cfg.c_buy));

% ---------- metric-only settlement price ----------
% 保留给各方法内部计算，但本脚本不将 settle 作为主展示
cfg.price_real_penalty = get_opt(opt,'price_real_penalty',1.20);

% ---------- unified HVAC / EV options ----------
cfg.hvac_track_on      = get_opt(opt,'hvac_track_on',true);
cfg.hvac_tv_on         = get_opt(opt,'hvac_tv_on',true);
cfg.hvac_margin_on     = get_opt(opt,'hvac_margin_on',false);
cfg.hvac_delta         = get_opt(opt,'hvac_delta',200);
cfg.hvac_lambda_track  = get_opt(opt,'hvac_lambda_track',0.08);
cfg.hvac_lambda_margin = get_opt(opt,'hvac_lambda_margin',0.01);
cfg.hvac_lambda_tv     = get_opt(opt,'hvac_lambda_tv',0.03);
cfg.hvac_m_dn          = get_opt(opt,'hvac_m_dn',5);
cfg.hvac_m_up          = get_opt(opt,'hvac_m_up',5);

cfg.ev_tv_on           = get_opt(opt,'ev_tv_on',true);
cfg.ev_lambda_tv       = get_opt(opt,'ev_lambda_tv',0.01);

% ---------- TRO settings ----------
cfg.tro_S      = get_opt(opt,'tro_S',30);
cfg.tro_seed   = get_opt(opt,'tro_seed',1);
cfg.tro_obj    = get_opt(opt,'tro_obj','worst');
cfg.tro_sigma  = get_opt(opt,'tro_sigma',0.15);

cfg.tro2_S      = get_opt(opt,'tro2_S',20);
cfg.tro2_seed   = get_opt(opt,'tro2_seed',11);
cfg.tro2_obj    = get_opt(opt,'tro2_obj','worst');
cfg.tro2_sigma  = get_opt(opt,'tro2_sigma',0.05);
cfg.tro2_use_Xi = get_opt(opt,'tro2_use_Xi',true);

% ---------- MRO debug ----------
cfg.ft_debug = get_opt(opt,'ft_debug',false);

if cfg.save_fig && exist(cfg.fig_dir,'dir')~=7
    mkdir(cfg.fig_dir);
end

%% ======================== 1) Load shared data ========================
assert(exist(cfg.param_file,'file')==2, '未找到参数文件：%s', cfg.param_file);
assert(exist(cfg.csv_file,'file')==2,   '未找到运行域 CSV：%s', cfg.csv_file);

S = load(cfg.param_file);
assert(isfield(S,'WDDBG') && isfield(S.WDDBG,'params') && isfield(S.WDDBG,'w_seq'), ...
    '参数文件 .mat 必须包含 WDDBG.params 和 WDDBG.w_seq');

P = S.WDDBG.params;
W_forecast = S.WDDBG.w_seq;
N = size(W_forecast,2);

% Ft for ex-post checking
[~, FtA, FtB, ft_offset, ~, ~] = readFtCSV_autofix(cfg.csv_file);

%% ======================== 2) Build base opt ========================
opt_base = struct();

opt_base.param_file = cfg.param_file;
opt_base.csv        = cfg.csv_file;
opt_base.solver     = cfg.solver;
opt_base.Hwin       = cfg.Hwin;
opt_base.x0         = cfg.x0(:);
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

%% ======================== 3) Method Ft mode ========================
methodFt.ED      = false;
methodFt.EDROLL  = false;
methodFt.TRO_S1  = false;
methodFt.TRO_S2  = false;
methodFt.MRO_S1  = true;
methodFt.MRO_S2  = true;

%% ======================== 4) Generate MC samples ========================
fprintf('\n============================================================\n');
fprintf('Generating MC actual scenarios ... (Nmc=%d, mode=%s)\n', cfg.Nmc, cfg.mc_mode);
fprintf('============================================================\n');

W_samples = build_mc_actual_samples(S, W_forecast, P.Pev_sta, cfg.Nmc, cfg.seed, cfg.mc_mode, cfg.mc_sigma);

%% ======================== 5) Preallocate ========================
method_names = {'ED','ED_ROLL','TRO','MRO'};
nM = numel(method_names);

Raw = struct();
for i = 1:nM
    mname = method_names{i};

    % 主/观察成本口径
    Raw.(mname).CostOp        = nan(cfg.Nmc,1);   % gross, observation
    Raw.(mname).CostOpNet     = nan(cfg.Nmc,1);   % net with salvage, main
    Raw.(mname).SalvageValue  = nan(cfg.Nmc,1);   % observation
    Raw.(mname).EbatEnd       = nan(cfg.Nmc,1);   % observation

    % 风险与耗时
    Raw.(mname).FailSample    = false(cfg.Nmc,1);
    Raw.(mname).ViolRate      = nan(cfg.Nmc,1);
    Raw.(mname).OutFtRate     = nan(cfg.Nmc,1);
    Raw.(mname).SolveFail     = false(cfg.Nmc,1);
    Raw.(mname).WallTime      = nan(cfg.Nmc,1);
    Raw.(mname).ExecH         = nan(cfg.Nmc,1);
end

%% ======================== 6) MC loop ========================
fprintf('\n============================================================\n');
fprintf('Running MC comparison: NATIVE ONLY\n');
fprintf('Main display metric: COST_OP_NET (with salvage, no settle)\n');
fprintf('============================================================\n');

for k = 1:cfg.Nmc
    W_actual = W_samples(:,:,k);

    if cfg.verbose_mc && (mod(k-1,cfg.verbose_every_k)==0 || k==cfg.Nmc)
        fprintf('\n================ MC sample %d / %d ================\n', k, cfg.Nmc);
    end

    for i = 1:nM
        mname = method_names{i};
        opt_run = build_method_opt(mname, opt_base, W_actual, methodFt, cfg);

        if cfg.verbose_mc && (mod(k-1,cfg.verbose_every_k)==0 || k==cfg.Nmc)
            fprintf('[MC %d/%d] Running %-7s ...\n', k, cfg.Nmc, mname);
        end

        [sol, wall_t, solve_fail, exec_h] = safe_run(mname, opt_run, N, cfg);
        [fail_sample, viol_rate, outft_rate] = assess_solution(sol, W_actual, P, FtA, FtB, ft_offset, cfg.x0(:), exec_h, cfg);
        bundle = extract_cost_bundle(sol, mname, cfg);

        Raw.(mname).CostOp(k)       = bundle.cost_op;
        Raw.(mname).CostOpNet(k)    = bundle.cost_op_net;
        Raw.(mname).SalvageValue(k) = bundle.salvage_value;
        Raw.(mname).EbatEnd(k)      = bundle.Ebat_end;

        Raw.(mname).FailSample(k)   = fail_sample;
        Raw.(mname).ViolRate(k)     = viol_rate;
        Raw.(mname).OutFtRate(k)    = outft_rate;
        Raw.(mname).SolveFail(k)    = solve_fail;
        Raw.(mname).WallTime(k)     = wall_t;
        Raw.(mname).ExecH(k)        = exec_h;

        if cfg.verbose_mc && (mod(k-1,cfg.verbose_every_k)==0 || k==cfg.Nmc)
            fprintf('[MC %d/%d] %-7s done | wall=%.2fs | exec_h=%d | solve_fail=%d | cost_op_net=%.2f\n', ...
                k, cfg.Nmc, mname, wall_t, exec_h, solve_fail, bundle.cost_op_net);
        end
    end
end

%% ======================== 7) Summary table ========================
Method        = strings(nM,1);

% 主展示
CostOpNetMean = nan(nM,1);
CostOpNetP95  = nan(nM,1);

% 观察项
CostOpMean    = nan(nM,1);
CostOpP95     = nan(nM,1);
SalvageMean   = nan(nM,1);
EbatEndMean   = nan(nM,1);

% 风险/耗时
FailRate      = nan(nM,1);
ViolRate      = nan(nM,1);
OutFtRate     = nan(nM,1);
SolveFailRate = nan(nM,1);
WallTimeMean  = nan(nM,1);
ExecHMean     = nan(nM,1);

for i = 1:nM
    mname = method_names{i};
    Method(i) = string(mname);

    CostOpNetMean(i) = mean(Raw.(mname).CostOpNet,'omitnan');
    CostOpNetP95(i)  = prctile_local(Raw.(mname).CostOpNet,95);

    CostOpMean(i)    = mean(Raw.(mname).CostOp,'omitnan');
    CostOpP95(i)     = prctile_local(Raw.(mname).CostOp,95);
    SalvageMean(i)   = mean(Raw.(mname).SalvageValue,'omitnan');
    EbatEndMean(i)   = mean(Raw.(mname).EbatEnd,'omitnan');

    FailRate(i)      = mean(double(Raw.(mname).FailSample),'omitnan');
    ViolRate(i)      = mean(Raw.(mname).ViolRate,'omitnan');
    OutFtRate(i)     = mean(Raw.(mname).OutFtRate,'omitnan');
    SolveFailRate(i) = mean(double(Raw.(mname).SolveFail),'omitnan');
    WallTimeMean(i)  = mean(Raw.(mname).WallTime,'omitnan');
    ExecHMean(i)     = mean(Raw.(mname).ExecH,'omitnan');
end

SummaryTable = table(Method, ...
                     CostOpNetMean, CostOpNetP95, ...
                     CostOpMean, CostOpP95, SalvageMean, EbatEndMean, ...
                     FailRate, ViolRate, OutFtRate, SolveFailRate, ...
                     WallTimeMean, ExecHMean);

fprintf('\n==================== MC Summary Table ====================\n');
disp(SummaryTable);

%% ======================== 8) Journal-style plots ========================
mc_set_journal_style();

FigFiles = struct();
FigFiles.cost = plot_mc_journal_cost(SummaryTable, Raw, method_names, cfg);
FigFiles.risk = plot_mc_journal_risk_runtime(SummaryTable, cfg);

%% ======================== 9) Output ========================
Results = struct();
Results.SummaryTable = SummaryTable;
Results.Raw          = Raw;
Results.Config       = cfg;
Results.MethodFt     = methodFt;
Results.W_samples    = W_samples;
Results.FigFiles     = FigFiles;

end


%% =========================================================================
function opt_run = build_method_opt(method_name, opt_base, W_actual, methodFt, cfg)

opt_run = opt_base;
opt_run.W_actual = W_actual;

switch upper(method_name)
    case 'ED'
        opt_run.ed_use_Ft = methodFt.ED;

    case 'ED_ROLL'
        opt_run.edroll_use_Ft = methodFt.EDROLL;

    case 'TRO'
        opt_run.tro_S      = cfg.tro_S;
        opt_run.tro_seed   = cfg.tro_seed;
        opt_run.tro_obj    = cfg.tro_obj;
        opt_run.tro_sigma  = cfg.tro_sigma;

        opt_run.tro2_S      = cfg.tro2_S;
        opt_run.tro2_seed   = cfg.tro2_seed;
        opt_run.tro2_obj    = cfg.tro2_obj;
        opt_run.tro2_sigma  = cfg.tro2_sigma;
        opt_run.tro2_use_Xi = cfg.tro2_use_Xi;

        opt_run.tro_use_Ft_stage1 = methodFt.TRO_S1;
        opt_run.tro_use_Ft_stage2 = methodFt.TRO_S2;

    case 'MRO'
        opt_run.use_Ft_stage1 = methodFt.MRO_S1;
        opt_run.use_Ft_stage2 = methodFt.MRO_S2;
        opt_run.ft_debug      = cfg.ft_debug;

    otherwise
        error('未知方法名: %s', method_name);
end
end


%% =========================================================================
function bundle = extract_cost_bundle(sol, method_name, cfg)
% 强制净成本口径统一，避免 mixed gross/net comparison

bundle = struct();

bundle.cost_op = get_field_or(sol,'cost_op',get_field_or(sol,'cost',nan));
assert(~isempty(bundle.cost_op) && isscalar(bundle.cost_op) && isfinite(bundle.cost_op), ...
    '[%s] 缺少有效的 cost_op / cost，无法统一成本口径。', method_name);

bundle.cost_op_net = get_field_or(sol,'cost_op_net',nan);
assert(~isempty(bundle.cost_op_net) && isscalar(bundle.cost_op_net) && isfinite(bundle.cost_op_net), ...
    '[%s] 缺少有效的 cost_op_net，无法进行净成本比较。', method_name);

bundle.salvage_value = get_field_or(sol,'salvage_value', bundle.cost_op - bundle.cost_op_net);
if isempty(bundle.salvage_value) || ~isscalar(bundle.salvage_value) || ~isfinite(bundle.salvage_value)
    bundle.salvage_value = bundle.cost_op - bundle.cost_op_net;
end

bundle.Ebat_end = get_field_or(sol,'Ebat_end',nan);
if (isempty(bundle.Ebat_end) || ~isscalar(bundle.Ebat_end) || ~isfinite(bundle.Ebat_end)) ...
        && abs(cfg.pi_end) > eps
    bundle.Ebat_end = bundle.salvage_value / cfg.pi_end;
end
end


%% =========================================================================
function [sol, wall_t, solve_fail, exec_h] = safe_run(method_name, opt, N, cfg)
% 安全运行单个方法，并推断实际执行到的时域长度
% 本版不再默认 ED 一定成功，统一按输出完整性判定

sol = struct();
wall_t = nan;
solve_fail = true;
exec_h = 0;

try
    t0 = tic;
    switch upper(method_name)
        case 'ED'
            sol = vpp_dispatch_ED(opt);
        case 'ED_ROLL'
            sol = vpp_dispatch_ED_roll(opt);
        case 'TRO'
            sol = vpp_dispatch_TRO(opt);
        case 'MRO'
            sol = vpp_dispatch_roll(opt);
        otherwise
            error('未知方法名: %s', method_name);
    end
    wall_t = toc(t0);

    exec_h = infer_exec_horizon(sol, N, cfg);
    solve_fail = ~is_solution_complete(sol, N, exec_h);

catch ME
    warning('[%s] 运行失败: %s', method_name, ME.message);
    sol = struct();
    wall_t = nan;
    solve_fail = true;
    exec_h = 0;
end
end


%% =========================================================================
function exec_h = infer_exec_horizon(sol, N, cfg)
% 从 solver_time 或关键输出长度推断滚动方法实际执行到的时段

exec_h = 0;

if isfield(sol,'solver_time') && ~isempty(sol.solver_time)
    st = sol.solver_time(:);
    idx = find(isfinite(st) & abs(st) > cfg.tol_solve);
    if ~isempty(idx)
        exec_h = idx(end);
    end
end

if exec_h == 0
    key_fields = {'Pgrid','Pimp','Pexp','Pch','Pdis','Phv','Pev','Pcpv','Pcwt','Ebat','Ehv'};
    lens = nan(numel(key_fields),1);
    for i = 1:numel(key_fields)
        if isfield(sol,key_fields{i}) && ~isempty(sol.(key_fields{i}))
            lens(i) = numel(sol.(key_fields{i}));
        end
    end
    lens = lens(isfinite(lens));
    if ~isempty(lens)
        exec_h = min([N; lens(:)]);
    end
end

exec_h = max(0, min(N, exec_h));
end


%% =========================================================================
function tf = is_solution_complete(sol, N, exec_h)
% 统一判定是否完整求解到 N 个时段

tf = false;
if exec_h < N
    return;
end

req = {'Pgrid','Pimp','Pexp','Pch','Pdis','Phv','Pev','Pcpv','Pcwt','Ebat','Ehv'};
for i = 1:numel(req)
    name = req{i};
    if ~isfield(sol,name) || numel(sol.(name)) < N
        return;
    end
    x = sol.(name)(1:N);
    if any(~isfinite(x))
        return;
    end
end

tf = true;
end


%% =========================================================================
function [fail_sample, viol_rate, outft_rate] = assess_solution(sol, W_actual, P, FtA, FtB, ft_offset, x0, exec_h, cfg)
% 统一检验：
%   1) 真实物理约束（含状态递推一致性）
%   2) 事后运行域越界

N = size(W_actual,2);

if exec_h <= 0 || ~isfield(sol,'Pgrid')
    fail_sample = true;
    viol_rate = 1.0;
    outft_rate = 1.0;
    return;
end

viol_t  = false(N,1);
outft_t = false(N,1);

for t = 1:exec_h
    [viol_t(t), outft_t(t)] = check_one_step(sol, t, W_actual(:,t), P, FtA, FtB, ft_offset, x0, cfg);
end

if exec_h < N
    viol_t(exec_h+1:N)  = true;
    outft_t(exec_h+1:N) = true;
end

fail_sample = any(viol_t);
viol_rate   = mean(double(viol_t));
outft_rate  = mean(double(outft_t));
end


%% =========================================================================
function [viol, outft] = check_one_step(sol, t, w_t, P, FtA, FtB, ft_offset, x0, cfg)

viol  = false;
outft = false;

% ---------------- actual data sanitize ----------------
pv  = max(w_t(1),0);
wt  = max(w_t(2),0);
ld  = max(w_t(3),0);
cev = max(w_t(4),0);
h   = w_t(5);
lev = max(w_t(6),0);

lev = min(lev, P.Pev_sta);
cev = max(cev, lev);
ev_ub = min(cev, P.Pev_sta);

% ---------------- required fields ----------------
req = {'Pgrid','Pimp','Pexp','Pch','Pdis','Phv','Pev','Pcpv','Pcwt','Ebat','Ehv'};
for i = 1:numel(req)
    if ~isfield(sol,req{i}) || numel(sol.(req{i})) < t
        viol = true;
        outft = true;
        return;
    end
end

Pgrid = sol.Pgrid(t);
Pimp  = sol.Pimp(t);
Pexp  = sol.Pexp(t);
Pch   = sol.Pch(t);
Pdis  = sol.Pdis(t);
Phv   = sol.Phv(t);
Pev   = sol.Pev(t);
Pcpv  = sol.Pcpv(t);
Pcwt  = sol.Pcwt(t);
Ebat  = sol.Ebat(t);
Ehv   = sol.Ehv(t);

vals = [Pgrid,Pimp,Pexp,Pch,Pdis,Phv,Pev,Pcpv,Pcwt,Ebat,Ehv];
if any(~isfinite(vals))
    viol = true;
    outft = true;
    return;
end

% ---------------- box constraints ----------------
viol = viol || (Ebat < P.Ebat_box(1)-cfg.tol_box) || (Ebat > P.Ebat_box(2)+cfg.tol_box);
viol = viol || (Ehv  < P.Eh_box(1)-cfg.tol_box)   || (Ehv  > P.Eh_box(2)+cfg.tol_box);

viol = viol || (Pch  < -cfg.tol_box) || (Pch  > P.Pch_max + cfg.tol_box);
viol = viol || (Pdis < -cfg.tol_box) || (Pdis > P.Pdis_max + cfg.tol_box);
viol = viol || (Phv  < -cfg.tol_box) || (Phv  > P.Phv_max + cfg.tol_box);

viol = viol || (Pev  < lev - cfg.tol_box) || (Pev > ev_ub + cfg.tol_box);
viol = viol || (Pcpv < -cfg.tol_box) || (Pcpv > P.alpha_pv*pv + cfg.tol_box);
viol = viol || (Pcwt < -cfg.tol_box) || (Pcwt > P.alpha_wt*wt + cfg.tol_box);

viol = viol || (Pgrid < P.Pgrid_box(1)-cfg.tol_box) || (Pgrid > P.Pgrid_box(2)+cfg.tol_box);
viol = viol || (Pimp  < -cfg.tol_box) || (Pimp > P.Pgrid_box(2) + cfg.tol_box);
viol = viol || (Pexp  < -cfg.tol_box) || (Pexp > -P.Pgrid_box(1) + cfg.tol_box);

% ---------------- power balance ----------------
lhs_balance = Pgrid;
rhs_balance = ld + Phv + Pch - Pdis + Pev - (pv - Pcpv) - (wt - Pcwt);
viol = viol || (abs(lhs_balance - rhs_balance) > cfg.tol_eq);

% ---------------- split consistency ----------------
viol = viol || (abs(Pgrid - (Pimp - Pexp)) > cfg.tol_eq);

% ---------------- ramp ----------------
if t == 1
    Pg_prev = x0(3);
else
    Pg_prev = sol.Pgrid(t-1);
end
viol = viol || (abs(Pgrid - Pg_prev) > P.Rgrid + cfg.tol_eq);

% ---------------- dynamic consistency: battery ----------------
if t == 1
    Ebat_prev = x0(1);
    Ehv_prev  = x0(2);
else
    Ebat_prev = sol.Ebat(t-1);
    Ehv_prev  = sol.Ehv(t-1);
end

Ebat_rhs = Ebat_prev + (P.eta_c * Pch - (1/P.eta_d) * Pdis) * P.dt;
viol = viol || (abs(Ebat - Ebat_rhs) > cfg.tol_eq);

% ---------------- dynamic consistency: HVAC ----------------
Ehv_rhs = P.rho_hv * Ehv_prev + (P.eta_hv * Phv) * P.dt + h;
viol = viol || (abs(Ehv - Ehv_rhs) > cfg.tol_eq);

% ---------------- ex-post Ft check ----------------
idx = t + ft_offset;
if idx >= 1 && idx <= numel(FtA)
    A = FtA{idx};
    b = FtB{idx};
    if ~isempty(A)
        x = [Ebat; Ehv; Pgrid];
        outft = any(A*x > b + cfg.tol_ft);
    end
end
end


%% =========================================================================
function W_samples = build_mc_actual_samples(S, W_forecast, Pev_sta, Nmc, seed, mc_mode, sigma)
% 生成 Nmc 条 actual 轨迹: 6 x N x Nmc
rng(seed);

N = size(W_forecast,2);
W_samples = zeros(6,N,Nmc);

Xi_cell = [];
if isfield(S,'WDDBG') && isfield(S.WDDBG,'Xi') && iscell(S.WDDBG.Xi) && numel(S.WDDBG.Xi)==N
    Xi_cell = S.WDDBG.Xi;
end

use_xi = strcmpi(mc_mode,'Xi') && ~isempty(Xi_cell);

if use_xi
    fprintf('[MC] using WDDBG.Xi to sample actual trajectories.\n');
else
    fprintf('[MC] using forecast + Gaussian noise to sample actual trajectories.\n');
end

for k = 1:Nmc
    for t = 1:N
        wf = W_forecast(:,t);

        if use_xi
            Xit = Xi_cell{t};
            if ~isempty(Xit)
                picked = false;
                for tries = 1:30
                    idx = randi(size(Xit,1));
                    w = Xit(idx,:).';
                    w = w(:);
                    if numel(w) ~= 6
                        continue;
                    end
                    w = sanitize_w(w, wf, Pev_sta);
                    picked = true;
                    break;
                end
                if ~picked
                    w = sanitize_w(wf, wf, Pev_sta);
                end
            else
                w = sanitize_w(wf, wf, Pev_sta);
            end
        else
            epsn = sigma * randn(size(wf));
            w = max(wf .* (1 + epsn), 0);
            w = sanitize_w(w, wf, Pev_sta);
        end

        W_samples(:,t,k) = w;
    end
end
end


%% =========================================================================
function w = sanitize_w(w, wfallback, Pev_sta)
w = w(:);
if numel(w) ~= 6
    w = wfallback(:);
end

bad = ~isfinite(w);
if any(bad)
    w(bad) = wfallback(bad);
end

w(w<0) = 0;

lev = min(w(6), Pev_sta);
cev = max(w(4), lev);
w(4) = cev;
w(6) = lev;
end


%% =========================================================================
function out = plot_mc_journal_cost(T, Raw, method_names, cfg)
% 图1：净运行成本分布 + Mean/P95

fig = figure('Name','MC Net Cost (Journal)','Color','w', ...
    'Units','inches','Position',[1 1 7.1 3.0]);

tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

% ---------- (a) boxplot ----------
ax1 = nexttile;
hold(ax1,'on'); box(ax1,'on'); grid(ax1,'on');

X = [];
G = [];
for i = 1:numel(method_names)
    m = method_names{i};
    xi = Raw.(m).CostOpNet(:);
    xi = xi(isfinite(xi));
    X = [X; xi]; %#ok<AGROW>
    G = [G; i*ones(numel(xi),1)]; %#ok<AGROW>
end

boxplot(ax1, X, G, 'Labels', method_names, 'Whisker',1.5, 'Symbol','k+');
set(findobj(ax1,'Tag','Box'),      'Color','k', 'LineWidth',0.9);
set(findobj(ax1,'Tag','Median'),   'Color','k', 'LineWidth',1.2);
set(findobj(ax1,'Tag','Whisker'),  'Color','k', 'LineWidth',0.9);
set(findobj(ax1,'Tag','Outliers'), 'Marker','+', 'MarkerSize',4, 'Color',[0.15 0.15 0.15]);

ylabel(ax1,'Net operating cost (yuan)');
xlabel(ax1,'Method');
text(ax1, 0.02, 0.98, '(a)', 'Units','normalized', ...
    'HorizontalAlignment','left', 'VerticalAlignment','top', ...
    'FontWeight','bold', 'FontSize',10);

style_axes_journal(ax1);

% ---------- (b) mean + p95 ----------
ax2 = nexttile;
hold(ax2,'on'); box(ax2,'on'); grid(ax2,'on');

x = 1:height(T);
bar(ax2, x, T.CostOpNetMean, 0.62, ...
    'FaceColor',[0.75 0.75 0.75], ...
    'EdgeColor','k', ...
    'LineWidth',0.8);

plot(ax2, x, T.CostOpNetP95, 'kd-', ...
    'MarkerSize',5, ...
    'MarkerFaceColor','w', ...
    'LineWidth',1.0);

set(ax2,'XTick',x,'XTickLabel',cellstr(T.Method));
ylabel(ax2,'Cost (yuan)');
xlabel(ax2,'Method');
legend(ax2, {'Mean','P95'}, ...
    'Location','northwest','Box','off');

text(ax2, 0.02, 0.98, '(b)', 'Units','normalized', ...
    'HorizontalAlignment','left', 'VerticalAlignment','top', ...
    'FontWeight','bold', 'FontSize',10);

style_axes_journal(ax2);

out = struct();
out.png = '';
out.pdf = '';

if cfg.save_fig
    fbase = fullfile(cfg.fig_dir, 'fig_mc_netcost_journal');
    save_figure_journal(fig, fbase);
    out.png = [fbase '.png'];
    out.pdf = [fbase '.pdf'];
end
end


%% =========================================================================
function out = plot_mc_journal_risk_runtime(T, cfg)
% 图2：风险指标 + 计算时间

fig = figure('Name','MC Risk & Runtime (Journal)','Color','w', ...
    'Units','inches','Position',[1 1 7.1 4.4]);

tl = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

% ---------- (a) risk metrics ----------
ax1 = nexttile;
hold(ax1,'on'); box(ax1,'on'); grid(ax1,'on');

Y = 100 * [T.FailRate, T.ViolRate, T.OutFtRate, T.SolveFailRate];
b = bar(ax1, Y, 'grouped', 'LineWidth',0.8);

% 灰阶，期刊黑白友好
gray_set = [0.15 0.15 0.15;
            0.40 0.40 0.40;
            0.65 0.65 0.65;
            0.90 0.90 0.90];
for j = 1:numel(b)
    b(j).FaceColor = gray_set(j,:);
    b(j).EdgeColor = 'k';
end

set(ax1,'XTick',1:height(T),'XTickLabel',cellstr(T.Method));
ylabel(ax1,'Rate (%)');

legend(ax1, {'FailRate','ViolRate','OutFtRate','SolveFailRate'}, ...
    'Location','northoutside', ...
    'Orientation','horizontal', ...
    'Box','off');

ylim(ax1, [0, max(5, 1.15*max(Y(:)))]);

text(ax1, 0.02, 0.98, '(a)', 'Units','normalized', ...
    'HorizontalAlignment','left', 'VerticalAlignment','top', ...
    'FontWeight','bold', 'FontSize',10);

style_axes_journal(ax1);

% ---------- (b) runtime ----------
ax2 = nexttile;
hold(ax2,'on'); box(ax2,'on'); grid(ax2,'on');

x = 1:height(T);
bar(ax2, x, T.WallTimeMean, 0.55, ...
    'FaceColor',[0.80 0.80 0.80], ...
    'EdgeColor','k', ...
    'LineWidth',0.8);

set(ax2,'XTick',x,'XTickLabel',cellstr(T.Method));
ylabel(ax2,'Wall time (s)');
xlabel(ax2,'Method');

% 柱顶标数值
for i = 1:numel(x)
    if isfinite(T.WallTimeMean(i))
        text(ax2, x(i), T.WallTimeMean(i), sprintf('%.2f', T.WallTimeMean(i)), ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize',8);
    end
end

text(ax2, 0.02, 0.98, '(b)', 'Units','normalized', ...
    'HorizontalAlignment','left', 'VerticalAlignment','top', ...
    'FontWeight','bold', 'FontSize',10);

style_axes_journal(ax2);

out = struct();
out.png = '';
out.pdf = '';

if cfg.save_fig
    fbase = fullfile(cfg.fig_dir, 'fig_mc_risk_runtime_journal');
    save_figure_journal(fig, fbase);
    out.png = [fbase '.png'];
    out.pdf = [fbase '.pdf'];
end
end


%% =========================================================================
function mc_set_journal_style()
set(groot,'defaultFigureColor','w');
set(groot,'defaultAxesFontName','Times New Roman');
set(groot,'defaultTextFontName','Times New Roman');
set(groot,'defaultAxesFontSize',9);
set(groot,'defaultAxesLineWidth',0.8);
set(groot,'defaultLineLineWidth',1.0);
set(groot,'defaultAxesGridAlpha',0.12);
set(groot,'defaultAxesMinorGridAlpha',0.08);
set(groot,'defaultAxesXGrid','off');
set(groot,'defaultAxesYGrid','on');
set(groot,'defaultAxesBox','on');
set(groot,'defaultTextInterpreter','none');
set(groot,'defaultLegendInterpreter','none');
set(groot,'defaultAxesTickLabelInterpreter','none');
end


%% =========================================================================
function style_axes_journal(ax)
set(ax, 'FontName','Times New Roman', ...
        'FontSize',9, ...
        'LineWidth',0.8, ...
        'GridAlpha',0.12, ...
        'MinorGridAlpha',0.08, ...
        'Box','on', ...
        'Layer','top');
end


%% =========================================================================
function save_figure_journal(fig, fbase)
try
    exportgraphics(fig, [fbase '.png'], 'Resolution',600);
catch
    saveas(fig, [fbase '.png']);
end

try
    exportgraphics(fig, [fbase '.pdf'], 'ContentType','vector');
catch
    saveas(fig, [fbase '.pdf']);
end
end


%% =========================================================================
function v = get_opt(s, name, default)
if isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end


%% =========================================================================
function v = get_field_or(s, name, default)
if isstruct(s) && isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end


%% =========================================================================
function q = prctile_local(x, p)
x = x(isfinite(x));
if isempty(x)
    q = nan;
else
    q = prctile(x, p);
end
end


%% =========================================================================
function [Tbl, FtA, FtB, ft_offset, tmin, tmax] = readFtCSV_autofix(csv_file)
Tbl = readtable(csv_file);
assert(all(ismember({'t','a_Ebat','a_Ehv','a_Pgrid','b'}, Tbl.Properties.VariableNames)), ...
    'CSV 列名应包含: t, a_Ebat, a_Ehv, a_Pgrid, b');

tmin = min(Tbl.t);
tmax = max(Tbl.t);

if ~(tmin==0 || tmin==1)
    error('FtCSV 的 t 起点异常：min(t)=%g (只支持 0 或 1)', tmin);
end

ft_offset = 1 - tmin;
L = tmax + ft_offset;

FtA = cell(L,1);
FtB = cell(L,1);

for tt = tmin:tmax
    idx = tt + ft_offset;
    sel = (Tbl.t == tt);
    if any(sel)
        FtA{idx} = [Tbl.a_Ebat(sel), Tbl.a_Ehv(sel), Tbl.a_Pgrid(sel)];
        FtB{idx} = Tbl.b(sel);
    else
        FtA{idx} = [];
        FtB{idx} = [];
    end
end
end