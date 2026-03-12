function R = mc_compare_region_2methods_WDRO_FOR(opt)
% mc_compare_region_2methods_WDRO_FOR
% ------------------------------------------------------------
% 加速版：比较两种运行域构建方法
%
% 已修改：
%   1) 支持 CLASSIC_PURE baseline 正确对接
%   2) 对 CLASSIC_PURE：
%        - 不再使用 planes_{t+1} 回溯约束
%        - feasibility oracle 使用其原始的 next-state 物理盒
%   3) inside-region 判定增加 plane sign auto-detect
%
% 推荐默认 compare_mode:
%   'own_box_shared_u'
%       - A/B 各自用自己的 box
%       - 共享同一组随机数 u in [0,1]^3
%       - 更接近单方法检验口径，也更公平
%
% 可选 compare_mode:
%   'common_box'
%       - A/B 使用公共外包盒
%       - 更偏 stress-test，不建议作为主结论口径
%
% 用法示例：
%   R = mc_compare_region_2methods_WDRO_FOR(struct( ...
%       'mat_file_A','WDRO_FOR.mat', ...
%       'mat_file_B','CLASSIC_CH.mat', ...
%       'label_A','Cut-plane', ...
%       'label_B','Classic ConvHull', ...
%       'compare_mode','own_box_shared_u'));
% ------------------------------------------------------------

if nargin<1, opt = struct(); end
clc;

t_all = tic;

%% ---------------- options ----------------
print_progress = get_opt(opt,'print_progress',true);
solver_name    = get_opt(opt,'solver','gurobi');
solver_verbose = get_opt(opt,'solver_verbose',0);

mat_file_A = get_opt(opt,'mat_file_A','WDRO_FOR.mat');
mat_file_B = get_opt(opt,'mat_file_B','LIGHT_CH.mat');

label_A = get_opt(opt,'label_A','Cut-plane');
label_B = get_opt(opt,'label_B','ConvHull');

compare_mode = get_opt(opt,'compare_mode','own_box_shared_u');
assert(any(strcmpi(compare_mode,{'own_box_shared_u','common_box'})), ...
    'compare_mode 必须是 own_box_shared_u 或 common_box');

% MC counts
K2 = get_opt(opt,'K2',300);                     % Flow2: in-hull sampling
K1_try = get_opt(opt,'K1',500);                % Flow1: max common trials
K1_target = get_opt(opt,'K1_target_feas',200); % Flow1: feasible target count

% tolerances
FEAS_TOL = get_opt(opt,'feas_tol',5e-3);
HULL_TOL = get_opt(opt,'hull_tol',1e-6);

% plot/export
do_plot   = get_opt(opt,'plot',true);
do_export = get_opt(opt,'export',true);
out_prefix = get_opt(opt,'out_prefix','MC_Compare_2Methods');
out_dpi = get_opt(opt,'export_dpi',400);

% optional line
fn_target = get_opt(opt,'fn_target',0.01);

rng(get_opt(opt,'seed',1));

%% ---------------- sanity checks ----------------
assert(exist(mat_file_A,'file')==2, '缺少 %s', mat_file_A);
assert(exist(mat_file_B,'file')==2, '缺少 %s', mat_file_B);

SA = load(mat_file_A);
SB = load(mat_file_B);

assert(isfield(SA,'WDDBG') && isfield(SA,'Vcell'), 'MAT A 必须包含 WDDBG 与 Vcell。');
assert(isfield(SB,'WDDBG') && isfield(SB,'Vcell'), 'MAT B 必须包含 WDDBG 与 Vcell。');

A = pack_method(SA, label_A, opt);
B = pack_method(SB, label_B, opt);

T = min([A.T, B.T]);

% ---- optimizer 用简洁 options，避免 pruneOptions 报错 ----
opt_vio = sdpsettings('solver',solver_name,'verbose',solver_verbose,'cachesolvers',1);

if print_progress
    fprintf('=========== MC Compare Two Region Methods (FAST) ===========\n');
    fprintf('A: %s | MAT=%s | classic_pure=%d\n', A.label, mat_file_A, A.IS_CLASSIC_PURE);
    fprintf('B: %s | MAT=%s | classic_pure=%d\n', B.label, mat_file_B, B.IS_CLASSIC_PURE);
    fprintf('T=%d | Solver=%s\n', T, solver_name);
    fprintf('Mode: %s\n', compare_mode);
    fprintf('Flow1: K1=%d, target_feas=%d | Flow2: K2=%d\n', K1_try, K1_target, K2);
    fprintf('FEAS_TOL=%.4g | HULL_TOL=%.4g\n', FEAS_TOL, HULL_TOL);
    fprintf('===========================================================\n');
end

%% ---------------- result tables ----------------
Flow1_A = init_flow1_table(T);
Flow2_A = init_flow2_table(T);

Flow1_B = init_flow1_table(T);
Flow2_B = init_flow2_table(T);

%% ---------------- main loop ----------------
for t = 1:T
    t_step = tic;

    V_A = A.Vcell{t};
    V_B = B.Vcell{t};

    valid_A = ~isempty(V_A) && size(V_A,1) >= 4;
    valid_B = ~isempty(V_B) && size(V_B,1) >= 4;

    if ~valid_A && ~valid_B
        if print_progress
            fprintf('t=%2d | both regions invalid (<4 vertices), skip.\n', t);
        end
        continue;
    end

    % --- method-specific boxes ---
    boxA = [];
    boxB = [];
    if valid_A, boxA = build_method_box(V_A); end
    if valid_B, boxB = build_method_box(V_B); end

    % --- common box only used in common_box mode ---
    common_box = [];
    if valid_A || valid_B
        common_box = build_common_box_from_boxes(boxA, boxB);
    end

    % --- choose context box by compare mode ---
    if strcmpi(compare_mode,'own_box_shared_u')
        ctx_box_A = boxA;
        ctx_box_B = boxB;
    else
        ctx_box_A = common_box;
        ctx_box_B = common_box;
    end

    % --- build method contexts at time t (includes vio optimizer) ---
    ctxA = [];
    ctxB = [];
    if valid_A
        ctxA = build_ctx(A, t, ctx_box_A, opt_vio, opt);
    end
    if valid_B
        ctxB = build_ctx(B, t, ctx_box_B, opt_vio, opt);
    end

    % ================= Flow2: inside each hull -> physically feasible? =================
    % ---- A ----
    if valid_A
        X_in_A = sample_in_hull_dirichlet(V_A, K2);
        vio_A = nan(K2,1);
        ok_A  = false(K2,1);

        for k = 1:K2
            xprev = X_in_A(k,:).';
            vio_A(k) = oracle_vio_optimizer(xprev, ctxA.VIO);
            ok_A(k)  = (vio_A(k) <= FEAS_TOL);
        end

        Flow2_A.N_inHull(t) = K2;
        Flow2_A.N_feas(t)   = sum(ok_A);
        Flow2_A.InFeas(t)   = Flow2_A.N_feas(t)/K2;
        Flow2_A.FP(t)       = 1 - Flow2_A.InFeas(t);
        Flow2_A.vio_mean(t) = mean(vio_A);
        Flow2_A.vio_p95(t)  = prctile(vio_A,95);
    end

    % ---- B ----
    if valid_B
        X_in_B = sample_in_hull_dirichlet(V_B, K2);
        vio_B = nan(K2,1);
        ok_B  = false(K2,1);

        for k = 1:K2
            xprev = X_in_B(k,:).';
            vio_B(k) = oracle_vio_optimizer(xprev, ctxB.VIO);
            ok_B(k)  = (vio_B(k) <= FEAS_TOL);
        end

        Flow2_B.N_inHull(t) = K2;
        Flow2_B.N_feas(t)   = sum(ok_B);
        Flow2_B.InFeas(t)   = Flow2_B.N_feas(t)/K2;
        Flow2_B.FP(t)       = 1 - Flow2_B.InFeas(t);
        Flow2_B.vio_mean(t) = mean(vio_B);
        Flow2_B.vio_p95(t)  = prctile(vio_B,95);
    end

    % ================= Flow1: shared-random comparison =================
    vio_phys_A = nan(K1_target,1);
    hull_err_A = nan(K1_target,1);
    n_try_A = 0; n_feas_A = 0; n_in_A = 0;

    vio_phys_B = nan(K1_target,1);
    hull_err_B = nan(K1_target,1);
    n_try_B = 0; n_feas_B = 0; n_in_B = 0;

    n_try_common = 0;

    while (n_try_common < K1_try) && ...
          ((valid_A && n_feas_A < K1_target) || (valid_B && n_feas_B < K1_target))

        n_try_common = n_try_common + 1;
        u = rand(3,1);

        % ---- method A ----
        if valid_A && n_feas_A < K1_target
            xprev_A = make_candidate(compare_mode, u, boxA, common_box);
            vioA = oracle_vio_optimizer(xprev_A, ctxA.VIO);

            n_try_A = n_try_common;
            if vioA <= FEAS_TOL
                n_feas_A = n_feas_A + 1;
                vio_phys_A(n_feas_A) = vioA;

                [insideA, errA] = in_region_fast(xprev_A, V_A, get_planes_at_t(A,t), HULL_TOL);
                hull_err_A(n_feas_A) = errA;
                if insideA
                    n_in_A = n_in_A + 1;
                end
            end
        end

        % ---- method B ----
        if valid_B && n_feas_B < K1_target
            xprev_B = make_candidate(compare_mode, u, boxB, common_box);
            vioB = oracle_vio_optimizer(xprev_B, ctxB.VIO);

            n_try_B = n_try_common;
            if vioB <= FEAS_TOL
                n_feas_B = n_feas_B + 1;
                vio_phys_B(n_feas_B) = vioB;

                [insideB, errB] = in_region_fast(xprev_B, V_B, get_planes_at_t(B,t), HULL_TOL);
                hull_err_B(n_feas_B) = errB;
                if insideB
                    n_in_B = n_in_B + 1;
                end
            end
        end
    end

    % ---- write Flow1 A ----
    if valid_A
        Flow1_A.N_try(t)  = n_try_A;
        Flow1_A.N_feas(t) = n_feas_A;
        Flow1_A.N_in(t)   = n_in_A;
        if n_feas_A > 0
            Flow1_A.Cover(t) = n_in_A / n_feas_A;
            Flow1_A.FN(t)    = 1 - Flow1_A.Cover(t);
            Flow1_A.vio_mean(t) = mean(vio_phys_A(1:n_feas_A));
            Flow1_A.vio_p95(t)  = prctile(vio_phys_A(1:n_feas_A),95);
            Flow1_A.hullerr_p95(t) = prctile(hull_err_A(1:n_feas_A),95);
        end
    end

    % ---- write Flow1 B ----
    if valid_B
        Flow1_B.N_try(t)  = n_try_B;
        Flow1_B.N_feas(t) = n_feas_B;
        Flow1_B.N_in(t)   = n_in_B;
        if n_feas_B > 0
            Flow1_B.Cover(t) = n_in_B / n_feas_B;
            Flow1_B.FN(t)    = 1 - Flow1_B.Cover(t);
            Flow1_B.vio_mean(t) = mean(vio_phys_B(1:n_feas_B));
            Flow1_B.vio_p95(t)  = prctile(vio_phys_B(1:n_feas_B),95);
            Flow1_B.hullerr_p95(t) = prctile(hull_err_B(1:n_feas_B),95);
        end
    end

    if print_progress
        fprintf(['t=%2d | A[%s]: feas=%d/%d, cover=%.3f (FN=%.3f), inFeas=%.3f (FP=%.3f) || ' ...
                 'B[%s]: feas=%d/%d, cover=%.3f (FN=%.3f), inFeas=%.3f (FP=%.3f) | step=%.2fs\n'], ...
            t, A.label, n_feas_A, n_try_A, Flow1_A.Cover(t), Flow1_A.FN(t), Flow2_A.InFeas(t), Flow2_A.FP(t), ...
               B.label, n_feas_B, n_try_B, Flow1_B.Cover(t), Flow1_B.FN(t), Flow2_B.InFeas(t), Flow2_B.FP(t), ...
               toc(t_step));
        drawnow;
    end
end

%% ---------------- summary ----------------
R = struct();
R.meta = struct();
R.meta.T = T;
R.meta.mat_file_A = mat_file_A;
R.meta.mat_file_B = mat_file_B;
R.meta.label_A = A.label;
R.meta.label_B = B.label;
R.meta.solver = solver_name;
R.meta.FEAS_TOL = FEAS_TOL;
R.meta.HULL_TOL = HULL_TOL;
R.meta.K1 = K1_try;
R.meta.K1_target = K1_target;
R.meta.K2 = K2;
R.meta.compare_mode = compare_mode;
R.meta.total_time = toc(t_all);

R.A = struct();
R.A.Flow1 = Flow1_A;
R.A.Flow2 = Flow2_A;

R.B = struct();
R.B.Flow1 = Flow1_B;
R.B.Flow2 = Flow2_B;

validA1 = ~isnan(Flow1_A.FN);
validA2 = ~isnan(Flow2_A.FP);
validB1 = ~isnan(Flow1_B.FN);
validB2 = ~isnan(Flow2_B.FP);

SummaryTable = table( ...
    string({A.label; B.label}), ...
    [mean(Flow1_A.Cover(validA1));  mean(Flow1_B.Cover(validB1))], ...
    [mean(Flow1_A.FN(validA1));     mean(Flow1_B.FN(validB1))], ...
    [mean(Flow2_A.InFeas(validA2)); mean(Flow2_B.InFeas(validB2))], ...
    [mean(Flow2_A.FP(validA2));     mean(Flow2_B.FP(validB2))], ...
    'VariableNames', {'Method','Cover_mean','FN_mean','InFeas_mean','FP_mean'});

R.SummaryTable = SummaryTable;

disp(' ');
disp('==================== Summary ====================');
disp(SummaryTable);
fprintf('Total compare time = %.2f s\n', R.meta.total_time);
disp('=================================================');

%% ---------------- plot ----------------
if do_plot
    tt = (1:T).';

    color_A = [0.0000 0.4470 0.7410];
    color_B = [0.8500 0.3250 0.0980];

    % ---- Fig1: FN & FP comparison ----
    figure('Units','pixels','Position',[300,180,820,520],'Color','w');
    hold on; grid on;

    h1 = plot(tt, Flow1_A.FN, '-o', 'Color', color_A, 'LineWidth', 2.0, ...
        'MarkerSize', 7, 'MarkerFaceColor', 'w');
    h2 = plot(tt, Flow2_A.FP, '--s', 'Color', color_A, 'LineWidth', 2.0, ...
        'MarkerSize', 7, 'MarkerFaceColor', color_A);

    h3 = plot(tt, Flow1_B.FN, '-o', 'Color', color_B, 'LineWidth', 2.0, ...
        'MarkerSize', 7, 'MarkerFaceColor', 'w');
    h4 = plot(tt, Flow2_B.FP, '--s', 'Color', color_B, 'LineWidth', 2.0, ...
        'MarkerSize', 7, 'MarkerFaceColor', color_B);


    ax = gca;
    ax.FontName = 'Times New Roman';
    ax.FontSize = 12;
    ax.LineWidth = 1.2;
    ax.GridAlpha = 0.15;
    ax.GridLineStyle = '--';
    ax.TickDir = 'out';

    xlabel('Time step t', 'FontWeight','bold','FontSize',13);
    ylabel('Rate',        'FontWeight','bold','FontSize',13);

    xlim([1 T]);
    ymax = max([Flow1_A.FN; Flow2_A.FP; Flow1_B.FN; Flow2_B.FP; fn_target],[],'omitnan');
    if isempty(ymax) || ~isfinite(ymax), ymax = 1; end
    ylim([0, min(1, max(0.10, 1.15*ymax))]);

    legend([h1,h2,h3,h4], ...
        {sprintf('%s: FN',A.label), sprintf('%s: FP',A.label), ...
         sprintf('%s: FN',B.label), sprintf('%s: FP',B.label)}, ...
        'Location','northwest','FontSize',11, ...
        'Box','on','EdgeColor',[0.8 0.8 0.8]);

    title(sprintf('MC Comparison (%s) (T=%d, K1tar=%d, K2=%d)', ...
        compare_mode, T, K1_target, K2), ...
        'FontWeight','bold','FontSize',13);

    set(gcf,'PaperPositionMode','auto');
    if do_export
        print([out_prefix '_FN_FP_Compare.png'],'-dpng',['-r' num2str(out_dpi)]);
    end

    % ---- Fig2: Cover & InFeas comparison ----
    figure('Units','pixels','Position',[320,200,820,520],'Color','w');
    hold on; grid on;

    h5 = plot(tt, Flow1_A.Cover, '-o', 'Color', color_A, 'LineWidth', 2.0, ...
        'MarkerSize', 7, 'MarkerFaceColor', 'w');
    h6 = plot(tt, Flow2_A.InFeas, '--s', 'Color', color_A, 'LineWidth', 2.0, ...
        'MarkerSize', 7, 'MarkerFaceColor', color_A);

    h7 = plot(tt, Flow1_B.Cover, '-o', 'Color', color_B, 'LineWidth', 2.0, ...
        'MarkerSize', 7, 'MarkerFaceColor', 'w');
    h8 = plot(tt, Flow2_B.InFeas, '--s', 'Color', color_B, 'LineWidth', 2.0, ...
        'MarkerSize', 7, 'MarkerFaceColor', color_B);

    ax = gca;
    ax.FontName = 'Times New Roman';
    ax.FontSize = 12;
    ax.LineWidth = 1.2;
    ax.GridAlpha = 0.15;
    ax.GridLineStyle = '--';
    ax.TickDir = 'out';

    xlabel('Time step t', 'FontWeight','bold','FontSize',13);
    ylabel('Rate',        'FontWeight','bold','FontSize',13);

    xlim([1 T]);
    ylim([0 1]);

    legend([h5,h6,h7,h8], ...
        {sprintf('%s: Cover',A.label), sprintf('%s: InFeas',A.label), ...
         sprintf('%s: Cover',B.label), sprintf('%s: InFeas',B.label)}, ...
        'Location','southwest','FontSize',11, ...
        'Box','on','EdgeColor',[0.8 0.8 0.8]);

    title(sprintf('Coverage and Inside-Feasibility (%s)', compare_mode), ...
        'FontWeight','bold','FontSize',13);

    set(gcf,'PaperPositionMode','auto');
    if do_export
        print([out_prefix '_Cover_InFeas_Compare.png'],'-dpng',['-r' num2str(out_dpi)]);
    end

    % ---- Fig3: mean summary bar chart ----
    figure('Units','pixels','Position',[340,220,860,500],'Color','w');
    vals = [SummaryTable.Cover_mean, SummaryTable.FN_mean, SummaryTable.InFeas_mean, SummaryTable.FP_mean];
    bar(vals, 'grouped');
    grid on;

    ax = gca;
    ax.FontName = 'Times New Roman';
    ax.FontSize = 12;
    ax.LineWidth = 1.2;
    ax.GridAlpha = 0.15;
    ax.GridLineStyle = '--';
    ax.TickDir = 'out';
    ax.XTickLabel = cellstr(SummaryTable.Method);

    ylabel('Mean value', 'FontWeight','bold','FontSize',13);
    legend({'Cover mean','FN mean','InFeas mean','FP mean'}, ...
        'Location','northoutside','Orientation','horizontal', ...
        'FontSize',11,'Box','on','EdgeColor',[0.8 0.8 0.8]);
    title(sprintf('Mean Comparison Summary (%s)', compare_mode), ...
        'FontWeight','bold','FontSize',13);

    set(gcf,'PaperPositionMode','auto');
    if do_export
        print([out_prefix '_SummaryBar.png'],'-dpng',['-r' num2str(out_dpi)]);
    end
end

end

%% ======================================================================
%% helpers
function S = init_flow1_table(T)
S = table((1:T).', nan(T,1), nan(T,1), nan(T,1), nan(T,1), nan(T,1), nan(T,1), nan(T,1), nan(T,1), ...
    'VariableNames',{'t','N_try','N_feas','N_in','Cover','FN','vio_mean','vio_p95','hullerr_p95'});
end

function S = init_flow2_table(T)
S = table((1:T).', nan(T,1), nan(T,1), nan(T,1), nan(T,1), nan(T,1), nan(T,1), ...
    'VariableNames',{'t','N_inHull','N_feas','InFeas','FP','vio_mean','vio_p95'});
end

function M = pack_method(Sraw, label, opt)
M = struct();
M.label = label;
M.WDDBG = Sraw.WDDBG;
M.Vcell = Sraw.Vcell;
M.planes = {};
if isfield(Sraw,'planes')
    M.planes = Sraw.planes;
end

M.ENABLE_INNOVATION = false;
if isfield(Sraw,'ENABLE_INNOVATION')
    M.ENABLE_INNOVATION = logical(Sraw.ENABLE_INNOVATION);
end

M.P = Sraw.WDDBG.params;
M.W = Sraw.WDDBG.w_seq;
M.T = size(M.W,2);

M.IS_CLASSIC_PURE = false;
if isfield(M.P,'CLASSIC_PURE')
    M.IS_CLASSIC_PURE = logical(M.P.CLASSIC_PURE);
end

if isfield(opt,'dual_norm_mode') && ~isempty(opt.dual_norm_mode)
    M.DUAL_NORM_MODE = opt.dual_norm_mode;
else
    if M.ENABLE_INNOVATION
        M.DUAL_NORM_MODE = 'combined';
    else
        M.DUAL_NORM_MODE = 'linf';
    end
end

if isfield(opt,'use_wd_ctrl') && ~isempty(opt.use_wd_ctrl)
    M.USE_WD_CTRL = logical(opt.use_wd_ctrl);
else
    % classic pure 默认不启用 WD 控制收缩
    M.USE_WD_CTRL = ~M.IS_CLASSIC_PURE;
end

% ---- sc fallback ----
if ~isfield(M.WDDBG,'sc') || isempty(M.WDDBG.sc)
    M.WDDBG.sc = zeros(size(M.W,1), M.T);
end

% ---- rho profiles fallback ----
if isfield(M.WDDBG,'rho_profile')
    M.rho_inf_profile = M.WDDBG.rho_profile;
elseif isfield(M.WDDBG,'rho_inf_profile')
    M.rho_inf_profile = M.WDDBG.rho_inf_profile;
elseif M.IS_CLASSIC_PURE
    M.rho_inf_profile = zeros(1,M.T);
else
    error('方法 [%s] 的 MAT 中找不到 rho_profile / rho_inf_profile 字段。', label);
end

if isfield(M.WDDBG,'rho_soft_profile')
    M.rho_soft_profile = M.WDDBG.rho_soft_profile;
else
    if M.IS_CLASSIC_PURE
        M.rho_soft_profile = zeros(1,M.T);
    else
        ratio_soft_over_inf = get_opt(opt,'ratio_soft_over_inf',0.525/0.75);
        M.rho_soft_profile = ratio_soft_over_inf * M.rho_inf_profile;
    end
end

if isfield(M.WDDBG,'rho_1_profile')
    M.rho_1_profile = M.WDDBG.rho_1_profile;
else
    if M.IS_CLASSIC_PURE
        M.rho_1_profile = zeros(1,M.T);
    else
        ratio_1_over_inf = get_opt(opt,'ratio_1_over_inf',2.50/0.75);
        if strcmpi(M.DUAL_NORM_MODE,'combined')
            M.rho_1_profile = ratio_1_over_inf * M.rho_inf_profile;
        else
            M.rho_1_profile = 1e6*ones(size(M.rho_inf_profile));
        end
    end
end
end

function ctx = build_ctx(M, t, box_now, opt_vio, opt)
ctx = struct();
ctx.P = M.P;
ctx.w_nom = M.W(:,t);
ctx.sc_vec = M.WDDBG.sc(:,t).';
ctx.DUAL_NORM_MODE = M.DUAL_NORM_MODE;
ctx.USE_WD_CTRL = M.USE_WD_CTRL;
ctx.box = box_now;
ctx.IS_CLASSIC_PURE = M.IS_CLASSIC_PURE;

ctx.WD_t = struct();
ctx.WD_t.rho_inf_t  = M.rho_inf_profile(t);
ctx.WD_t.rho_soft_t = M.rho_soft_profile(t);
ctx.WD_t.rho_1_t    = M.rho_1_profile(t);

% -------------------------------------------------
% next-state feasibility oracle:
%   - CLASSIC_PURE: 使用其原始定义的物理 next-state box
%   - 其他方法: 保持原脚本逻辑（运行域/外包盒 + planes_{t+1}）
% -------------------------------------------------
ctx.planes_next_active = {};

if M.IS_CLASSIC_PURE
    % classic pure: 不使用 planes_{t+1}
    Ebat2_box  = M.P.Ebat_box;
    Pgrid2_box = M.P.Pgrid_box;

    if isfield(M.P,'Ehv_min') && isfield(M.P,'Ehv_max')
        if t < M.T
            idx = t + 1;
        else
            idx = t;
        end
        Ehv2_box = [max(0,M.P.Ehv_min(idx)), M.P.Ehv_max(idx)];
    elseif isfield(M.P,'Eh_box')
        Ehv2_box = M.P.Eh_box;
    else
        % 最后兜底
        Ehv2_box = ctx.box(2,:);
    end

else
    % 非 classic pure: 保持原 root-clean 回溯逻辑
    if ~isempty(M.planes) && (t+1)<=numel(M.planes) && ~isempty(M.planes{t+1})
        for p = 1:size(M.planes{t+1},1)
            n = M.planes{t+1}{p,1};
            c = M.planes{t+1}{p,2};
            if plane_active_in_box(n, c, box_now, 5)
                ctx.planes_next_active(end+1,:) = {n,c}; %#ok<AGROW>
            end
        end
    end

    drop_lower = false;
    if isfield(M.P,'DROP_PURE_PGRID_LOWER')
        drop_lower = logical(M.P.DROP_PURE_PGRID_LOWER);
    elseif isfield(M.WDDBG,'params') && isfield(M.WDDBG.params,'DROP_PURE_PGRID_LOWER')
        drop_lower = logical(M.WDDBG.params.DROP_PURE_PGRID_LOWER);
    elseif isfield(opt,'drop_pure_pgrid_lower')
        drop_lower = logical(opt.drop_pure_pgrid_lower);
    end

    if drop_lower && ~isempty(ctx.planes_next_active)
        keep_rows = true(size(ctx.planes_next_active,1),1);
        for p = 1:size(ctx.planes_next_active,1)
            n = ctx.planes_next_active{p,1};
            a = -n(:).';
            den = norm(a,2);
            if den > 1e-12
                ratio_pg = abs(a(3))/den;
                is_pure_pg = (ratio_pg > 0.995);
                is_pg_lower = (a(3) < 0);
                if is_pure_pg && is_pg_lower
                    keep_rows(p) = false;
                end
            end
        end
        ctx.planes_next_active = ctx.planes_next_active(keep_rows,:);
    end

    Ebat2_box  = ctx.box(1,:);
    Ehv2_box   = ctx.box(2,:);
    Pgrid2_box = ctx.box(3,:);
end

ctx.VIO = build_vio_optimizer_rootclean( ...
    ctx.w_nom, ctx.sc_vec, ctx.WD_t, ctx.DUAL_NORM_MODE, ...
    ctx.P.eta_c, ctx.P.eta_d, ctx.P.rho_hv, ctx.P.eta_hv, ctx.P.dt, ...
    ctx.P.Pch_max, ctx.P.Pdis_max, ctx.P.Phv_max, ctx.P.Pev_sta, ctx.P.Rgrid, ...
    ctx.P.alpha_pv, ctx.P.alpha_wt, ...
    Ebat2_box, Ehv2_box, Pgrid2_box, ...
    ctx.planes_next_active, ctx.USE_WD_CTRL, opt_vio);
end

function VIO = build_vio_optimizer_rootclean( ...
    w, sc_vec, WD_t, DUAL_NORM, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, planes_next, USE_WD_CTRL, opt_vio)

xprev_p = sdpvar(3,1);

P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
x    = sdpvar(3,1); Psl  = sdpvar(1);

Ppv  = max(0,w(1));
Pwt  = max(0,w(2));
Ld   = w(3);
Ccap = max(0,w(4));
H    = w(5);
Lev  = max(0,w(6));

m_H   = wd_shrink([0 0 0 0 1 0],         sc_vec, WD_t, DUAL_NORM, 'soft');
m_ce  = wd_shrink([0 0 0 -1 0 0],        sc_vec, WD_t, DUAL_NORM, 'soft');
m_lev = wd_shrink([0 0 0 0 0 1],         sc_vec, WD_t, DUAL_NORM, 'soft');
m_pv  = wd_shrink([-alpha_pv 0 0 0 0 0], sc_vec, WD_t, DUAL_NORM, 'hard');
m_wt  = wd_shrink([0 -alpha_wt 0 0 0 0], sc_vec, WD_t, DUAL_NORM, 'hard');

balance = xprev_p(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);

F = [ ...
    (x(1)-xprev_p(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;
    (-x(1)+xprev_p(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;
    (x(2)-rho_hv*xprev_p(2) - (eta_hv*P_hv*dt + H)) <= Psl;
    (-x(2)+rho_hv*xprev_p(2) + (eta_hv*P_hv*dt + H)) <= Psl;
    balance <= Psl;
    -balance <= Psl;
    (x(3)-xprev_p(3)-Rgrid) <= Psl;
    (-x(3)+xprev_p(3)-Rgrid) <= Psl;

    (x(1)-xprev_p(1)-eta_c*Pch_max*dt) <= Psl;
    (-x(1)+xprev_p(1)-(dt/eta_d)*Pdis_max) <= Psl;
    (x(2)-rho_hv*xprev_p(2)-(H+eta_hv*Phv_max*dt) + m_H) <= Psl;
    (-x(2)+rho_hv*xprev_p(2)+H - m_H) <= Psl;

    x(1)-Ebat2_box(2) <= Psl;
    -x(1)+Ebat2_box(1) <= Psl;
    x(2)-Eh2_box(2) <= Psl;
    -x(2)+Eh2_box(1) <= Psl;
    x(3)-Pgrid2_box(2) <= Psl;
    -x(3)+Pgrid2_box(1) <= Psl;

    -P_ch <= Psl;
    -P_dis <= Psl;
    -P_hv <= Psl;
    P_hv-Phv_max <= Psl;
    -P_ev <= Psl;
    P_ev-Pev_sta <= Psl;
    -P_cpv <= Psl;
    -P_cwt <= Psl;
    -u <= Psl;
    u-1 <= Psl;
    Psl >= 0;
    P_ch-u*Pch_max <= Psl;
    P_dis-(1-u)*Pdis_max <= Psl ];

if USE_WD_CTRL
    F = [F;
        P_ev - Ccap <= Psl - m_ce;
        -P_ev + Lev <= Psl - m_lev;
        P_cpv - alpha_pv*Ppv <= Psl - m_pv;
        P_cwt - alpha_wt*Pwt <= Psl - m_wt];
else
    F = [F;
        P_ev - Ccap <= Psl;
        -P_ev + Lev <= Psl;
        P_cpv - alpha_pv*Ppv <= Psl;
        P_cwt - alpha_wt*Pwt <= Psl];
end

if ~isempty(planes_next)
    for p = 1:size(planes_next,1)
        F = [F; planes_next{p,1}'*x >= planes_next{p,2}];
    end
end

VIO = optimizer(F, Psl, opt_vio, xprev_p, Psl);
end

function vio = oracle_vio_optimizer(xprev, VIO)
try
    out = VIO{xprev};
    vio = out;
    if isempty(vio) || ~isfinite(vio)
        vio = inf;
    end
catch
    vio = inf;
end
end

function planes_t = get_planes_at_t(M, t)
planes_t = {};
if ~isempty(M.planes) && t<=numel(M.planes) && ~isempty(M.planes{t})
    planes_t = M.planes{t};
end
end

function box = build_method_box(V)
lb = min(V,[],1);
ub = max(V,[],1);
box = [lb(1) ub(1); lb(2) ub(2); lb(3) ub(3)];
end

function box = build_common_box_from_boxes(boxA, boxB)
boxes = {};
if ~isempty(boxA), boxes{end+1} = boxA; end %#ok<AGROW>
if ~isempty(boxB), boxes{end+1} = boxB; end %#ok<AGROW>
assert(~isempty(boxes), '没有可用 box');
lb = [inf inf inf];
ub = [-inf -inf -inf];
for k = 1:numel(boxes)
    b = boxes{k};
    lb = min(lb, [b(1,1), b(2,1), b(3,1)]);
    ub = max(ub, [b(1,2), b(2,2), b(3,2)]);
end
box = [lb(1) ub(1); lb(2) ub(2); lb(3) ub(3)];
end

function x = make_candidate(compare_mode, u, own_box, common_box)
switch lower(compare_mode)
    case 'own_box_shared_u'
        x = map_u_to_box(u, own_box);
    case 'common_box'
        x = map_u_to_box(u, common_box);
    otherwise
        error('Unknown compare_mode.');
end
end

function x = map_u_to_box(u, box)
x = [box(1,1) + u(1)*(box(1,2)-box(1,1)); ...
     box(2,1) + u(2)*(box(2,2)-box(2,1)); ...
     box(3,1) + u(3)*(box(3,2)-box(3,1))];
end

function [inside, err, method] = in_region_fast(x, V, planes_t, tol)
if nargin<4, tol = 1e-8; end
x = x(:);

% ---- 优先用 planes 半空间判定；自动识别平面方向 ----
if ~isempty(planes_t)
    [sign_mode, good_flag] = infer_plane_sign(planes_t, V, tol);

    if good_flag
        viol = zeros(size(planes_t,1),1);

        switch sign_mode
            case 'ge'   % inside iff n'x >= c
                ok = true;
                for p = 1:size(planes_t,1)
                    n = planes_t{p,1};
                    c = planes_t{p,2};
                    viol(p) = c - n(:).'*x;
                    if viol(p) > tol
                        ok = false;
                    end
                end
                inside = ok;
                err = max(0, max(viol));
                method = 'planes-ge';
                return;

            case 'le'   % inside iff n'x <= c
                ok = true;
                for p = 1:size(planes_t,1)
                    n = planes_t{p,1};
                    c = planes_t{p,2};
                    viol(p) = n(:).'*x - c;
                    if viol(p) > tol
                        ok = false;
                    end
                end
                inside = ok;
                err = max(0, max(viol));
                method = 'planes-le';
                return;
        end
    end
end

% ---- fallback: convex combo ----
[inside, err, method] = in_hull_convexcombo(V, x.', tol);
end

function [sign_mode, good_flag] = infer_plane_sign(planes_t, V, tol)
% 根据“所有顶点应满足某一侧半空间”自动识别 planes 的符号约定
% 返回:
%   sign_mode = 'ge'  表示 inside iff n'x >= c
%   sign_mode = 'le'  表示 inside iff n'x <= c
%   good_flag = 是否识别可信
if nargin<3, tol = 1e-8; end

sign_mode = 'ge';
good_flag = false;

if isempty(planes_t) || isempty(V)
    return;
end

score_ge = 0;   % 对应 c - n'x <= tol
score_le = 0;   % 对应 n'x - c <= tol

for p = 1:size(planes_t,1)
    n = planes_t{p,1};
    c = planes_t{p,2};

    lhs = V * n(:);        % m x 1
    viol_ge = c - lhs;     % ge orientation 的 violation
    viol_le = lhs - c;     % le orientation 的 violation

    score_ge = score_ge + max(0, max(viol_ge) - tol);
    score_le = score_le + max(0, max(viol_le) - tol);
end

if score_ge <= score_le
    sign_mode = 'ge';
    best_score = score_ge;
else
    sign_mode = 'le';
    best_score = score_le;
end

% 只有当某一方向对所有顶点基本成立时，才认为 planes 可信
good_flag = (best_score <= max(1e-8, 100*tol));
end

function v = get_opt(opt,name,default)
if isfield(opt,name) && ~isempty(opt.(name))
    v = opt.(name);
else
    v = default;
end
end

function X = sample_in_hull_dirichlet(V, K)
[m,~] = size(V);
W = rand_dirichlet(m, K);
X = W * V;
end

function W = rand_dirichlet(m, K)
Z = -log(rand(K,m));
W = Z ./ sum(Z,2);
end

function [inside, err, method] = in_hull_convexcombo(V, x, tol)
if nargin<3, tol=1e-8; end
x = x(:);
[m,d] = size(V);
assert(numel(x)==d, 'Dimension mismatch.');

inside = false; err = Inf; method = 'linprog';
if m < d+1
    return;
end

Aeq = [V.'; ones(1,m)];
beq = [x; 1];
lb  = zeros(m,1);

try
    f = zeros(m,1);
    opts = optimoptions('linprog','Display','none');
    [lam,~,exitflag] = linprog(f,[],[],Aeq,beq,lb,[],opts);
    if exitflag>0 && ~isempty(lam)
        r = norm(V.'*lam - x, 2) + abs(sum(lam)-1);
        inside = (r <= tol) && all(lam >= -10*tol);
        err = r;
        return;
    end
catch
end

method = 'lsqlin';
try
    opts = optimoptions('lsqlin','Display','none');
    C = [V.'; ones(1,m)];
    dvec = [x; 1];
    lam = lsqlin(C,dvec,[],[],[],[],lb,[],[],opts);
    r = norm(V.'*lam - x, 2) + abs(sum(lam)-1);
    inside = (r <= tol) && all(lam >= -10*tol);
    err = r;
catch
    inside = false; err = Inf;
end
end

function keep = plane_active_in_box(n,c,box,slack_thr)
xbest = [ (n(1)>=0)*box(1,2)+(n(1)<0)*box(1,1); ...
          (n(2)>=0)*box(2,2)+(n(2)<0)*box(2,1); ...
          (n(3)>=0)*box(3,2)+(n(3)<0)*box(3,1) ];
slack = n.'*xbest - c;
keep  = slack < slack_thr;
end

function m = wd_shrink(a, sc_vec, WD_t, mode, type)
v = (sc_vec(:)'.*a(:)')';

if strcmpi(type, 'soft')
    rho_local = WD_t.rho_soft_t;
else
    rho_local = WD_t.rho_inf_t;
end

if strcmpi(mode, 'combined')
    rho_1 = WD_t.rho_1_t;
    v_abs = abs(v);
    [v_sorted,~] = sort(v_abs,'descend');
    penalty = 0;
    budget = rho_1;
    for k = 1:length(v_sorted)
        if budget <= 1e-9, break; end
        alloc = min(budget, rho_local);
        penalty = penalty + alloc * v_sorted(k);
        budget = budget - alloc;
    end
    m = penalty;
elseif strcmpi(mode, 'l2')
    m = rho_local * norm(v,2);
else
    m = rho_local * norm(v,Inf);
end
end