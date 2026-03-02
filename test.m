%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  multi_step_dualcut_reservation_idxfix_robust_relpv.m
%  N=12 回溯 + 次梯度切面 + 6小时预约上界
%  鲁棒校验：每次检查两个极端场景
%    ① Ppv = Ppv_pred * (1 + 5%),  dD = dD_pred - 5
%    ② Ppv = Ppv_pred * (1 - 5%),  dD = dD_pred + 5
%  只有在两个场景都可行时，点才算可行；否则用违反更大的场景生成切面。
%  新增：储能充/放电分离，E 更新含不同效率，充放电“互斥”的线性凸包放松
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear; clc;

%% ---------- 0. 参数 ----------
N      = 12;          dt = 1;
% 原来 eta_es 统一效率 → 拆分为充/放效率
eta_c  = 0.95;        % 充电效率
eta_d  = 0.95;        % 放电效率
eta_ev = 0.95;        % 电动汽车侧效率（保持不变）

E_box   = [0 300];
Pex_box = [-100 100];               
Pes_lim = [-50 50];             
Pev_lim = [0 45];

% 预测误差幅度
PV_REL = 0.05;   % Ppv 的 ±5%（相对当前预测值）
ERR_dD = 5;      % dD 的 ±5（绝对值）

% 扰动序列 w = [Ppv; Ld; dD] (3×N) — 示例

Pv_seq = [0 0 0 0 0 0 10 40 80 120 140 150];
Ld_seq = [60 65 70 80 90 95 100 95 85 75 65 60];
dD_seq = [8 8 10 12 15 18 20 22 18 15 12 10];

%Pv_seq = [10 40 80 120 140 150 145 130 100 70 40 15];
%Ld_seq = [100 95 85 75 65 60 62 65 70 85 95 105];
%dD_seq = [20 22 18 15 12 10 12 15 18 22 28 35];

%Pv_seq = [145 130 100 70 40 15 0 0 0 0 0 0];
%Ld_seq = [70 85 95 105 110 115 110 100 85 70 70 70];
%dD_seq = [18 22 28 35 40 38 32 25 20 15 15 15];

w_seq   = [Pv_seq; Ld_seq; dD_seq];

% 6小时预约上界（长度 N+1，对应 t=0..N）
dD_hist6 = [0 0 2 8 15 10];   % 例子：对应 t=-6,-5,...,-1

% 使用“带历史”的构造函数（若 dD_hist6 为空，将自动回退旧逻辑）
D_upper_full = build_D_upper_6h(dD_seq, N, 6, dD_hist6);

%% ---------- 1. 容器 ----------
Vcell   = cell(N+1,1);   % 时间 t ↔ 索引 t+1
planes  = cell(N+1,1);

%% ---------- 2. 终端时刻 t=N 存到 Vcell{N+1} ----------
D_hi_N       = D_upper_full(N+1);
Vcell{N+1}   = allcomb(E_box, [0 D_hi_N], Pex_box);
planes{N+1}  = hull_to_planes(Vcell{N+1});
if isempty(Vcell{N+1})
    fprintf('Terminal feasible set F_%d is EMPTY. Propagate emptiness to all earlier times.\n', N);
    for tau = 1:N
        Vcell{tau}  = [];
        planes{tau} = {};
    end
    return;
end

%% ---------- 3. 回溯：t = N .. 1 ----------
for t = N:-1:1
    fprintf('\n================  Backward step t = %d  ================\n', t);

    idx_next = t+1;   % 对应时间 t
    idx_prev = t;     % 对应时间 t-1
    if isempty(Vcell{idx_next})
        fprintf('F_%d is EMPTY -> Propagate emptiness to F_%d ... F_0 and stop.\n', t, t-1);
        for tau = 1:idx_prev
            Vcell{tau}  = [];
            planes{tau} = {};
        end
        break;  % 跳出整个 for t 回溯
    end
    % x_t 盒约束
    E2_box   = E_box;
    D2_box   = [0 D_upper_full(t+1)];
    Pex2_box = Pex_box;

    % x_{t-1} 初始盒
    E1_box   = E_box;
    D1_box   = [0 D_upper_full(t)];
    Pex1_box = Pex_box;

    % 初始顶点：存到 Vcell{t}
    Vcell{idx_prev} = allcomb(E1_box, D1_box, Pex1_box);

    % 本步扰动（预测值）
    w = w_seq(:,t);

    % 迭代切割
    MAX_ITER = 200; iter = 0;
    while iter < MAX_ITER
        iter = iter + 1; allFeasible = true;
        fprintf('-- iter %-3d  |V|=%d\n', iter, size(Vcell{idx_prev},1));

        for v = 1:size(Vcell{idx_prev},1)
            xprev = Vcell{idx_prev}(v,:).';

            % planes{idx_next} 是“下一时刻 t”的继承面
            [ok,n,c,psl_worst,which_s,psl_s] = dualFeas_subgrad_robust( ...
                    xprev, w, PV_REL, ERR_dD, eta_c, eta_d, eta_ev, dt, ...
                    Pes_lim, Pev_lim, E2_box, D2_box, Pex2_box, planes{idx_next});

            if ok
                % 两个极端场景都可行
                continue;
            end

            d_bad = n.'*xprev - c;
            fprintf('   ✘ v=%-3d xprev=%s  worst Psl=%.4g (scen=%d; Psl=[%.4g, %.4g])  (d_bad=%.4g)\n', ...
                    v, mat2str(xprev.',5), psl_worst, which_s, psl_s(1), psl_s(2), d_bad);

            V_before           = Vcell{idx_prev};
            Vcell{idx_prev}    = cutPoly(Vcell{idx_prev}, n, c);

            if size(Vcell{idx_prev},1) >= 4
                try
                    K = convhulln(Vcell{idx_prev});
                    Vcell{idx_prev} = unique(Vcell{idx_prev}(unique(K),:), 'rows');
                catch
                end
            end
            fprintf('      after cut |V| %d -> %d\n', size(V_before,1), size(Vcell{idx_prev},1));
            allFeasible = false;
            break;
        end

        if allFeasible, break; end
    end

    % 更新 t-1 的继承面：planes{t}
    if size(Vcell{idx_prev},1) >= 4
        planes{idx_prev} = hull_to_planes(Vcell{idx_prev});
    else
        planes{idx_prev} = {};
    end

    fprintf('Converged at t=%d: |V(t-1)| = %d\n', t, size(Vcell{idx_prev},1));
end
%% === 导出 3D 运行域不等式到 CSV（Ax <= b；x=[E, D, Pex]） ===
rows3d = {};
for tt = 0:N
    P = planes{tt+1};  % F_t 的半空间集合 {n,c}，满足 n'*x >= c
    if isempty(P), continue; end
    for p = 1:size(P,1)
        n = P{p,1}; c = P{p,2};   % n:3x1, c:scalar
        a = -n(:).';              % 变换为 a*x <= b，其中 a=-n'
        b = -c;                   %                   b=-c
        % 记录：t, a_E, a_D, a_Pex, b
        rows3d(end+1, :) = {tt, a(1), a(2), a(3), b}; %#ok<AGROW>
    end
end

if ~isempty(rows3d)
    T3 = cell2table(rows3d, 'VariableNames', {'t','a_E','a_D','a_Pex','b'});
    writetable(T3, 'region_reservation1_6.csv');
    fprintf('已保存 3D 运行域不等式到文件：region_reservation1_6.csv\n');
else
    fprintf('注意：3D 运行域无可导出的半空间（planes 为空）。\n');
end

%% ---------- 4. 绘图：每个时段一个子图，统一窗口 ----------
figure('Name','Feasible Regions (per time step)','Position',[100 100 1400 800]);

rows = 3; cols = 5;   % t=0..12 共 13 张
allPts = vertcat(Vcell{:});
if isempty(allPts), allPts = [0 0 0]; end
xlim_all = [min(allPts(:,1)) max(allPts(:,1))];
ylim_all = [min(allPts(:,2)) max(allPts(:,2))];
zlim_all = [min(allPts(:,3)) max(allPts(:,3))];

for tt = 0:N
    Vpoly = Vcell{tt+1};
    subplot(rows, cols, tt+1); hold on; box on; grid on;
    view(135,28); xlabel('SOC'); ylabel('D'); zlabel('P_{ex}');
    title(sprintf('t = %d', tt)); axis vis3d; axis tight;
    xlim(xlim_all); ylim(ylim_all); zlim(zlim_all);

    if isempty(Vpoly)
        text(0.3,0.5,0.5,'∅','Units','normalized','FontSize',14);
        continue;
    end

    % 凸包
    if size(Vpoly,1) >= 4
        try
            K = convhulln(Vpoly);   % f×3
        catch
            K = [];
        end
    else
        K = [];
    end

    % 半透明面 + 黑色骨架线
    if ~isempty(K)
        trisurf(K, Vpoly(:,1), Vpoly(:,2), Vpoly(:,3), ...
            'FaceColor',[0.2 0.6 1], 'FaceAlpha',0.25, 'EdgeColor','none');
        E = planar_boundary_edges(Vpoly, K);   % 返回的是 Nx2 的顶点索引
        for e = 1:size(E,1)
            idx = E(e,:);
            plot3(Vpoly(idx,1), Vpoly(idx,2), Vpoly(idx,3), 'k-', 'LineWidth', 0.8);
        end
    end
    scatter3(Vpoly(:,1), Vpoly(:,2), Vpoly(:,3), 18, 'k', 'filled');
end
for k = (N+2):(rows*cols)
    subplot(rows,cols,k); axis off;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ↓↓↓ 函数区 ↓↓↓
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function D_upper_full = build_D_upper_6h(dD_seq, N, H, dD_hist)
% 构造 6 小时预约上界 D_upper_full（长度 N+1，对应 t=0..N）
% - 若提供 dD_hist (长度>=H)，表示窗口前的 H 小时历史新增待充序列，记为 dD(-H..-1)
%   此时：
%     D_upper_full(t) = sum_{i=t-H+1}^{t} dD(i)，t=0..N，
%     其中 i<=0 的位置由 dD_hist 提供（i=-H..-1），i>=1 的位置由 dD_seq 提供（i=1..N）。
%   特别地，t=0 时 D_upper_full(0)=sum(dD_hist)，即起点上界由历史 6 小时决定。
% - 若不提供 dD_hist，则回退为“窗口内”旧逻辑（与你当前版本一致）。

    d = dD_seq(:);

    if nargin < 4 || isempty(dD_hist)
        % —— 回退到旧逻辑（仅用窗口内 dD_seq）——
        Dt0    = cumsum(d);          % 1..N
        Dt_min = zeros(N,1);
        for k = 1:N
            if k > H
                Dt_min(k) = sum(d(1:k-H));
            end
        end
        D_bar         = Dt0 - Dt_min;      % 1..N 的滑动和
        D_upper_full  = [0; D_bar];        % t=0..N，对应索引 1..N+1
    else
        % —— 新逻辑：把历史 H 小时拼到前面，做长度 H 的滑动和 —— 
        h = dD_hist(:);
        assert(numel(h) >= H, 'dD_hist 的长度必须至少为 H（例如 H=6）。');
        h   = h(end-H+1:end);          % 只用最近 H 个历史值（-H..-1）
        ext = [h; d];                  % 长度 H+N，对应 i=-H..-1, 1..N

        % 对 t=0..N：取 ext 的最后 H 个元素的和（以 t=0 对应 ext(1:H)）
        D_upper_full = zeros(N+1,1);
        for k = 0:N
            % 结束下标 = H+k；开始下标 = (H+k)-H+1 = k+1
            D_upper_full(k+1) = sum( ext(k+1 : H+k) );
        end
    end

    % 物理上界保守处理：非负
    D_upper_full = max(D_upper_full, 0);

    % 保持与你原代码一致的“终端时刻”钳制（如不需要可去掉）
    D_upper_full(end) = min(max(D_upper_full(end),0), 100);   % 可按需修改上限
end

% ----------- Robust wrapper: 两个极端场景都可行才算可行 ---------------
function [ok,n,c,psl_worst,which_s,psl_s] = dualFeas_subgrad_robust( ...
        xprev, w, PV_REL, ERR_dD, eta_c, eta_d, eta_ev, dt, ...
        Pes_lim, Pev_lim, E2_box, D2_box, Pex2_box, planes_next)

    % Ppv 的相对误差：±5% * |Ppv_pred|
    pv_err = PV_REL * abs(w(1));

    % 两个极端场景：
    % ① Ppv ↑5%，dD ↓5
    w1 = [w(1)+pv_err;  w(2);  w(3)-ERR_dD];
    % ② Ppv ↓5%，dD ↑5
    w2 = [w(1)-pv_err;  w(2);  w(3)+ERR_dD];

    [ok1,n1,c1,psl1] = dualFeas_subgrad_single(xprev, w1, eta_c, eta_d, eta_ev, dt, ...
                                 Pes_lim, Pev_lim, E2_box, D2_box, Pex2_box, planes_next);
    [ok2,n2,c2,psl2] = dualFeas_subgrad_single(xprev, w2, eta_c, eta_d, eta_ev, dt, ...
                                 Pes_lim, Pev_lim, E2_box, D2_box, Pex2_box, planes_next);

    ok = ok1 && ok2;                 % 两场景都可行，才整体可行
    psl_s = [psl1; psl2];

    if ok
        n=[]; c=[]; psl_worst=0; which_s=0;
        return;
    end

    % 选择“违反更大”的场景来切
    if psl1 >= psl2
        n = n1; c = c1; psl_worst = psl1; which_s = 1;
    else
        n = n2; c = c2; psl_worst = psl2; which_s = 2;
    end
end

% ----------- 单场景 Phase-I 次梯度切面（改为充/放分离） -----------------
% ----------- 单场景 Phase-I 次梯度切面（含 P_curt） -----------------
function [ok,n,c,psl] = dualFeas_subgrad_single(xprev, w, eta_c, eta_d, eta_ev, dt, ...
                                                Pes_lim, Pev_lim, E2_box, D2_box, Pex2_box, planes_next)
    % 决策变量
    P_ch   = sdpvar(1);   % 充电功率 ≥0
    P_dis  = sdpvar(1);   % 放电功率 ≥0
    P_ev   = sdpvar(1);   % 车辆侧功率 ≥0
    P_curt = sdpvar(1);   % 弃光功率 ≥0   <<<<<< 新增
    u      = sdpvar(1);   % 互斥“模式”变量 ∈[0,1]（线性放松）
    x      = sdpvar(3,1);
    Psl    = sdpvar(1);

    % 从 Pes_lim 推出充/放最大值（若 Pes_lim=[-100,100] → 两者上限皆为 100）
    Pes_ch_max  = max(0,  Pes_lim(2));
    Pes_dis_max = max(0, -Pes_lim(1));

    % 当前场景的可弃光上界（常数，因为 w 已在场景内固定）
    Ppv_s   = max(0, w(1));          % 保险：防负
    Pcurt_u = 0.20 * Ppv_s;          % 0 ~ 10%*Ppv

    % -------- 基础等式（以两条不等式 + Psl 表示）--------
    % 1) SOC（能量）更新：E_t - E_{t-1} = eta_c*P_ch*dt - (1/eta_d)*P_dis*dt
    % 2) D 更新：D_t - D_{t-1} = dD - eta_ev*P_ev*dt
    % 3) 功率平衡：xprev(3) - Ld + (P_dis - P_ch) - P_ev + (Ppv - P_curt) = 0
    g = [ x(1)-xprev(1) - (eta_c*P_ch*dt - (1/eta_d)*P_dis*dt);  % E 正向
         -x(1)+xprev(1) + (eta_c*P_ch*dt - (1/eta_d)*P_dis*dt);  % E 反向
           x(2)-xprev(2)-w(3)+eta_ev*P_ev*dt;                    % D 正向
         -x(2)+xprev(2)+w(3)-eta_ev*P_ev*dt;                    % D 反向
           xprev(3)-w(2) + (P_dis - P_ch) - P_ev + (w(1) - P_curt);   % 功率平衡 正向
         -xprev(3)+w(2) - (P_dis - P_ch) + P_ev - (w(1) - P_curt)];   % 功率平衡 反向
    F_base = (g <= Psl);

    % -------- 状态盒约束 --------
    F_box = [ x(1)-E2_box(2)<=Psl; -x(1)+E2_box(1)<=Psl;
              x(2)-D2_box(2)<=Psl; -x(2)+D2_box(1)<=Psl;
              x(3)-Pex2_box(2)<=Psl; -x(3)+Pex2_box(1)<=Psl];

    % -------- 控制与互斥（线性放松）--------
    % 下界：≥0  用 -var <= Psl；上界：≤max 用 var <= max + Psl
    F_ctrl = [ -P_ch   <= Psl;                P_ch   <= Pes_ch_max  + Psl;
               -P_dis  <= Psl;                P_dis  <= Pes_dis_max + Psl;
               -P_ev   <= Psl;                P_ev   <= Pev_lim(2)  + Psl;
               -P_curt <= Psl;                P_curt <= Pcurt_u     + Psl;   % <<<<<< 新增：0 ~ 0.1*Ppv
               -u      <= Psl;                u      <= 1 + Psl;     Psl >= 0;
               % 互斥凸包放松：u≈1 → 允许充电，u≈0 → 允许放电
               P_ch  <= u*Pes_ch_max  + Psl;
               P_dis <= (1-u)*Pes_dis_max + Psl ];

    % -------- 继承面 --------
    F_plane = [];
    for p = 1:size(planes_next,1)
        F_plane = [F_plane; planes_next{p,1}'*x >= planes_next{p,2}];
    end

    % 求解 Phase-I：min Psl
    F   = [F_base; F_box; F_ctrl; F_plane];
    opts= sdpsettings('solver','cplex','verbose',0);
    sol = optimize(F, Psl, opts); %#ok<NASGU>

    psl = value(Psl);
    ok  = (psl <= 1e-6);
    if ok, n=[]; c=[]; return; end

    % 提取对偶并生成切面（仅依赖 F_base，对 xprev 的梯度与原版一致）
    gamma = value(dual(F_base)); gamma = max(gamma,0);
    % 对 xprev 的梯度：与 F_base 的 6 条约束一一对应
    Cprev = [-1 0 0; 1 0 0; 0 -1 0; 0 1 0; 0  0 1; 0 0 -1];
    gsub  = Cprev.' * gamma;
    n     = -gsub;
    c     = -gsub.' * xprev + psl;  % d_bad = -psl < 0
end


function planes = hull_to_planes(V)
    planes = {};
    if size(V,1) < 4, return; end
    try, K = convhulln(V); catch, return; end
    ctr = mean(V,1).'; tol_merge = 1e-9;
    for i = 1:size(K,1)
        tri = V(K(i,:),:);
        e1  = tri(2,:) - tri(1,:);
        e2  = tri(3,:) - tri(1,:);
        n0  = cross(e1, e2);  nn = norm(n0);
        if nn < 1e-12, continue; end
        n = (n0./nn).';  c = n.'*tri(1,:).';
        if (n.'*ctr - c) < 0, n=-n; c=-c; end
        merged=false;
        for j=1:size(planes,1)
            nj=planes{j,1}; cj=planes{j,2};
            if norm(n-nj) < tol_merge && abs(c-cj) < 1e-6, merged=true; break; end
        end
        if ~merged, planes(end+1,:) = {n,c}; end %#ok<AGROW>
    end
end

function Vnew = cutPoly(V, n, c)
    % 仅在凸包外边界的边上做截交，避免 O(n^2) 伪交点
    % 并在切后用 convhulln 立刻收缩顶点，杜绝“顶点爆炸”回退

    if isempty(V)
        Vnew = V; return;
    end

    scale = max(1, max(abs(V),[],'all'));
    tol   = 1e-9 * scale;        % 适当放宽容差，减少病态交点

    d = V*n - c;

    % 三种边界情况
    if all(d >= -tol)                     % 全部在可行侧
        Vnew = V; return;
    elseif all(d <= tol)                  % 全部被切掉
        Vnew = []; return;
    end

    % 先保留可行侧顶点
    V_keep = V(d >= -tol, :);

    % 仅用“凸包外边界”的边进行截交
    try
        K = convhulln(V);                 % f×3
        edges = sort([K(:,[1 2]); K(:,[1 3]); K(:,[2 3])], 2);
        edges = unique(edges, 'rows');    % 每条外边界边只出现一次
    catch
        % 极端退化时兜底：仍可能退化成 O(n^2)，但一般不会触发
        edges = nchoosek(1:size(V,1),2);
    end

    % 计算与切平面的交点（仅对跨越平面的外边界边）
    inters = [];
    for k = 1:size(edges,1)
        i = edges(k,1); j = edges(k,2);
        di = d(i); dj = d(j);
        if di*dj < -tol^2          % 严格跨越
            t = di/(di - dj);
            P = V(i,:) + t*(V(j,:)-V(i,:));
            inters = [inters; P]; %#ok<AGROW>
        end
    end

    % 合并：可行侧顶点 + 新交点
    Vcand = unique([V_keep; inters], 'rows');

    % 立刻收缩为“真正的凸包顶点”，避免顶点数激增
    if size(Vcand,1) >= 4
        try
            Kh = convhulln(Vcand);
            Vnew = unique(Vcand(unique(Kh),:), 'rows');
        catch
            % 极少数退化情形（共面/共线），直接返回去重后的候选
            Vnew = Vcand;
        end
    else
        Vnew = Vcand;
    end

    % 保险：若仍异常膨胀，则轻微“深切”并重建（极少触发）
    if size(Vnew,1) > 4*size(V,1)
        c_deep = c + 1e-4*scale;        % 向内推进一点点
        d2 = V*n - c_deep;
        V_keep2 = V(d2 >= -tol, :);

        inters2 = [];
        for k = 1:size(edges,1)
            i = edges(k,1); j = edges(k,2);
            di = d2(i); dj = d2(j);
            if di*dj < -tol^2
                t = di/(di - dj);
                P = V(i,:) + t*(V(j,:)-V(i,:));
                inters2 = [inters2; P]; %#ok<AGROW>
            end
        end
        Vcand2 = unique([V_keep2; inters2], 'rows');
        try
            Kh2 = convhulln(Vcand2);
            Vnew2 = unique(Vcand2(unique(Kh2),:), 'rows');
            if size(Vnew2,1) < size(Vnew,1)
                Vnew = Vnew2;
            end
        catch
            % 仍不收缩则保留 Vnew（通常已足够）
        end
    end
end


function M = allcomb(a,b,c)
    [A,B,C] = ndgrid(a,b,c);  M = [A(:) B(:) C(:)];
end

function E = planar_boundary_edges(V, K, tol_n, tol_c)
% 从三角面 K（convhulln 输出）中，合并共面三角形，并返回每个共面组的外边界边集
% 仅在每个共面组内出现 1 次的边会被保留（内部对角线出现 2 次，被删除）
% V: m×3 顶点坐标；K: f×3 三角面顶点索引
% tol_n, tol_c：法向/截距的合并阈值（可省略，自动给默认值）

    if nargin < 3 || isempty(tol_n), tol_n = 1e-9; end
    if nargin < 4 || isempty(tol_c)
        scale = max(1, max(abs(V),[],'all'));
        tol_c = 1e-8 * scale;
    end

    % 质心用于统一法向指向（朝外/朝内的一致性）
    ctr = mean(V,1).';

    % --- 逐三角计算平面 (n, c)，法向单位化并朝向统一 ---
    F = size(K,1);
    n_list = zeros(F,3);
    c_list = zeros(F,1);
    valid  = true(F,1);
    for i = 1:F
        tri = V(K(i,:),:);
        e1 = tri(2,:) - tri(1,:);
        e2 = tri(3,:) - tri(1,:);
        n  = cross(e1,e2);
        nn = norm(n);
        if nn < 1e-12
            valid(i) = false;  % 退化三角面，跳过
            continue;
        end
        n = (n./nn).';             % 3×1
        c = n.' * tri(1,:).';      % 标量
        if (n.'*ctr - c) < 0       % 方向朝“外侧”
            n = -n; c = -c;
        end
        n_list(i,:) = n.';
        c_list(i)   = c;
    end
    K  = K(valid,:);               % 去掉退化面
    n_list = n_list(valid,:);
    c_list = c_list(valid);
    F = size(K,1);

    % --- 按 (n,c) 近似相同分组（共面三角形归为一组） ---
    groups = {};   % 每组存三角面索引
    n_ref  = [];   % 每组参考法向
    c_ref  = [];   % 每组参考截距
    for i = 1:F
        n = n_list(i,:).';
        c = c_list(i);
        assigned = false;
        for g = 1:numel(groups)
            if norm(n - n_ref(:,g)) < tol_n && abs(c - c_ref(g)) < tol_c
                groups{g}(end+1) = i; %#ok<AGROW>
                assigned = true; break;
            end
        end
        if ~assigned
            groups{end+1} = i; %#ok<AGROW>
            n_ref(:,end+1) = n; %#ok<AGROW>
            c_ref(end+1)   = c; %#ok<AGROW>
        end
    end

    % --- 在每个共面组内只保留“出现一次”的边（外边界），去掉对角线 ---
    E_all = [];
    for g = 1:numel(groups)
        Kg   = K(groups{g},:);
        edges_g = sort([Kg(:,[1 2]); Kg(:,[1 3]); Kg(:,[2 3])], 2);
        [edges_u, ~, ic] = unique(edges_g, 'rows', 'stable');
        cnt = accumarray(ic, 1);
        boundary = edges_u(cnt == 1, :);  % 只出现一次 → 外边界
        E_all = [E_all; boundary]; %#ok<AGROW>
    end

    % 跨组汇总后再唯一化（一个“折线棱”会作为两个共面组的外边界出现两次）
    if isempty(E_all)
        E = zeros(0,2);
    else
        E = unique(E_all, 'rows');
    end
end

