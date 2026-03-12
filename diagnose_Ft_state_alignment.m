function rpt = diagnose_Ft_state_alignment(sol, x0, csv_file)
% 比较 Ft 对两种状态口径的匹配程度：
%   pre-state : [E(t-1), H(t-1), Pgrid(t)]
%   post-state: [E(t),   H(t),   Pgrid(t)]

if nargin < 3 || isempty(csv_file)
    csv_file = 'WDRO_FOR.csv';
end

[Tbl, FtA, FtB, ft_offset, tmin, tmax] = readFtCSV_autofix_local(csv_file);

N = numel(sol.Pgrid);
rpt = struct();

rpt.t       = (1:N).';
rpt.s_pre   = nan(N,1);
rpt.s_post  = nan(N,1);
rpt.ds      = nan(N,1);   % ds = s_pre - s_post
rpt.row_pre  = nan(N,1);
rpt.row_post = nan(N,1);
rpt.A_pre   = nan(3,N);
rpt.A_post  = nan(3,N);
rpt.b_pre   = nan(N,1);
rpt.b_post  = nan(N,1);

for t = 1:N
    idx = t + ft_offset;
    if idx < 1 || idx > numel(FtA), continue; end
    A = FtA{idx}; b = FtB{idx};
    if isempty(A), continue; end

    % ---------- pre-state ----------
    if t == 1
        z_pre = [x0(1); x0(2); sol.Pgrid(t)];
    else
        z_pre = [sol.Ebat(t-1); sol.Ehv(t-1); sol.Pgrid(t)];
    end

    svec_pre = b - A*z_pre;
    [rpt.s_pre(t), rpt.row_pre(t)] = min(svec_pre);
    if isfinite(rpt.row_pre(t))
        rr = rpt.row_pre(t);
        rpt.A_pre(:,t) = A(rr,:).';
        rpt.b_pre(t)   = b(rr);
    end

    % ---------- post-state ----------
    z_post = [sol.Ebat(t); sol.Ehv(t); sol.Pgrid(t)];
    svec_post = b - A*z_post;
    [rpt.s_post(t), rpt.row_post(t)] = min(svec_post);
    if isfinite(rpt.row_post(t))
        rr = rpt.row_post(t);
        rpt.A_post(:,t) = A(rr,:).';
        rpt.b_post(t)   = b(rr);
    end

    rpt.ds(t) = rpt.s_pre(t) - rpt.s_post(t);
end

valid = isfinite(rpt.s_pre) & isfinite(rpt.s_post);
if any(valid)
    rpt.summary.mean_s_pre    = mean(rpt.s_pre(valid));
    rpt.summary.mean_s_post   = mean(rpt.s_post(valid));
    rpt.summary.mean_ds       = mean(rpt.ds(valid));
    rpt.summary.median_ds     = median(rpt.ds(valid));
    rpt.summary.num_pre_better  = sum(rpt.ds(valid) >  1e-6);
    rpt.summary.num_post_better = sum(rpt.ds(valid) < -1e-6);
    rpt.summary.num_tied        = sum(abs(rpt.ds(valid)) <= 1e-6);
else
    rpt.summary = struct();
end

fprintf('\n========== Ft state-alignment diagnosis ==========\n');
fprintf('Ft CSV t-range = [%g, %g], offset = %d\n', tmin, tmax, ft_offset);

if ~isempty(fieldnames(rpt.summary))
    fprintf('mean slack(pre)   = %.6g\n', rpt.summary.mean_s_pre);
    fprintf('mean slack(post)  = %.6g\n', rpt.summary.mean_s_post);
    fprintf('mean ds=pre-post  = %.6g\n', rpt.summary.mean_ds);
    fprintf('median ds         = %.6g\n', rpt.summary.median_ds);
    fprintf('pre better count  = %d\n', rpt.summary.num_pre_better);
    fprintf('post better count = %d\n', rpt.summary.num_post_better);
    fprintf('tie count         = %d\n', rpt.summary.num_tied);
end

[~,ord] = sort(rpt.ds,'descend');
ord = ord(isfinite(rpt.ds(ord)));
topk = ord(1:min(8,numel(ord)));

fprintf('\nTop times where pre-state fits Ft better:\n');
for k = 1:numel(topk)
    t = topk(k);
    fprintf('t=%2d | s_pre=%10.4f | s_post=%10.4f | ds=%10.4f\n', ...
        t, rpt.s_pre(t), rpt.s_post(t), rpt.ds(t));
    fprintf('     pre : A=[%.4g %.4g %.4g], b=%.4g\n', ...
        rpt.A_pre(1,t), rpt.A_pre(2,t), rpt.A_pre(3,t), rpt.b_pre(t));
    fprintf('     post: A=[%.4g %.4g %.4g], b=%.4g\n', ...
        rpt.A_post(1,t), rpt.A_post(2,t), rpt.A_post(3,t), rpt.b_post(t));
end

figure('Name','Ft state alignment diagnosis','Position',[120 120 1000 420]);
plot(1:N, rpt.s_pre,  '-o', 'LineWidth',1.2); hold on;
plot(1:N, rpt.s_post, '-s', 'LineWidth',1.2);
grid on; box on;
xlabel('t');
ylabel('min(b-Az)');
legend('pre-state [E(t-1),H(t-1),P(t)]', ...
       'post-state [E(t),H(t),P(t)]', ...
       'Location','best');
title('Ft slack under two state semantics');

end

function [Tbl, FtA, FtB, ft_offset, tmin, tmax] = readFtCSV_autofix_local(csv_file)
Tbl = readtable(csv_file);
assert(all(ismember({'t','a_Ebat','a_Ehv','a_Pgrid','b'}, Tbl.Properties.VariableNames)), ...
    'CSV 必须包含列: t, a_Ebat, a_Ehv, a_Pgrid, b');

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