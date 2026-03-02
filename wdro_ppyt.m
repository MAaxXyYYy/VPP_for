function region_reservation_WDRO_10MW_Final()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  region_reservation_WDRO_10MW_Final.m
%  内核：10MW级参数 + 分级鲁棒 (Split-Rho)
%  外壳：完全复刻 WD24h_hvac.m 的 CLI 输出、UI 绘图风格及数据保存
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ======================== 0) 参数与日序列（10MW 级） =================
clear; clc; rng(1);
global DEBUG_T_PRINTED; 
% ---------- 基本 ----------
N    = 24;            
dt   = 1.0;           
hr   = 0:(N-1);       

% ---------- 1. PCC (20MW) ----------
Pimp_max  = 16000;    
Pexp_max  = 14000;    
Pgrid_box = [-Pexp_max, Pimp_max];
Rgrid     = 10000;    

% ---------- 2. BESS (5MW/10MWh) ----------
eta_c    = 0.95;
eta_d    = 0.95;
Ebat_box = [500 20000];   
Pch_max  = 5000;          
Pdis_max = 5000;          

% ---------- 3. HVAC (5MW 聚合) ----------
rho_hv = 0.94;        
eta_hv = 3.50;
Phv_max = 5000;       
T_ref = 30;           
C_th  = 6000;         % [关键] 热容适配 5MW
is_day   = (hr>=8 & hr<=18);    
is_even  = (hr>=19 & hr<=22);   
is_night = ~is_day & ~is_even; 

Tmin = zeros(1,N); Tmax = zeros(1,N);
Tmin(is_day)   = 24.0;  Tmax(is_day)   = 26.0;  
Tmin(is_even)  = 24.0;  Tmax(is_even)  = 28.0;  
Tmin(is_night) = 25.0;  Tmax(is_night) = 29.0;  
Ehv_min = C_th * (T_ref - Tmax);           
Ehv_max = C_th * (T_ref - Tmin);
Ehv_min = smoothdata(Ehv_min,'movmean',3);
Ehv_max = smoothdata(Ehv_max,'movmean',3);
Eh_box  = [ max(0, floor(min(Ehv_min)-200)), ceil(max(Ehv_max)+200) ]; 

H_day    =  -350 * exp(-0.5*((hr-15)./3.0).^2);
H_morn   =  +50  * exp(-0.5*((hr-6 )./2.5).^2);
H_tail   =  -40  * exp(-0.5*((hr-19)./1.5).^2); 
H_seq    = H_morn + H_day + H_tail;

% ---------- 4. EV (4MW 站) ----------
Cev_box   = [0 4500];          
Pev_sta   = 4000;              
Cev_floor = 1500;              
Cev_amp   = 2500;              
shape = zeros(size(hr)); mask = (hr>=7 & hr<=22);
shape(mask) = sin( (pi/(22-7)) * (hr(mask)-7) );
boost = ones(size(hr));
boost(hr>=11 & hr<=16) = 1.15;                  
Cev_cap = (Cev_floor + Cev_amp .* shape) .* boost;   
Cev_cap = min(max(Cev_cap, Cev_box(1)), Cev_box(2));
beta_ev = 0.08*ones(1,N);     
beta_ev(is_day)  = 0.42;      
beta_ev(is_even) = 0.12;      
Lev_seq = beta_ev .* Cev_cap; 

% ---------- 5. PV/WT/Load ----------
alpha_pv = 0.35;
alpha_wt = 0.35;

pv_peak = 16500;  mu = 12.3; sig = 3.1;
Pv_seq  = pv_peak * exp(-0.5*((hr-mu)/sig).^2);
Pv_seq(hr<6 | hr>19) = 0;

wt_base = 5000; wt_amp = 1500;
Wt_seq = wt_base + wt_amp * sin(2*pi*(hr-3)/24);
Wt_seq = Wt_seq + 1500 * exp(-0.5*((hr-21)/1.3).^2);
Wt_seq = max(Wt_seq, 2000); 

ld_base = 7500;
ld_morn_amp = 3000;  ld_morn_mu = 8;    ld_morn_sig = 2.1;
ld_even_amp = 4000;  ld_even_mu = 19.2; ld_even_sig = 2.3;
ld_mid_val  = -500;  ld_mid_mu  = 13;   ld_mid_sig  = 2.0;
Ld_seq = ld_base ...
       + ld_morn_amp * exp(-0.5*((hr-ld_morn_mu)./ld_morn_sig).^2) ...
       + ld_even_amp * exp(-0.5*((hr-ld_even_mu)./ld_even_sig).^2) ...
       + ld_mid_val  * exp(-0.5*((hr-ld_mid_mu )./ld_mid_sig ).^2);

% ---------- 6. WDRO  ----------
WD.Nsamp = 120;
WD.scale = 'mad';      

% [关键]：适中的 rho，既不重合也不崩盘
WD.rho_hard = 0.6;    
WD.rho_soft = 0.4;    

% [关键]：大幅增加基础不确定性 (特别是负荷和风电，解决夜间重合问题)
WD.sig_rel_pv = 0.25;  % 光伏波动 25% (适中)
WD.sig_rel_wt = 0.25;  % 风电波动 30% (加大，原来0.12)
WD.sig_abs_ld = 1500 ;  % 负荷波动 2500 kW (大幅加大，原来800)

% 其他微调
WD.sig_abs_ce = 800;   
WD.sig_abs_h  = 80;    
WD.sig_abs_lev= 1000;   
% R 矩阵保持不变...
WD.R = [ 1.00  0.25 -0.40  0.10  0.00;
         0.25  1.00 -0.25  0.05  0.00;
        -0.40 -0.25  1.00  0.25 -0.20;
         0.10  0.05  0.25  1.00  0.00;
         0.00  0.00 -0.20  0.00  1.00 ];
DUAL_NORM   = 'linf';   
USE_WD_CTRL = true;     

% ---------- 序列体检 ----------
w_seq = [ Pv_seq; Wt_seq; Ld_seq; Cev_cap; H_seq; Lev_seq ];
EV_max = min(Cev_cap, Pev_sta);      
EV_min = Lev_seq;
Pgrid_min = Ld_seq + EV_min - Pdis_max - Pv_seq - Wt_seq;
Pgrid_max = Ld_seq + Phv_max + Pch_max + EV_max ...
          + alpha_pv*Pv_seq + alpha_wt*Wt_seq - Pv_seq - Wt_seq;
imp_ok = all(Pgrid_min <= Pimp_max + 1e-9);
exp_ok = all(Pgrid_max >= -Pexp_max - 1e-9);
if ~(imp_ok && exp_ok)
    % 仅做提示，不报错，依靠 WDRO 收缩
    warning('序列存在越限风险，将依靠 WDRO 求解。');
else
    fprintf('[序列体检] OK  ——  max(Pgrid_{min})=%.2f  ≤?  Pimp_{max}=%g\n', ...
             max(Pgrid_min), Pimp_max);
    fprintf('                  min(Pgrid_{max})=%.2f  ≥? -Pexp_{max}=%g\n', ...
             min(Pgrid_max), -Pexp_max);
end

[scriptPath, ~, ~] = fileparts(mfilename('fullpath'));
if isempty(scriptPath), scriptPath = pwd; end
fprintf('[路径] 文件将保存在: %s\n', scriptPath);

%% ======================== 1) 稳态化/求解器 =============================
FEAS_TOL  = 5e-3;
CUT_MIN   = 1e-2;
CUT_DEEP  = 0.35;
MERGE_TOL = 1e-6;
V_CAP     = 64;
SOLVER = 'cplex'; 
opt = sdpsettings('solver',SOLVER,'verbose',0,'cachesolvers',1);
switch SOLVER
    case 'cplex', opt.cplex.display = 0; opt.cplex.timelimit = 3;
    case 'gurobi', opt.gurobi.OutputFlag = 0; opt.gurobi.TimeLimit = 3;
end

%% ======================== 2) 容器 ======================================
Vcell  = cell(N+1,1);
planes = cell(N+1,1);
WDDBG.eps = nan(6,N);     
WDDBG.sc  = nan(6,N);      
WDDBG.Xi  = cell(1,N);

%% ======================== 3) 终端集合初始化 (t = N) ====================
Vcell{N+1}  = allcomb(Ebat_box, [min(Ehv_min) max(Ehv_max)], Pgrid_box);
planes{N+1} = hull_to_planes(Vcell{N+1}, MERGE_TOL);
if isempty(Vcell{N+1})
    fprintf('Terminal feasible set F_%d is EMPTY. Propagate emptiness.\n', N);
    for tau = 1:N, Vcell{tau} = []; planes{tau} = {}; end
    return;
end

%% ======================== 4) 回溯：t = N..1 ============================
DEBUG_T_PRINTED = containers.Map('KeyType','double','ValueType','logical');
for t = N:-1:1
    fprintf('\n================  Backward step t = %d  ================\n', t);
    idx_next = t+1;
    idx_prev = t;
    if isempty(Vcell{idx_next})
        fprintf('F_%d is EMPTY -> Propagate emptiness to F_%d ... F_0 and stop.\n', t, t-1);
        for tau = 1:idx_prev, Vcell{tau} = []; planes{tau} = {}; end
        break;
    end
    
    Ebat2_box  = Ebat_box;
    Eh2_box    = [Ehv_min(t), Ehv_max(t)];    
    Pgrid2_box = Pgrid_box;
    Vcell{idx_prev} = allcomb(Ebat2_box, Eh2_box, Pgrid_box);
    
    % [修正] 索引对齐：
    w_nom = w_seq(:,t);
    
    % WD 采样
    Pv_box  = [0, max(Pv_seq)*1.2];
    Wt_box  = [0, max(Wt_seq)*1.2];
    Ld_box  = [min(Ld_seq)*0.8, max(Ld_seq)*1.2];
    Ce_box  = Cev_box;
    H_box   = [min(H_seq)-50, max(H_seq)+50];
    Lev_box = [0, Pev_sta];
    
    Xi = wd_local_synth(w_nom.', WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box); 
    sc_vec  = wd_scale_from_samples(Xi, w_nom.', WD);  
    
    WDDBG.eps(:,t) = WD.rho_hard * sc_vec; 
    WDDBG.sc(:,t)  = sc_vec(:);
    WDDBG.Xi{t}    = Xi;
    
    planes_next_active = {};
    if ~isempty(planes{idx_next})
        box_now = [Ebat2_box; Eh2_box; Pgrid2_box];
        for p = 1:size(planes{idx_next},1)
            n = planes{idx_next}{p,1}; c = planes{idx_next}{p,2};
            if plane_active_in_box(n, c, box_now, 5) 
                planes_next_active(end+1,:) = {n,c}; %#ok<AGROW>
            end
        end
    end
    
    % 迭代切割
    MAX_ITER = 50; iter = 0;
    while iter < MAX_ITER
        iter = iter + 1;
        % [恢复] 原始 CLI 格式
        fprintf('-- iter %-3d  |V|=%d\n', iter, size(Vcell{idx_prev},1));
        allFeasible = true;
        for v = 1:size(Vcell{idx_prev},1)
            xprev = Vcell{idx_prev}(v,:).';
            % 传递 WD 结构体
            vio = dualFeas_vio_wdro(t, ...
                    xprev, w_nom, sc_vec, WD, DUAL_NORM, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, ...
                    Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt);
            
            if vio <= FEAS_TOL, continue; end
            
            [~, n, c, psl_here] = dualFeas_subgrad_wdro(t, ...
                    xprev, w_nom, sc_vec, WD, DUAL_NORM, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, ...
                    Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt);
            
            d_bad = n.'*xprev - c;
            
            % [恢复] 详细打印
            fprintf('    ✘ v=%-3d xprev=%s  worst Psl=%.4g  (d_bad=%.4g)\n', ...
                     v, mat2str(xprev.',5), max(vio,psl_here), d_bad);
            
            c = c + CUT_DEEP * max(vio, psl_here);
            V_before = Vcell{idx_prev};
            
            Vcell{idx_prev} = cutPoly(Vcell{idx_prev}, n, c, MERGE_TOL);
            
            if size(Vcell{idx_prev},1) >= 4
                try, K = qhull3(Vcell{idx_prev}); Vcell{idx_prev} = unique(Vcell{idx_prev}(unique(K),:),'rows'); catch, end
            end
            if size(Vcell{idx_prev},1) > V_CAP
                Vcell{idx_prev} = reconvexify_dir(Vcell{idx_prev}, V_CAP);
            end
            
            % [恢复] 详细打印
            fprintf('      after cut |V| %d -> %d\n', size(V_before,1), size(Vcell{idx_prev},1));
            
            allFeasible = false;
            break; 
        end
        drawnow limitrate nocallbacks; pause(0);
        if allFeasible || size(Vcell{idx_prev},1)==0, break; end
        
        if ~allFeasible && size(Vcell{idx_prev},1)>0
             mx = -inf;
             for vv=1:size(Vcell{idx_prev},1)
                mx = max(mx, dualFeas_vio_wdro(t, ...
                    Vcell{idx_prev}(vv,:).', w_nom, sc_vec, WD, DUAL_NORM, ...
                    eta_c, eta_d, rho_hv, eta_hv, dt, ...
                    Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
                    alpha_pv, alpha_wt, ...
                    Ebat2_box, Eh2_box, Pgrid2_box, planes_next_active, USE_WD_CTRL, opt));
             end
             if mx <= CUT_MIN, break; end
        end
    end
    
    if size(Vcell{idx_prev},1) >= 4
        planes{idx_prev} = hull_to_planes(Vcell{idx_prev}, MERGE_TOL);
    else
        planes{idx_prev} = {};
    end
    % [恢复] 详细打印
    fprintf('Converged at t=%d: |V(t-1)| = %d\n', t, size(Vcell{idx_prev},1));
end

%% ======================== 5) 导出 CSV ==================================
rows3d = {};
for tt = 0:N
    P = planes{tt+1};
    if isempty(P), continue; end
    for p = 1:size(P,1)
        n = P{p,1}; c = P{p,2};
        a = -n(:).';  b = -c;          
        rows3d(end+1,:) = {tt, a(1), a(2), a(3), b}; %#ok<AGROW>
    end
end
if ~isempty(rows3d)
    T3 = cell2table(rows3d,'VariableNames',{'t','a_Ebat','a_Ehv','a_Pgrid','b'});
    output_csv_file = fullfile(scriptPath, 'WDRO_FOR.csv');
    writetable(T3, output_csv_file);
    fprintf('已保存 3D 运行域 (10MW): %s\n', output_csv_file);
else
    fprintf('注意：无可导出的半空间（planes 为空）。\n');
end

%% ======================== 6) 可视化（PPT 6子图·科技蓝版） =================
% 说明：2x3 布局，蓝色系配色，统一坐标轴，适合学术汇报

% 1. 选择6个关键时刻 (Key Moments) 来讲述完整的“日内演变故事”
% t=2 (夜间谷荷), t=8 (早高峰/光伏爬坡), t=12 (正午光伏最大/域最广)
% t=16 (光伏消退), t=19 (晚高峰/域收缩), t=22 (夜间恢复)
key_hours = [2, 8, 12, 16, 19, 22]; 
rows = 2; cols = 3;

% 2. PPT 主题配色 (科技蓝风格)
BG_FIG  = [1.0 1.0 1.0];      % 纯白背景 (PPT 融合度最高)
% 科技蓝填充 (Deep Sky Blue 变体)
LAV     = [0.05 0.45 0.75];   
% 深蓝边框 (增强轮廓感)
EDG     = [0.00 0.20 0.40];   
FA      = 0.35;               % 面透明度 (通透感)
EA      = 0.60;               % 边框透明度

figure('Name','Dynamic Operating Regions (6 Snapshots)','Position',[50 50 1400 800], 'Color', BG_FIG); 

% 3. 获取全局坐标轴范围 (关键：锁定标尺，才能看出大小变化)
allPts = vertcat(Vcell{:}); 
if isempty(allPts), allPts = [0 0 0]; end
margin = 0.1;
x_lim = [min(allPts(:,1)), max(allPts(:,1))]; dx = diff(x_lim);
y_lim = [min(allPts(:,2)), max(allPts(:,2))]; dy = diff(y_lim);
z_lim = [min(allPts(:,3)), max(allPts(:,3))]; dz = diff(z_lim);

xlim_fixed = [x_lim(1)-dx*margin, x_lim(2)+dx*margin];
ylim_fixed = [y_lim(1)-dy*margin, y_lim(2)+dy*margin];
zlim_fixed = [z_lim(1)-dz*margin, z_lim(2)+dz*margin];

for i = 1:length(key_hours)
    tt = key_hours(i);
    Vpoly = Vcell{tt+1}; % 注意：Matlab索引 = t + 1
    
    ax = subplot(rows, cols, i); hold(ax,'on'); 
    
    % 坐标轴美化
    set(ax, 'FontSize', 11, 'LineWidth', 0.8, 'Box', 'on', ...
            'XGrid','on', 'YGrid','on', 'ZGrid','on', ...
            'GridAlpha', 0.15, 'GridColor', [0 0 0]); % 淡灰网格
    
    % 绘制多面体
    if ~isempty(Vpoly)
        % 顶点去重与平滑
        scale = max(1, max(abs(Vpoly),[],'all'));
        Vpoly = uniquetol(Vpoly, 1e-6*scale, 'ByRows', true);
        
        if size(Vpoly,1) >= 4
            try
                K = convhulln(Vpoly);
                patch('Faces',K,'Vertices',Vpoly, ...
                      'FaceColor',LAV, ...
                      'EdgeColor',EDG, ...
                      'FaceAlpha',FA, ...
                      'EdgeAlpha',EA, ...
                      'LineWidth',1.0, ...
                      'Parent',ax);
            catch
                % 降级处理
                plot3(Vpoly(:,1), Vpoly(:,2), Vpoly(:,3), '.', 'Color', EDG);
            end
        end
    else
        text(ax, 0.5, 0.5, 0.5, 'Infeasible', 'HorizontalAlignment','center');
    end
    
    % 视角与光照
    view(ax, 135, 25);     % 标准 P-E-T 视角
    axis(ax, 'vis3d');     % 保持长宽比
    
    % 锁定坐标轴
    xlim(ax, xlim_fixed); 
    ylim(ax, ylim_fixed); 
    zlim(ax, zlim_fixed);
    
    % 标题与标签
    title(ax, sprintf('t = %02d:00', tt), 'FontSize', 14, 'FontWeight', 'bold', 'Color', [0.2 0.2 0.2]);
    
    % 为了整洁，只在左侧和底部的子图显示标签，或者全部显示但字号改小
    % 这里选择全部显示标准标签，方便读图
    xlabel(ax, 'E_{bat} (kWh)', 'FontWeight','bold');
    ylabel(ax, 'E_{hv} (kWh)',  'FontWeight','bold');
    zlabel(ax, 'P_{grid} (kW)', 'FontWeight','bold');
    
    % 光照增强立体感
    camlight('headlight'); 
    lighting gouraud;      % 平滑光照
    material dull;         % 哑光材质，看起来更有质感
end

fprintf('已生成 2x3 蓝色系运行域图 (Keys: %s)\n', mat2str(key_hours));
%% ======================== 7) 序列图 (需求曲线) ======================
hrs = 0:(N-1);
P_ev_max_demand = min(Cev_cap, Pev_sta);
P_hvac_max_demand = ones(1,N) * Phv_max;

figure('Name','Wind/PV/Load/EV/HVAC (10MW scale)','Position',[80 80 1100 360],'Color','w');
hold on; grid on; box on;
plot(hrs, Pv_seq,      '-',  'LineWidth',1.8, 'DisplayName','PV');
plot(hrs, Wt_seq,      '-',  'LineWidth',1.8, 'DisplayName','WT');
plot(hrs, Ld_seq,      '-',  'LineWidth',1.8, 'DisplayName','Load');
plot(hrs, P_ev_max_demand,   '--', 'LineWidth',1.8, 'DisplayName','EV Max Demand');
plot(hrs, P_hvac_max_demand, '--', 'LineWidth',1.8, 'DisplayName','HVAC Max Demand');
xlabel('hour'); ylabel('kW (10MW=10000)'); title('10MW Level VPP Profiles');
legend('Location','northwest','Interpreter','none');

%% ======================== 8) [已恢复] 保存复现材料 (.mat) ======================
WDDBG.w_seq = w_seq;
% 适配 10MW 参数的 Params 结构体
WDDBG.params = struct('dt',dt,'Rgrid',Rgrid, ...
    'eta_c',eta_c,'eta_d',eta_d,'Ebat_box',Ebat_box,'Pch_max',Pch_max,'Pdis_max',Pdis_max, ...
    'rho_hv',rho_hv,'eta_hv',eta_hv,'Phv_max',Phv_max, ...
    'C_th',C_th,'T_ref',T_ref,'Ehv_min',Ehv_min,'Ehv_max',Ehv_max, ...
    'Cev_box',Cev_box,'Pev_sta',Pev_sta,'Pgrid_box',Pgrid_box, ...
    'alpha_pv',alpha_pv,'alpha_wt',alpha_wt,'WD',WD, 'DUAL_NORM',DUAL_NORM, ...
    'USE_WD_CTRL',USE_WD_CTRL,'Eh_box',Eh_box);

output_mat_file = fullfile(scriptPath, 'WDRO_FOR.mat');
save(output_mat_file,'WDDBG','Vcell','planes','-v7');
fprintf('已保存复现包：%s\n', output_mat_file);

end % Main function end

%% ========================= 子函数：违约度 (分级鲁棒版) =======================
function vio = dualFeas_vio_wdro(current_t, xprev, w, sc_vec, WD, dual_norm, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, planes_next, USE_WD_CTRL, opt)

P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
x    = sdpvar(3,1); Psl  = sdpvar(1);

Ppv = max(0,w(1)); Pwt = max(0,w(2)); Ld = w(3);
Ccap= max(0,w(4)); H = w(5); Lev = max(0,w(6));

rho_h = WD.rho_hard;
rho_s = WD.rho_soft;

m_H   = wd_shrink([0 0 0 0 1 0],          sc_vec, rho_s, dual_norm);
m_ce  = wd_shrink([0 0 0 -1 0 0],         sc_vec, rho_s, dual_norm);
m_lev = wd_shrink([0 0 0 0 0 1],          sc_vec, rho_s, dual_norm);
m_pv  = wd_shrink([-alpha_pv 0 0 0 0 0],  sc_vec, rho_h, dual_norm);
m_wt  = wd_shrink([0 -alpha_wt 0 0 0 0],  sc_vec, rho_h, dual_norm);
m_bess_reserve = wd_shrink([1 1 -1 0 0 0], sc_vec, rho_h, dual_norm);

% 调试打印
global DEBUG_T_PRINTED;
if (current_t == 12) && ~isKey(DEBUG_T_PRINTED, current_t)
    fprintf('[DEBUG t=12] MW-Level WDRO Split:\n');
    fprintf('  Hard (Res/Grid) rho=%.2f -> m_bess=%.1f kW\n', rho_h, m_bess_reserve);
    fprintf('  Soft (HVAC/EV)  rho=%.2f -> m_H=%.1f, m_ce=%.1f\n', rho_s, m_H, m_ce);
    DEBUG_T_PRINTED(current_t) = true;
end

balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);

F = [];
F = [F; (x(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl];
F = [F; (-x(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl];
F = [F; (x(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H)) <= Psl];
F = [F; (-x(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H)) <= Psl];
F = [F; balance <= Psl; -balance <= Psl];
F = [F; (x(3)-xprev(3)-Rgrid) <= Psl; (-x(3)+xprev(3)-Rgrid) <= Psl];
F = [F; (x(1)-xprev(1)-eta_c*Pch_max*dt) <= Psl; 
        (-x(1)+xprev(1)-(dt/eta_d)*Pdis_max) <= Psl];
F = [F; (x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt) + m_H) <= Psl];
F = [F; (-x(2)+rho_hv*xprev(2)+H                    - m_H) <= Psl];
F = [F; x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl; ...
        x(2)-Eh2_box(2)<=Psl;   -x(2)+Eh2_box(1)<=Psl;   ...
        x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl ];
F = [F; -P_ch<=Psl; -P_dis<=Psl; -P_hv<=Psl; P_hv-Phv_max<=Psl];
F = [F; P_ch - (Pch_max - m_bess_reserve) <= Psl];
F = [F; P_dis - (Pdis_max - m_bess_reserve) <= Psl];
F = [F; -P_ev<=Psl; P_ev-Pev_sta<=Psl; -P_cpv<=Psl; -P_cwt<=Psl];
F = [F; -u<=Psl; u-1<=Psl; Psl>=0; P_ch-u*Pch_max<=Psl; P_dis-(1-u)*Pdis_max<=Psl];

if USE_WD_CTRL
    F = [F; P_ev - Ccap <= Psl - m_ce; 
            -P_ev + Lev <= Psl - m_lev;
            P_cpv - alpha_pv*Ppv <= Psl - m_pv;
            P_cwt - alpha_wt*Pwt <= Psl - m_wt];
else
    F = [F; P_ev-Ccap<=Psl; -P_ev+Lev<=Psl; P_cpv-alpha_pv*Ppv<=Psl; P_cwt-alpha_wt*Pwt<=Psl];
end

if ~isempty(planes_next)
    for p=1:size(planes_next,1)
        F=[F; planes_next{p,1}'*x >= planes_next{p,2}]; %#ok<AGROW>
    end
end

optimize(F,Psl,opt);
vio = value(Psl);
end

%% ========================= 子函数：次梯度 (分级鲁棒版) =======================
function [ok,n,c,psl] = dualFeas_subgrad_wdro(current_t, ...
        xprev, w, sc_vec, WD, dual_norm, ...
        eta_c, eta_d, rho_hv, eta_hv, dt, ...
        Pch_max, Pdis_max, Phv_max, Pev_sta, Rgrid, ...
        alpha_pv, alpha_wt, ...
        Ebat2_box, Eh2_box, Pgrid2_box, planes_next, USE_WD_CTRL, opt)

P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
x    = sdpvar(3,1); Psl  = sdpvar(1);

Ppv = max(0,w(1)); Pwt = max(0,w(2)); Ld = w(3);
Ccap= max(0,w(4)); H = w(5); Lev = max(0,w(6));

rho_h = WD.rho_hard;
rho_s = WD.rho_soft;

m_H   = wd_shrink([0 0 0 0 1 0],          sc_vec, rho_s, dual_norm);
m_ce  = wd_shrink([0 0 0 -1 0 0],         sc_vec, rho_s, dual_norm);
m_lev = wd_shrink([0 0 0 0 0 1],          sc_vec, rho_s, dual_norm);
m_pv  = wd_shrink([-alpha_pv 0 0 0 0 0],  sc_vec, rho_h, dual_norm);
m_wt  = wd_shrink([0 -alpha_wt 0 0 0 0],  sc_vec, rho_h, dual_norm);
m_bess_reserve = wd_shrink([1 1 -1 0 0 0], sc_vec, rho_h, dual_norm);

balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);

g_eq = [x(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d);
       -x(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d);
        x(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H);
       -x(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H);
        balance; -balance];
F_eq = (g_eq <= Psl);

g_ramp = [x(3)-xprev(3)-Rgrid; -x(3)+xprev(3)-Rgrid];
F_ramp = (g_ramp <= Psl);

g_reach = [x(1)-xprev(1)-eta_c*Pch_max*dt;
          -x(1)+xprev(1)-(dt/eta_d)*Pdis_max;
           x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt) + m_H;
          -x(2)+rho_hv*xprev(2)+H                        - m_H];
F_reach = (g_reach <= Psl);

F_box = [x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl; ...
         x(2)-Eh2_box(2)<=Psl;   -x(2)+Eh2_box(1)<=Psl;   ...
         x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl];

F_ctrl = [-P_ch<=Psl; -P_dis<=Psl;
          P_ch - (Pch_max - m_bess_reserve) <= Psl;
          P_dis - (Pdis_max - m_bess_reserve) <= Psl;
          -P_hv<=Psl; P_hv-Phv_max<=Psl; 
          -P_ev<=Psl; P_ev-Pev_sta<=Psl; 
          -P_cpv<=Psl; -P_cwt<=Psl;
          -u<=Psl; u-1<=Psl; Psl>=0;
           P_ch-u*Pch_max<=Psl; P_dis-(1-u)*Pdis_max<=Psl];

if USE_WD_CTRL
    F_ctrl = [F_ctrl; 
        P_ev - Ccap <= Psl - m_ce; 
        -P_ev + Lev <= Psl - m_lev;
        P_cpv - alpha_pv*Ppv <= Psl - m_pv;
        P_cwt - alpha_wt*Pwt <= Psl - m_wt];
else
    F_ctrl = [F_ctrl; P_ev-Ccap<=Psl; -P_ev+Lev<=Psl; P_cpv-alpha_pv*Ppv<=Psl; P_cwt-alpha_wt*Pwt<=Psl];
end

F_plane = [];
if ~isempty(planes_next)
    for p=1:size(planes_next,1)
        F_plane=[F_plane; planes_next{p,1}'*x >= planes_next{p,2}]; %#ok<AGROW>
    end
end

F = [F_eq; F_ramp; F_reach; F_box; F_ctrl; F_plane];
optimize(F,Psl,opt);
psl = value(Psl);

ok = (psl <= 1e-6); 
if ok, n=[]; c=[]; return; end

gamma_eq    = max(value(dual(F_eq)),0);
gamma_ramp  = max(value(dual(F_ramp)),0);
gamma_reach = max(value(dual(F_reach)),0);

Cprev_eq = [-1 0 0; 1 0 0; 0 -rho_hv 0; 0 rho_hv 0; 0 0 1; 0 0 -1];
Cprev_ramp = [0 0 -1; 0 0 1];
Cprev_reach= [-1 0 0; 1 0 0; 0 -rho_hv 0; 0 rho_hv 0];

gsub = Cprev_eq.'*gamma_eq + Cprev_ramp.'*gamma_ramp + Cprev_reach.'*gamma_reach;
n = -gsub; 
c = -gsub.'*xprev + psl;
end

%% ========================= 通用几何与 WD 工具 (含 planar_boundary_edges) ==========================
function planes = hull_to_planes(V, MERGE_TOL)
planes = {}; 
if size(V,1) < 4, return; end
try K = qhull3(V); catch, return; end
ctr = mean(V,1).';
tol_c = max(1,max(abs(V),[],'all'))*MERGE_TOL;
for i=1:size(K,1)
    tri = V(K(i,:),:);
    e1=tri(2,:)-tri(1,:); e2=tri(3,:)-tri(1,:);
    n0=cross(e1,e2); nn=norm(n0);
    if nn<1e-12, continue; end
    n=(n0./nn).'; c=n.'*tri(1,:).';
    if (n.'*ctr-c)<0, n=-n; c=-c; end
    merged=false;
    for j=1:size(planes,1)
        nj=planes{j,1}; cj=planes{j,2};
        if norm(n-nj)<1e-9 && abs(c-cj)<tol_c, merged=true; break; end
    end
    if ~merged, planes(end+1,:)={n,c}; end %#ok<AGROW>
end
end

function Vnew = cutPoly(V, n, c, MERGE_TOL)
if isempty(V), Vnew=V; return; end
scale=max(1,max(abs(V),[],'all')); tol=1e-9*scale;
d=V*n - c;
if all(d>=-tol), Vnew=V; return; end
if all(d<= tol), Vnew=[]; return; end
V_keep = V(d>=-tol,:);
try
    K = qhull3(V); edges = sort([K(:,[1 2]); K(:,[1 3]); K(:,[2 3])],2); edges = unique(edges,'rows');
catch
    edges = nchoosek(1:size(V,1),2);
end
inters=[];
for k = 1:size(edges,1)
    i=edges(k,1); j=edges(k,2); di=d(i); dj=d(j);
    if di*dj < -tol^2
        t=di/(di-dj); P=V(i,:)+t*(V(j,:)-V(i,:)); inters=[inters; P]; %#ok<AGROW>
    end
end
Vcand = uniquetol([V_keep; inters], MERGE_TOL*scale, 'ByRows', true);
if size(Vcand,1)>=4
    try Kh=qhull3(Vcand); Vnew=unique(Vcand(unique(Kh),:),'rows'); catch, Vnew=Vcand; end
else
    Vnew=Vcand;
end
end

% [已恢复] 初始版本用于绘制多面体轮廓的函数
function E = planar_boundary_edges(V, K, tol_n, tol_c)
if nargin<3||isempty(tol_n), tol_n=1e-9; end
if nargin<4||isempty(tol_c), tol_c=1e-8*max(1,max(abs(V),[],'all')); end
ctr=mean(V,1).';
F=size(K,1);
n_list=zeros(F,3); 
c_list=zeros(F,1); 
valid=true(F,1);
for i=1:F
    tri=V(K(i,:),:);
    e1=tri(2,:)-tri(1,:);
    e2=tri(3,:)-tri(1,:);
    n=cross(e1,e2);
    nn=norm(n);
    if nn<1e-12, valid(i)=false; continue; end
    n=(n./nn).';
    c=n.'*tri(1,:).';
    if (n.'*ctr-c)<0, n=-n; c=-c; end
    n_list(i,:)=n.'; c_list(i)=c;
end
K       = K(valid,:);
n_list  = n_list(valid,:);
c_list  = c_list(valid);
clusters={}; n_ref=[]; c_ref=[];
for i=1:size(K,1)
    n=n_list(i,:).'; c=c_list(i);
    assigned=false;
    for g=1:numel(clusters)
        if norm(n-n_ref(:,g))<tol_n && abs(c-c_ref(g))<tol_c
            clusters{g}(end+1)=i; assigned=true; break;
        end
    end
    if ~assigned
        clusters{end+1}=i;
        n_ref(:,end+1)=n;
        c_ref(end+1)=c;
    end
end
E_all=[];
for g=1:numel(clusters)
    Kg=K(clusters{g},:);
    edges_g=sort([Kg(:,[1 2]);Kg(:,[1 3]);Kg(:,[2 3])],2);
    [edges_u,~,ic]=unique(edges_g,'rows','stable');
    cnt=accumarray(ic,1);
    boundary=edges_u(cnt==1,:);
    E_all=[E_all; boundary]; %#ok<AGROW>
end
if isempty(E_all), E=zeros(0,2); else, E=unique(E_all,'rows'); end
end

function K = qhull3(V)
try K=convhulln(V,{'QJ','Qx'}); catch, try K=convhulln(V); catch, K=[]; end, end
end

function keep = plane_active_in_box(n,c,box,slack_thr)
xbest=[ (n(1)>=0)*box(1,2)+(n(1)<0)*box(1,1);
        (n(2)>=0)*box(2,2)+(n(2)<0)*box(2,1);
        (n(3)>=0)*box(3,2)+(n(3)<0)*box(3,1) ];
slack = n.'*xbest - c;
keep  = slack < slack_thr;
end

function V2 = reconvexify_dir(V, Kmax)
dirs=[]; B=[-1 0 1];
for a=B, for b=B, for c=B
    if a==0 && b==0 && c==0, continue; end
    d=[a b c]; d=d/norm(d); dirs=[dirs; d]; %#ok<AGROW>
end, end, end
dirs=unique(round(dirs,6),'rows');
try Kh=qhull3(V); verts=unique(V(unique(Kh),:),'rows'); catch, verts=unique(V,'rows'); end
picks=zeros(0,3);
for i=1:size(dirs,1)
    [~,idx]=max(verts*dirs(i,:)'); picks(end+1,:)=verts(idx,:); %#ok<AGROW>
end
picks=unique(picks,'rows');
try Kh=qhull3(picks); V2=unique(picks(unique(Kh),:),'rows'); catch, V2=picks; end
if size(V2,1)>Kmax, rng(1); sel=randperm(size(V2,1),Kmax); V2=V2(sel,:); end
end

function Xi = wd_local_synth(w_nom, WD, Pv_box, Wt_box, Ld_box, Ce_box, H_box, Lev_box)
Ns = WD.Nsamp;
s_pv  = max(1, w_nom(1))*WD.sig_rel_pv;
s_wt  = max(1, w_nom(2))*WD.sig_rel_wt;
s_ld  = WD.sig_abs_ld;
s_ce  = WD.sig_abs_ce;
s_h   = WD.sig_abs_h;
s_lev = WD.sig_abs_lev;
S = diag([s_pv, s_wt, s_ld, s_ce, s_h, s_lev]);
R = WD.R; if size(R,1)~=6, R = blkdiag(R, 1); end
Sigma = S * R * S.';  
A = (Sigma+Sigma.')/2 + 1e-12*eye(6);
[U,pd] = chol(A,'lower');
if pd>0, U = chol(diag(max(diag(A),1e-9)),'lower'); end
Z  = randn(Ns,6) * U.';       
Xi = w_nom(:).' + Z;
boxes = [Pv_box; Wt_box; Ld_box; Ce_box; H_box; Lev_box];
for k=1:6, Xi(:,k) = min(max(Xi(:,k), boxes(k,1)), boxes(k,2)); end
end

function sc = wd_scale_from_samples(Xi, w_nom, WD)
D = Xi - w_nom(:).';
switch lower(WD.scale)
    case 'mad', c = 1.4826; med = median(D,1); sc = c * median(abs(D - med), 1);
    case 'iqr', q75 = prc_local(D,75); q25 = prc_local(D,25); sc = (q75 - q25) / 1.349;
    otherwise, sc = std(D, 0, 1);
end
sc = max(sc, 1e-6);
end

function q = prc_local(X,pct)
[n,d]=size(X); q=zeros(1,d); alph=pct/100;
for j=1:d, x = sort(X(:,j)); k = max(1, min(n, ceil(alph*n))); q(j) = x(k); end
end

function m = wd_shrink(a, sc_vec, rho, dual_norm)
v = (sc_vec(:)'.*a(:)')';
switch lower(dual_norm)
    case 'l2', m = rho * norm(v,2);
    otherwise, m = rho * norm(v,Inf);
end
end

function M = allcomb(a,b,c)
[A,B,C]=ndgrid(a,b,c); M=[A(:) B(:) C(:)];
end