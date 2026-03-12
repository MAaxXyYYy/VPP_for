function sol = vpp_dispatch_TRO(opt)
% vpp_dispatch_TRO
% -------------------------------------------------------------------------
% ROOT-CLEAN + FAST-BUILD VERSION
%
% 目标：
%   在不改变 TRO 基本逻辑的前提下，显著减少 Stage2 的 YALMIP 建模时间。
%
% 主要改动：
%   1) Stage2 保持 TRUE two-stage robust rolling 的逻辑不变
%   2) 未来 recourse 部分按“时间行 × 场景列”矩阵化建模
%   3) 去掉原版本中在 (kk,s) 双循环里反复创建标量辅助变量 zt/ztv/zev
%   4) Ft 约束改为“按时刻循环、场景块一次性加入”
%
% 方法逻辑：
%   Stage1 (TRO): scenario-based two-stage robust day-ahead plan -> P_ref
%   Stage2 (TRUE-TRO rolling):
%       - k=1: here-and-now, use W_actual(:,tau)
%       - k>=2: scenario-dependent recourse around forecast
%
% 成本展示逻辑（与 MRO 一致）：
%   sol.cost          = sol.cost_op  (headline operating cost, 不含期末残值)
%   sol.cost_op_net   = sol.cost_op - pi_end * Ebat_end
%   sol.cost_settle   = 偏差指标（仅展示）
%   sol.cost_total    = sol.cost_op + sol.cost_settle
%   sol.cost_total_net= sol.cost_total - pi_end * Ebat_end
%
% -------------------------------------------------------------------------

%% ============ 0) Defaults ============
if nargin < 1, opt = struct(); end

% --- Prices ---
p_valley = 0.35; p_flat = 0.65; p_peak = 1.05; p_spike = 1.30;
c_buy_def = [p_valley*ones(1,8), p_peak*ones(1,3), p_flat*ones(1,3), ...
             p_peak*ones(1,3), p_spike*ones(1,5), p_flat*ones(1,2)];
c_buy  = get_opt(opt,'c_buy', c_buy_def);
c_sell = get_opt(opt,'c_sell', 0.30 * ones(size(c_buy)));

c_cpv  = get_opt(opt,'c_cpv', 10.0);
c_cwt  = get_opt(opt,'c_cwt', 10.0);
c_deg  = get_opt(opt,'c_deg', 0.17);

c_peak = get_opt(opt,'c_peak', 0.00);
c_ev   = get_opt(opt,'c_ev',   0.40);

% daily terminal value (yuan/kWh)
pi_end = get_opt(opt,'pi_end', 0.8*max(c_buy));

% deviation metric (indicator only)
price_real_penalty = get_opt(opt,'price_real_penalty', 1.20);

% solver / rolling horizon
solver_name = get_opt(opt,'solver','gurobi');
Hwin        = get_opt(opt,'Hwin',12);
noplot      = get_opt(opt,'noplot', false);

% files
param_file = get_opt(opt,'param_file','WDRO_FOR.mat');
assert(exist(param_file,'file')==2, '未找到参数文件：%s', param_file);

% Stage1 TRO settings
tro_S1     = get_opt(opt,'tro_S', 30);
tro_seed1  = get_opt(opt,'tro_seed', 1);
tro_obj1   = get_opt(opt,'tro_obj', 'worst'); % 'worst'|'mean'
tro_sigma1 = get_opt(opt,'tro_sigma', 0.15);

% Stage2 TRUE-TRO settings
tro2_S      = get_opt(opt,'tro2_S', 20);
tro2_seed   = get_opt(opt,'tro2_seed', 11);
tro2_obj    = get_opt(opt,'tro2_obj', 'worst'); % 'worst'|'mean'
tro2_sigma  = get_opt(opt,'tro2_sigma', 0.05);
tro2_use_Xi = get_opt(opt,'tro2_use_Xi', true);

% Ft switches
tro_use_Ft_stage1 = get_opt(opt,'tro_use_Ft_stage1', false);
tro_use_Ft_stage2 = get_opt(opt,'tro_use_Ft_stage2', false);

% HVAC/EV
hvac = get_hvac_opts(opt);
ev   = get_ev_opts(opt);

%% ============ 1) Load params & data ============
fprintf('[VPP Dispatch-TRO] 正在从 %s 加载共享参数...\n', param_file);
S = load(param_file);
assert(isfield(S,'WDDBG') && isfield(S.WDDBG,'params') && isfield(S.WDDBG,'w_seq'), ...
    '参数文件 .mat 必须包含 WDDBG.params 和 WDDBG.w_seq');

P = S.WDDBG.params;
W_forecast = S.WDDBG.w_seq;

dt       = P.dt;
eta_c    = P.eta_c;
eta_d    = P.eta_d;
rho      = P.rho_hv;
eta_hv   = P.eta_hv;

Ebat_box = P.Ebat_box;
Eh_box   = P.Eh_box;

Pimp_max = P.Pgrid_box(2);
Pexp_max = -P.Pgrid_box(1);

Pch_max  = P.Pch_max;
Pdis_max = P.Pdis_max;
Phv_max  = P.Phv_max;
Pev_sta  = P.Pev_sta;

Rgrid    = P.Rgrid;
alpha_pv = P.alpha_pv;
alpha_wt = P.alpha_wt;

N = size(W_forecast,2);

% actual data
W_actual = get_opt(opt,'W_actual', W_forecast);
assert(all(size(W_actual)==size(W_forecast)), 'W_actual size must match forecast');

% price length fix
if numel(c_buy) ~= N,  c_buy  = repmat(c_buy(1),  1, N); end
if numel(c_sell) ~= N, c_sell = repmat(c_sell(1), 1, N); end
if isscalar(c_ev), c_ev = c_ev*ones(1,N); else, c_ev = c_ev(:).'; end
if numel(c_ev) ~= N,   c_ev = repmat(c_ev(1), 1, N); end

% initial state
x0 = get_opt(opt,'x0',[5000; 25000; 0]);
x0 = x0(:);

hvac = finalize_hvac_ref(hvac, Eh_box, N);

% Ft
FtA = []; FtB = [];
if tro_use_Ft_stage1 || tro_use_Ft_stage2
    csv_file = get_opt(opt,'csv','WDRO_FOR.csv');
    assert(exist(csv_file,'file')==2, '启用Ft需要csv文件：%s', csv_file);
    [~, FtA, FtB] = readFtCSV(csv_file);
end

% scenarios for Stage1
W_scen1 = build_tro_scenarios(S, W_forecast, Pev_sta, N, tro_S1, tro_seed1, tro_sigma1);

%% ============ 2) Stage1: TRO day-ahead -> P_ref ============
fprintf('\n>>> [Stage 1] TRO 日前鲁棒计划生成 P_ref...\n');
yalmip('clear');

P_ref = sdpvar(N,1);

P_ch  = sdpvar(N,tro_S1,'full');  P_dis = sdpvar(N,tro_S1,'full');
P_hv  = sdpvar(N,tro_S1,'full');  P_ev  = sdpvar(N,tro_S1,'full');
P_cpv = sdpvar(N,tro_S1,'full');  P_cwt = sdpvar(N,tro_S1,'full');
u     = binvar(N,tro_S1,'full');

Ebat  = sdpvar(N,tro_S1,'full');  Ehv   = sdpvar(N,tro_S1,'full');
Pgrid = sdpvar(N,tro_S1,'full');
Pimp  = sdpvar(N,tro_S1,'full');  Pexp  = sdpvar(N,tro_S1,'full');
Msc   = sdpvar(1,tro_S1,'full');

Con = [];
Con = [Con; P.Pgrid_box(1) <= P_ref <= P.Pgrid_box(2)];
cost_s = sdpvar(tro_S1,1);

for s = 1:tro_S1
    cost_s(s) = 0*P_ref(1);

    for t = 1:N
        pv  = W_scen1(1,t,s);
        wt  = W_scen1(2,t,s);
        ld  = W_scen1(3,t,s);
        cev = W_scen1(4,t,s);
        h   = W_scen1(5,t,s);
        lev = W_scen1(6,t,s);

        if t==1
            Con = [Con;
                Ebat(t,s) == x0(1) + (eta_c*P_ch(t,s) - (1/eta_d)*P_dis(t,s))*dt;
                Ehv(t,s)  == rho*x0(2) + (eta_hv*P_hv(t,s))*dt + h;
                Pgrid(t,s) - x0(3) <= Rgrid;
               -Pgrid(t,s) + x0(3) <= Rgrid];
        else
            Con = [Con;
                Ebat(t,s) == Ebat(t-1,s) + (eta_c*P_ch(t,s) - (1/eta_d)*P_dis(t,s))*dt;
                Ehv(t,s)  == rho*Ehv(t-1,s) + (eta_hv*P_hv(t,s))*dt + h;
                Pgrid(t,s) - Pgrid(t-1,s) <= Rgrid;
               -Pgrid(t,s) + Pgrid(t-1,s) <= Rgrid];
        end

        Con = [Con;
            Pgrid(t,s) == ld + P_hv(t,s) + P_ch(t,s) - P_dis(t,s) + P_ev(t,s) ...
                           - (pv - P_cpv(t,s)) - (wt - P_cwt(t,s))];

        % non-anticipativity
        Con = [Con; Pgrid(t,s) == P_ref(t)];

        % bounds
        Con = [Con;
            Ebat_box(1) <= Ebat(t,s) <= Ebat_box(2);
            Eh_box(1)   <= Ehv(t,s)  <= Eh_box(2);
            0 <= P_ch(t,s)  <= Pch_max;
            0 <= P_dis(t,s) <= Pdis_max;
            0 <= P_hv(t,s)  <= Phv_max;
            lev <= P_ev(t,s) <= min(cev, Pev_sta);
            0 <= P_cpv(t,s) <= alpha_pv*pv;
            0 <= P_cwt(t,s) <= alpha_wt*wt;
            P_ch(t,s) <= u(t,s)*Pch_max;
            P_dis(t,s) <= (1-u(t,s))*Pdis_max];

        % import/export split
        Con = [Con;
            Pgrid(t,s) == Pimp(t,s) - Pexp(t,s);
            0 <= Pimp(t,s) <= Pimp_max;
            0 <= Pexp(t,s) <= Pexp_max;
            0 <= Msc(1,s);
            Pimp(t,s) <= Msc(1,s)];

        % optional Ft
        if tro_use_Ft_stage1
            A = FtA{t+1}; b = FtB{t+1};
            if ~isempty(A)
                Con = [Con; A*[Ebat(t,s); Ehv(t,s); Pgrid(t,s)] <= b];
            end
        end

        cost_s(s) = cost_s(s) + ...
            (c_buy(t)*Pimp(t,s) - c_sell(t)*Pexp(t,s) ...
            + c_cpv*P_cpv(t,s) + c_cwt*P_cwt(t,s) ...
            + c_deg*(P_ch(t,s)+P_dis(t,s)) ...
            - c_ev(t)*P_ev(t,s)) * dt;
    end

    cost_s(s) = cost_s(s) + c_peak*Msc(1,s);
    cost_s(s) = cost_s(s) - pi_end * Ebat(N,s);
end

opts1 = sdpsettings('solver',solver_name,'verbose',0,'cachesolvers',1);

t1 = tic;
if strcmpi(tro_obj1,'mean')
    Obj = sum(cost_s)/tro_S1;
    soln1 = optimize(Con, Obj, opts1);
else
    z = sdpvar(1,1);
    soln1 = optimize([Con; z >= cost_s], z, opts1);
end
stage1_time = toc(t1);

if soln1.problem ~= 0
    fprintf(2,'[VPP Dispatch-TRO] Stage1 失败：%s\n', yalmiperror(soln1.problem));
    P_ref_val = zeros(N,1);
else
    P_ref_val = value(P_ref);
end
fprintf('[VPP Dispatch-TRO] Stage1 完成：生成 P_ref. 用时 %.3fs\n', stage1_time);

%% ============ 3) Stage2: TRUE Two-Stage Robust Rolling (FAST BUILD) ============
fprintf('\n>>> [Stage 2] TRUE-TRO 滚动执行 (FAST-BUILD, k=1 here-and-now, k>=2 recourse | S=%d | obj=%s | Ft=%d)\n', ...
    tro2_S, tro2_obj, tro_use_Ft_stage2);

xtm1 = x0;
P_hv_prev = 0;
P_ev_prev = 0;

sol.P_ref = P_ref_val(:);

sol.Pgrid = zeros(N,1); sol.Pimp = zeros(N,1); sol.Pexp = zeros(N,1);
sol.Pch   = zeros(N,1); sol.Pdis = zeros(N,1); sol.Phv  = zeros(N,1); sol.Pev  = zeros(N,1);
sol.Pcpv  = zeros(N,1); sol.Pcwt = zeros(N,1);
sol.Ebat  = zeros(N,1); sol.Ehv  = zeros(N,1);
sol.solver_time = zeros(N,1);

% Preload Xi
Xi_cell = [];
if tro2_use_Xi && isfield(S,'WDDBG') && isfield(S.WDDBG,'Xi') && iscell(S.WDDBG.Xi) && numel(S.WDDBG.Xi)==N
    Xi_cell = S.WDDBG.Xi;
end

opts2 = sdpsettings('solver',solver_name,'verbose',0,'cachesolvers',1);

for tau = 1:N
    t_end = min(N, tau+Hwin-1);
    Hh = t_end - tau + 1;
    Hf = max(Hh-1,0);

    % build scenarios for this window
    W_win = build_window_scenarios(W_actual, W_forecast, Xi_cell, Pev_sta, tau, t_end, tro2_S, tro2_seed+tau, tro2_sigma);

    % k=1 data
    pv1  = W_win(1,1,1);
    wt1  = W_win(2,1,1);
    ld1  = W_win(3,1,1);
    cev1 = W_win(4,1,1);
    h1   = W_win(5,1,1);
    lev1 = W_win(6,1,1);

    % future matrices (Hf x S)
    if Hf > 0
        PVf  = reshape(W_win(1,2:end,:), Hf, tro2_S);
        WTf  = reshape(W_win(2,2:end,:), Hf, tro2_S);
        LDf  = reshape(W_win(3,2:end,:), Hf, tro2_S);
        CEVf = reshape(W_win(4,2:end,:), Hf, tro2_S);
        HADD = reshape(W_win(5,2:end,:), Hf, tro2_S);
        LEVf = reshape(W_win(6,2:end,:), Hf, tro2_S);
        EVUB = min(CEVf, Pev_sta);
    else
        PVf=[]; WTf=[]; LDf=[]; CEVf=[]; HADD=[]; LEVf=[]; EVUB=[];
    end

    % -------- here-and-now vars (k=1) --------
    P_ch1  = sdpvar(1,1);  P_dis1 = sdpvar(1,1);
    P_hv1  = sdpvar(1,1);  P_ev1  = sdpvar(1,1);
    P_cpv1 = sdpvar(1,1);  P_cwt1 = sdpvar(1,1);
    u1     = binvar(1,1);

    Ebat1  = sdpvar(1,1);  Ehv1   = sdpvar(1,1);
    Pgrid1 = sdpvar(1,1);
    Pimp1  = sdpvar(1,1);  Pexp1  = sdpvar(1,1);

    % future recourse vars (matrixized)
    if Hf > 0
        P_chf  = sdpvar(Hf,tro2_S,'full');  P_disf = sdpvar(Hf,tro2_S,'full');
        P_hvf  = sdpvar(Hf,tro2_S,'full');  P_evf  = sdpvar(Hf,tro2_S,'full');
        P_cpff = sdpvar(Hf,tro2_S,'full');  P_cwff = sdpvar(Hf,tro2_S,'full');
        uf     = binvar(Hf,tro2_S,'full');

        Ebatf  = sdpvar(Hf,tro2_S,'full');  Ehvf   = sdpvar(Hf,tro2_S,'full');
        Pgridf = sdpvar(Hf,tro2_S,'full');
        Pimpf  = sdpvar(Hf,tro2_S,'full');  Pexpf  = sdpvar(Hf,tro2_S,'full');

        if hvac.track_on
            Ztrk = sdpvar(Hf,tro2_S,'full');
        else
            Ztrk = [];
        end
        if hvac.tv_on
            Ztv = sdpvar(Hf,tro2_S,'full');
        else
            Ztv = [];
        end
        if ev.tv_on
            Zev = sdpvar(Hf,tro2_S,'full');
        else
            Zev = [];
        end
    else
        P_chf=[];P_disf=[];P_hvf=[];P_evf=[];P_cpff=[];P_cwff=[];uf=[];
        Ebatf=[];Ehvf=[];Pgridf=[];Pimpf=[];Pexpf=[];Ztrk=[];Ztv=[];Zev=[];
    end

    M = sdpvar(1,1);

    Con2 = [];
    cost_s2 = sdpvar(tro2_S,1);

    % -------- k=1 dynamics --------
    Con2 = [Con2;
        Ebat1 == xtm1(1) + (eta_c*P_ch1 - (1/eta_d)*P_dis1)*dt;
        Ehv1  == rho*xtm1(2) + (eta_hv*P_hv1)*dt + h1;
        Pgrid1 - xtm1(3) <= Rgrid;
       -Pgrid1 + xtm1(3) <= Rgrid];

    % k=1 balance
    Con2 = [Con2;
        Pgrid1 == ld1 + P_hv1 + P_ch1 - P_dis1 + P_ev1 ...
                        - (pv1 - P_cpv1) - (wt1 - P_cwt1)];

    % k=1 bounds
    Con2 = [Con2;
        Ebat_box(1) <= Ebat1 <= Ebat_box(2);
        Eh_box(1)   <= Ehv1  <= Eh_box(2);
        0 <= P_ch1  <= Pch_max;
        0 <= P_dis1 <= Pdis_max;
        0 <= P_hv1  <= Phv_max;
        lev1 <= P_ev1 <= min(cev1, Pev_sta);
        0 <= P_cpv1 <= alpha_pv*pv1;
        0 <= P_cwt1 <= alpha_wt*wt1;
        P_ch1 <= u1*Pch_max;
        P_dis1 <= (1-u1)*Pdis_max];

    % k=1 import/export
    Con2 = [Con2;
        Pgrid1 == Pimp1 - Pexp1;
        0 <= Pimp1 <= Pimp_max;
        0 <= Pexp1 <= Pexp_max;
        0 <= M;
        Pimp1 <= M];

    % Ft for k=1
    if tro_use_Ft_stage2
        A = FtA{tau+1}; b = FtB{tau+1};
        if ~isempty(A)
            Con2 = [Con2; A*[Ebat1; Ehv1; Pgrid1] <= b];
        end
    end

    % k=1 aux
    if hvac.track_on
        zeta_track1 = sdpvar(1,1);
        Con2 = [Con2;
            zeta_track1 >=  Ehv1 - hvac.Ehv_ref(tau) - hvac.delta;
            zeta_track1 >= -Ehv1 + hvac.Ehv_ref(tau) - hvac.delta;
            zeta_track1 >= 0];
    else
        zeta_track1 = [];
    end

    if hvac.tv_on
        zeta_tv1 = sdpvar(1,1);
        Con2 = [Con2;
            zeta_tv1 >=  P_hv1 - P_hv_prev;
            zeta_tv1 >= -P_hv1 + P_hv_prev;
            zeta_tv1 >= 0];
    else
        zeta_tv1 = [];
    end

    if ev.tv_on
        zeta_ev1 = sdpvar(1,1);
        Con2 = [Con2;
            zeta_ev1 >=  P_ev1 - P_ev_prev;
            zeta_ev1 >= -P_ev1 + P_ev_prev;
            zeta_ev1 >= 0];
    else
        zeta_ev1 = [];
    end

    % shared k=1 cost
    cost_k1 = (c_buy(tau)*Pimp1 - c_sell(tau)*Pexp1 ...
              + c_cpv*P_cpv1 + c_cwt*P_cwt1 ...
              + c_deg*(P_ch1+P_dis1) ...
              - c_ev(tau)*P_ev1) * dt;

    if hvac.track_on
        cost_k1 = cost_k1 + hvac.lambda_track * zeta_track1 * dt;
    end
    if hvac.tv_on
        cost_k1 = cost_k1 + hvac.lambda_tv * zeta_tv1 * dt;
    end
    if ev.tv_on
        cost_k1 = cost_k1 + ev.lambda_tv * zeta_ev1 * dt;
    end

    cost_s2 = cost_k1 * ones(tro2_S,1);

    % -------- future recourse (matrixized over scenarios) --------
    if Hf > 0
        % dynamics + balance : only loop over future time index kk
        for kk = 1:Hf
            t = tau + kk;

            if kk == 1
                Con2 = [Con2;
                    Ebatf(kk,:) == Ebat1 + (eta_c*P_chf(kk,:) - (1/eta_d)*P_disf(kk,:))*dt;
                    Ehvf(kk,:)  == rho*Ehv1 + (eta_hv*P_hvf(kk,:))*dt + HADD(kk,:);
                    Pgridf(kk,:) - Pgrid1 <= Rgrid;
                   -Pgridf(kk,:) + Pgrid1 <= Rgrid];
            else
                Con2 = [Con2;
                    Ebatf(kk,:) == Ebatf(kk-1,:) + (eta_c*P_chf(kk,:) - (1/eta_d)*P_disf(kk,:))*dt;
                    Ehvf(kk,:)  == rho*Ehvf(kk-1,:) + (eta_hv*P_hvf(kk,:))*dt + HADD(kk,:);
                    Pgridf(kk,:) - Pgridf(kk-1,:) <= Rgrid;
                   -Pgridf(kk,:) + Pgridf(kk-1,:) <= Rgrid];
            end

            Con2 = [Con2;
                Pgridf(kk,:) == LDf(kk,:) + P_hvf(kk,:) + P_chf(kk,:) - P_disf(kk,:) + P_evf(kk,:) ...
                              - (PVf(kk,:) - P_cpff(kk,:)) - (WTf(kk,:) - P_cwff(kk,:))];

            % Ft by time block (all scenarios together)
            if tro_use_Ft_stage2
                A = FtA{t+1}; b = FtB{t+1};
                if ~isempty(A)
                    Ak = kron(speye(tro2_S), A);
                    Xk = [Ebatf(kk,:); Ehvf(kk,:); Pgridf(kk,:)];
                    Con2 = [Con2; Ak * Xk(:) <= repmat(b, tro2_S, 1)];
                end
            end
        end

        % matrix bounds
        Con2 = [Con2;
            Ebat_box(1) <= Ebatf <= Ebat_box(2);
            Eh_box(1)   <= Ehvf  <= Eh_box(2);
            0 <= P_chf  <= Pch_max;
            0 <= P_disf <= Pdis_max;
            0 <= P_hvf  <= Phv_max;
            LEVf <= P_evf;
            P_evf <= EVUB;
            0 <= P_cpff;
            P_cpff <= alpha_pv .* PVf;
            0 <= P_cwff;
            P_cwff <= alpha_wt .* WTf;
            P_chf <= uf * Pch_max;
            P_disf <= (1-uf) * Pdis_max;
            Pgridf == Pimpf - Pexpf;
            0 <= Pimpf <= Pimp_max;
            0 <= Pexpf <= Pexp_max;
            Pimpf <= M];

        % HVAC tracking
        if hvac.track_on
            Eref_f = repmat(hvac.Ehv_ref(tau+1:t_end).', 1, tro2_S);
            Con2 = [Con2;
                Ztrk >=  Ehvf - Eref_f - hvac.delta;
                Ztrk >= -Ehvf + Eref_f - hvac.delta;
                Ztrk >= 0];
            cost_s2 = cost_s2 + hvac.lambda_track * sum(Ztrk,1).' * dt;
        end

        % HVAC TV
        if hvac.tv_on
            Phv_prev_mat = [P_hv1*ones(1,tro2_S); P_hvf(1:end-1,:)];
            Con2 = [Con2;
                Ztv >=  P_hvf - Phv_prev_mat;
                Ztv >= -P_hvf + Phv_prev_mat;
                Ztv >= 0];
            cost_s2 = cost_s2 + hvac.lambda_tv * sum(Ztv,1).' * dt;
        end

        % EV TV
        if ev.tv_on
            Pev_prev_mat = [P_ev1*ones(1,tro2_S); P_evf(1:end-1,:)];
            Con2 = [Con2;
                Zev >=  P_evf - Pev_prev_mat;
                Zev >= -P_evf + Pev_prev_mat;
                Zev >= 0];
            cost_s2 = cost_s2 + ev.lambda_tv * sum(Zev,1).' * dt;
        end

        % future operating cost
        CBUY = repmat(c_buy(tau+1:t_end).',  1, tro2_S);
        CSEL = repmat(c_sell(tau+1:t_end).', 1, tro2_S);
        CEV  = repmat(c_ev(tau+1:t_end).',   1, tro2_S);

        cost_future = (CBUY.*Pimpf - CSEL.*Pexpf ...
                     + c_cpv*P_cpff + c_cwt*P_cwff ...
                     + c_deg*(P_chf + P_disf) ...
                     - CEV.*P_evf) * dt;

        cost_s2 = cost_s2 + sum(cost_future,1).';

        % terminal value
        if t_end == N
            cost_s2 = cost_s2 - pi_end * Ebatf(end,:).';
        end
    else
        if t_end == N
            cost_s2 = cost_s2 - pi_end * Ebat1 * ones(tro2_S,1);
        end
    end

    % peak cost
    cost_s2 = cost_s2 + c_peak * M;

    % solve robust objective
    tt = tic;
    if strcmpi(tro2_obj,'mean')
        Obj2 = sum(cost_s2)/tro2_S;
        soln2 = optimize(Con2, Obj2, opts2);
    else
        z2 = sdpvar(1,1);
        soln2 = optimize([Con2; z2 >= cost_s2], z2, opts2);
    end
    sol.solver_time(tau) = toc(tt);

    if soln2.problem ~= 0
        fprintf(2,'[VPP Dispatch-TRO] tau=%d Stage2 不可行，终止：%s\n', tau, yalmiperror(soln2.problem));
        break;
    end

    % execute k=1
    sol.Pgrid(tau) = value(Pgrid1);
    sol.Pimp(tau)  = value(Pimp1);
    sol.Pexp(tau)  = value(Pexp1);
    sol.Pch(tau)   = value(P_ch1);
    sol.Pdis(tau)  = value(P_dis1);
    sol.Phv(tau)   = value(P_hv1);
    sol.Pev(tau)   = value(P_ev1);
    sol.Pcpv(tau)  = value(P_cpv1);
    sol.Pcwt(tau)  = value(P_cwt1);
    sol.Ebat(tau)  = value(Ebat1);
    sol.Ehv(tau)   = value(Ehv1);

    xtm1 = [sol.Ebat(tau); sol.Ehv(tau); sol.Pgrid(tau)];
    P_hv_prev = sol.Phv(tau);
    P_ev_prev = sol.Pev(tau);
end

fprintf('[VPP Dispatch-TRO] TRUE-TRO 滚动求解完成。\n');

%% ============ 4) Pack costs ============
sol.stage1_time = stage1_time;
sol.mode = sprintf('TRO_TRUE_ROLL_FAST_S%d_obj_%s_FtS2_%d', tro2_S, tro2_obj, tro_use_Ft_stage2);

sol.cost_buy   = sum(c_buy(:).*sol.Pimp(:)*dt);
sol.rev_sell   = sum(c_sell(:).*sol.Pexp(:)*dt);
sol.rev_ev     = sum(c_ev(:).*sol.Pev(:)*dt);
sol.cost_curt  = sum((c_cpv*sol.Pcpv(:) + c_cwt*sol.Pcwt(:))*dt);
sol.cost_deg   = sum(c_deg*(sol.Pch(:)+sol.Pdis(:))*dt);

if c_peak>0
    sol.M = max(sol.Pimp);
    sol.cost_peak = c_peak*sol.M;
else
    sol.M = 0;
    sol.cost_peak = 0;
end

dev = abs(sol.Pgrid(:) - sol.P_ref(:));
dev = dev(isfinite(dev));
sol.dev_abs_sum = sum(dev) * dt;
sol.cost_settle = price_real_penalty * sol.dev_abs_sum;

% headline operating cost (不含期末残值)
sol.cost_op = sol.cost_buy - sol.rev_sell - sol.rev_ev + sol.cost_curt + sol.cost_deg + sol.cost_peak;
sol.cost_total = sol.cost_op + sol.cost_settle;
sol.cost = sol.cost_op;

% ---------- NEW: 期末储能残值 ----------
last_tau = find(sol.solver_time > 0, 1, 'last');
if isempty(last_tau)
    last_tau = 0;
end

if last_tau >= 1
    sol.Ebat_end = sol.Ebat(last_tau);
    sol.exec_horizon = last_tau;
else
    sol.Ebat_end = x0(1);
    sol.exec_horizon = 0;
end

sol.pi_end = pi_end;
sol.salvage_value = pi_end * sol.Ebat_end;

% 含期末储能残值的净成本
sol.cost_op_net    = sol.cost_op    - sol.salvage_value;
sol.cost_total_net = sol.cost_total - sol.salvage_value;

fprintf(['[VPP Dispatch-TRO] Cost(op)=%.3f | Cost(op,net)=%.3f | ' ...
         'Salvage=%.3f | Settle(ind)=%.3f | Total(ref)=%.3f | Total(net)=%.3f | FtS2=%d\n'], ...
    sol.cost_op, sol.cost_op_net, sol.salvage_value, ...
    sol.cost_settle, sol.cost_total, sol.cost_total_net, tro_use_Ft_stage2);

%% ============ 5) Plot ============
if noplot, return; end
ms_set_style();
t = (1:N)';

figure('Name','10MW VPP 调度结果 (TRO-TRUE-ROLL-FAST)','Position',[100 100 1200 600]);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
title(tl, sprintf('10MW VPP TRUE-TRO 调度结果 (FAST-BUILD, S=%d, FtS2=%d)', tro2_S, tro_use_Ft_stage2), 'Interpreter','none');

% PCC
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
area(ax,t,-sol.Pexp,'FaceAlpha',0.25,'EdgeColor','none');
area(ax,t, sol.Pimp,'FaceAlpha',0.25,'EdgeColor','none');
plot(ax,t, sol.Pgrid,'-','LineWidth',1.6);
plot(ax,t, sol.P_ref,'--','LineWidth',1.4);
yline(ax,0,'k:');
ylabel(ax,'功率 (kW)','Interpreter','none');
title(ax,'电网交互功率 (PCC)','Interpreter','none');
legend(ax,{'向电网售电','从电网买电','实时净交换','日前计划(仅展示)'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off','Interpreter','none');

% BESS
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
bar(ax,t,[sol.Pch,-sol.Pdis],'stacked','BarWidth',0.8);
title(ax,'储能系统 (BESS)','Interpreter','none');
ylabel(ax,'功率 (kW)','Interpreter','none');
yyaxis(ax,'right'); 
plot(ax,t,sol.Ebat,'.-','LineWidth',1.6); 
ylabel(ax,'能量 (kWh)','Interpreter','none');
yyaxis(ax,'left');

% loads
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
plot(ax,t,sol.Phv,'LineWidth',1.6);
plot(ax,t,sol.Pev,'LineWidth',1.6);
title(ax,'柔性负荷响应','Interpreter','none');
ylabel(ax,'功率 (kW)','Interpreter','none');
legend(ax,{'HVAC','EV'},'Location','northoutside','Orientation','horizontal','Box','off','Interpreter','none');

% Ehv
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
plot(ax,t,sol.Ehv,'LineWidth',1.6);
yline(ax,Eh_box(1),'--'); 
yline(ax,Eh_box(2),'--');
title(ax,'空调热储能状态','Interpreter','none');
ylabel(ax,'热量 (kWh)','Interpreter','none');

% curtailment
ax = nexttile; hold(ax,'on'); box(ax,'on'); grid(ax,'on');
curt = sol.Pcpv(:) + sol.Pcwt(:);
if all(abs(curt) < 1e-9)
    plot(ax,t,zeros(size(t)),'k-','LineWidth',1.2);
    ylim(ax,[-1 1]);
    text(ax,0.5,0.55,'Curtailment = 0','Units','normalized', ...
        'HorizontalAlignment','center','FontName','Microsoft YaHei');
else
    area(ax,t,sol.Pcpv,'FaceAlpha',0.3,'EdgeColor','none');
    area(ax,t,sol.Pcwt,'FaceAlpha',0.3,'EdgeColor','none');
end
title(ax,'新能源弃电','Interpreter','none');
ylabel(ax,'功率 (kW)','Interpreter','none');

% cost box
ax = nexttile; axis(ax,'off');
txt = sprintf(['成本统计(口径A, 24h):\n' ...
               '运行成本(不含残值): %.2f 元\n' ...
               '含期末残值净成本: %.2f 元\n' ...
               '  - 购电成本: %.2f 元\n' ...
               '  - 售电收益: %.2f 元\n' ...
               '  - EV收益: %.2f 元\n' ...
               '  + 弃电惩罚: %.2f 元\n' ...
               '  + 退化成本: %.2f 元\n' ...
               '  + 需量费: %.2f 元\n' ...
               '\n期末电量: %.2f kWh\n' ...
               '期末残值: %.2f 元\n' ...
               '\n偏差指标(仅展示): %.2f 元\n' ...
               '合计(不含残值): %.2f 元\n' ...
               '合计(含残值): %.2f 元\n' ...
               '\nFAST TRUE-TRO: S=%d | obj=%s | FtS2=%d'], ...
               sol.cost_op, sol.cost_op_net, ...
               sol.cost_buy, sol.rev_sell, sol.rev_ev, ...
               sol.cost_curt, sol.cost_deg, sol.cost_peak, ...
               sol.Ebat_end, sol.salvage_value, ...
               sol.cost_settle, sol.cost_total, sol.cost_total_net, ...
               tro2_S, tro2_obj, tro_use_Ft_stage2);
text(ax,0.05,0.95,txt,'Units','normalized','VerticalAlignment','top', ...
    'Interpreter','none','FontSize',11,'FontName','Microsoft YaHei');

end

%% ======================= helpers =======================

function v = get_opt(s, name, default)
if isfield(s,name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

function ms_set_style()
set(groot,'defaultFigureColor','w');
set(groot,'defaultAxesFontName','Microsoft YaHei');
set(groot,'defaultAxesFontSize',11);
set(groot,'defaultAxesLineWidth',0.8);
set(groot,'defaultLineLineWidth',1.2);
set(groot,'defaultAxesGridAlpha',0.18);
set(groot,'defaultAxesXGrid','on');
set(groot,'defaultAxesYGrid','on');
set(groot,'defaultAxesBox','on');
set(groot,'defaultTextInterpreter','none');
set(groot,'defaultLegendInterpreter','none');
set(groot,'defaultAxesTickLabelInterpreter','none');
end

function hvac = get_hvac_opts(opt)
hvac.track_on   = get_opt(opt,'hvac_track_on', true);
hvac.tv_on      = get_opt(opt,'hvac_tv_on',    true);
hvac.margin_on  = get_opt(opt,'hvac_margin_on',false);

hvac.delta         = get_opt(opt,'hvac_delta',    200);
hvac.lambda_track  = get_opt(opt,'hvac_lambda_track', 0.08);

hvac.m_dn          = get_opt(opt,'hvac_m_dn',5);
hvac.m_up          = get_opt(opt,'hvac_m_up',5);
hvac.lambda_margin = get_opt(opt,'hvac_lambda_margin',0.01);
hvac.lambda_tv     = get_opt(opt,'hvac_lambda_tv',0.03);

hvac.Ehv_ref       = get_opt(opt,'Ehv_ref',[]);
end

function hvac = finalize_hvac_ref(hvac, Eh_box, N)
if isempty(hvac.Ehv_ref)
    hvac.Ehv_ref = mean(Eh_box)*ones(1,N);
else
    hvac.Ehv_ref = hvac.Ehv_ref(:).';
    if numel(hvac.Ehv_ref)==1
        hvac.Ehv_ref = repmat(hvac.Ehv_ref,1,N);
    end
end
end

function ev = get_ev_opts(opt)
ev.tv_on     = get_opt(opt,'ev_tv_on',true);
ev.lambda_tv = get_opt(opt,'ev_lambda_tv',0.01);
end

function [Tbl, FtA, FtB] = readFtCSV(csv_file)
Tbl = readtable(csv_file);
assert(all(ismember({'t','a_Ebat','a_Ehv','a_Pgrid','b'}, Tbl.Properties.VariableNames)), ...
    'CSV 列名应包含: t, a_Ebat, a_Ehv, a_Pgrid, b');
Tmax = max(Tbl.t);
FtA = cell(Tmax+1,1);
FtB = cell(Tmax+1,1);
for tt = 0:Tmax
    idx = find(Tbl.t == tt);
    if ~isempty(idx)
        FtA{tt+1} = [Tbl.a_Ebat(idx), Tbl.a_Ehv(idx), Tbl.a_Pgrid(idx)];
        FtB{tt+1} = Tbl.b(idx);
    else
        FtA{tt+1} = [];
        FtB{tt+1} = [];
    end
end
end

function W_scen = build_tro_scenarios(S, W_forecast, Pev_sta, N, tro_S, tro_seed, tro_sigma)
rng(tro_seed);
W_scen = zeros(6,N,tro_S);

Xi_cell = [];
if isfield(S,'WDDBG') && isfield(S.WDDBG,'Xi') && iscell(S.WDDBG.Xi) && numel(S.WDDBG.Xi)==N
    Xi_cell = S.WDDBG.Xi;
end

if ~isempty(Xi_cell)
    for s = 1:tro_S
        for t = 1:N
            Xit = Xi_cell{t};
            if isempty(Xit)
                w = W_forecast(:,t);
            else
                picked = false;
                for tries = 1:30
                    idx = randi(size(Xit,1));
                    w = Xit(idx,:).';
                    w = w(:);
                    if numel(w) ~= 6, continue; end

                    bad = ~isfinite(w);
                    if any(bad), w(bad) = W_forecast(bad,t); end
                    w(w<0) = 0;

                    lev = min(w(6), Pev_sta);
                    cev = max(w(4), lev);
                    w(4)=cev; w(6)=lev;

                    picked = true;
                    break;
                end
                if ~picked
                    w = W_forecast(:,t);
                end
            end
            W_scen(:,t,s) = w;
        end
    end
else
    fprintf(2,'[TRO] WDDBG.Xi missing -> forecast+noise scenarios.\n');
    for s = 1:tro_S
        epsn = tro_sigma*randn(size(W_forecast));
        Ws = max(W_forecast.*(1+epsn),0);

        lev = min(Ws(6,:), Pev_sta);
        cev = max(Ws(4,:), lev);
        Ws(4,:) = cev;
        Ws(6,:) = lev;

        bad = ~isfinite(Ws);
        Ws(bad) = W_forecast(bad);

        W_scen(:,:,s) = Ws;
    end
end
end

function W_win = build_window_scenarios(W_actual, W_forecast, Xi_cell, Pev_sta, tau, t_end, S, seed, sigma)
% Build scenarios for window [tau..t_end], size (6, Hh, S)
% k=1 fixed as actual; k>=2 around forecast
rng(seed);

Hh = t_end - tau + 1;
W_win = zeros(6,Hh,S);

% k=1 identical actual
w1 = W_actual(:,tau);
w1 = sanitize_w(w1, W_forecast(:,tau), Pev_sta);
for s = 1:S
    W_win(:,1,s) = w1;
end

if Hh == 1
    return;
end

for s = 1:S
    for k = 2:Hh
        t = tau + (k-1);
        wf = W_forecast(:,t);

        if ~isempty(Xi_cell)
            Xit = Xi_cell{t};
        else
            Xit = [];
        end

        if ~isempty(Xit)
            picked = false;
            for tries = 1:30
                idx = randi(size(Xit,1));
                w = Xit(idx,:).';
                w = w(:);
                if numel(w) ~= 6, continue; end
                w = sanitize_w(w, wf, Pev_sta);
                picked = true;
                break;
            end
            if ~picked
                w = sanitize_w(wf, wf, Pev_sta);
            end
        else
            epsn = sigma*randn(size(wf));
            w = max(wf.*(1+epsn),0);
            w = sanitize_w(w, wf, Pev_sta);
        end

        W_win(:,k,s) = w;
    end
end
end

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