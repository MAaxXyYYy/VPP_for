function vio = dualFeas_vio_wdro(current_t, xprev, w, sc_vec, WD_t, DUAL_NORM, ...
    eta_c,eta_d,rho_hv,eta_hv,dt, Pch_max,Pdis_max,Phv_max,Pev_sta,Rgrid, ...
    alpha_pv,alpha_wt, Ebat2_box,Eh2_box,Pgrid2_box, planes_next, USE_WD_CTRL, opt)
%DUALFEAS_VIO_WDRO  Feasibility violation (min slack) for one-step WDRO robust feasibility
%
% vio = min Psl s.t. physics + bounds + (optional) next-step planes
% This is the same function you used inside region_reservation_WDRO_Switchable,
% now exported as a standalone .m file so other scripts (MC verify) can call it.

% decision vars
P_ch = sdpvar(1); P_dis= sdpvar(1); P_hv = sdpvar(1); P_ev = sdpvar(1);
P_cpv= sdpvar(1); P_cwt= sdpvar(1); u   = sdpvar(1);
x    = sdpvar(3,1); Psl  = sdpvar(1);

% unpack uncertainty (same as your script)
Ppv = max(0,w(1));
Pwt = max(0,w(2));
Ld  = w(3);
Ccap= max(0,w(4));
H   = w(5);
Lev = max(0,w(6));

% shrink terms (same as your script)
m_H   = wd_shrink([0 0 0 0 1 0],           sc_vec, WD_t, DUAL_NORM, 'soft');
m_ce  = wd_shrink([0 0 0 -1 0 0],          sc_vec, WD_t, DUAL_NORM, 'soft');
m_lev = wd_shrink([0 0 0 0 0 1],           sc_vec, WD_t, DUAL_NORM, 'soft');
m_pv  = wd_shrink([-alpha_pv 0 0 0 0 0],   sc_vec, WD_t, DUAL_NORM, 'hard');
m_wt  = wd_shrink([0 -alpha_wt 0 0 0 0],   sc_vec, WD_t, DUAL_NORM, 'hard');
m_bess_reserve = wd_shrink([1 1 -1 0 0 0], sc_vec, WD_t, DUAL_NORM, 'hard');

% power balance (same sign convention as your script)
balance = xprev(3) - Ld - P_hv + (P_dis - P_ch) - P_ev + (Ppv - P_cpv) + (Pwt - P_cwt);

% constraints (identical to your region_reservation file)
F = [ ...
    (x(1)-xprev(1) - (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;
    (-x(1)+xprev(1) + (eta_c*P_ch*dt - P_dis*dt/eta_d)) <= Psl;
    (x(2)-rho_hv*xprev(2) - (eta_hv*P_hv*dt + H)) <= Psl;
    (-x(2)+rho_hv*xprev(2) + (eta_hv*P_hv*dt + H)) <= Psl;
    balance <= Psl; -balance <= Psl;
    (x(3)-xprev(3)-Rgrid) <= Psl; (-x(3)+xprev(3)-Rgrid) <= Psl;

    (x(1)-xprev(1)-eta_c*Pch_max*dt) <= Psl;
    (-x(1)+xprev(1)-(dt/eta_d)*Pdis_max) <= Psl;

    (x(2)-rho_hv*xprev(2)-(H+eta_hv*Phv_max*dt) + m_H) <= Psl;
    (-x(2)+rho_hv*xprev(2)+H                    - m_H) <= Psl;

    x(1)-Ebat2_box(2)<=Psl; -x(1)+Ebat2_box(1)<=Psl;
    x(2)-Eh2_box(2)<=Psl;   -x(2)+Eh2_box(1)<=Psl;
    x(3)-Pgrid2_box(2)<=Psl; -x(3)+Pgrid2_box(1)<=Psl;

    -P_ch<=Psl; -P_dis<=Psl; -P_hv<=Psl; P_hv-Phv_max<=Psl;
    P_ch - (Pch_max - m_bess_reserve) <= Psl;
    P_dis - (Pdis_max - m_bess_reserve) <= Psl;

    -P_ev<=Psl; P_ev-Pev_sta<=Psl;
    -P_cpv<=Psl; -P_cwt<=Psl;

    -u<=Psl; u-1<=Psl; Psl>=0;
    P_ch-u*Pch_max<=Psl;
    P_dis-(1-u)*Pdis_max<=Psl ];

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

% next-step planes (your planes are n'*x >= c)
if ~isempty(planes_next)
    for p=1:size(planes_next,1)
        F = [F; planes_next{p,1}'*x >= planes_next{p,2}];
    end
end

optimize(F, Psl, opt);
vio = value(Psl);
end

% ====================== local helper ======================
function m = wd_shrink(a, sc_vec, WD_t, mode, type)
% exactly same as in your region_reservation_WDRO_Switchable
v = (sc_vec(:)'.*a(:)')';
if strcmpi(type, 'soft')
    rho_local = WD_t.rho_soft_t;
else
    rho_local = WD_t.rho_inf_t;
end

if strcmpi(mode, 'combined')
    rho_1 = WD_t.rho_1_t;
    v_abs = abs(v);
    v_sorted = sort(v_abs, 'descend');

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
    m = rho_local * norm(v, 2);
else
    m = rho_local * norm(v, Inf);
end
end