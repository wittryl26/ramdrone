function [xdot, y] = vehicle_plant(t, x, u_in, p)
%VEHICLE_PLANT  Reduced 6-DOF longitudinal-dominant ramjet plant with
%   externally commanded actuator outputs and time-varying mass / CG.
%
%   State  x    = [u; w; q; theta; xpos; zpos]
%   Input  u_in = [delta_e_act;     % actuator-output elevator angle [rad]
%                  xi_act;          % actuator-output cowl position  [-]
%                  throttle_act;    % actuator-output throttle       [0..1]
%                  m_inst;          % vehicle mass right now         [kg]
%                  x_cg_inst]       % vehicle CG station right now   [m]
%
%   Body axes are FRD (x-forward, y-right, z-down). theta is body pitch
%   (nose-up positive). zpos = -altitude. Aero `L` is positive in -z.
%
%   This is the actuated counterpart to vehicle_model.m: actuator
%   dynamics, autopilot, and mission management are all upstream.

    u     = x(1);  w     = x(2);
    qpit  = x(3);  theta = x(4);

    delta_e   = u_in(1);
    xi        = u_in(2);
    throttle  = u_in(3);
    m_inst    = u_in(4);
    x_cg_inst = u_in(5);

    % --- Booster (axial thrust during burn, mass added while attached) ---
    % Tier-30D: booster tails off over t_tail seconds CENTERED on nominal
    % burn-end, giving an overlap window where booster is fading and the
    % ramjet is spooling up.  This avoids the thrust gap that bled all the
    % climb-out kinetic energy.  tail_start = t_burn_s - t_tail/2.
    if isfield(p, 'boost')
        t_tail = 2.0;
        tail_start = p.boost.t_burn_s - 0.5*t_tail;
        tail_end   = p.boost.t_burn_s + 0.5*t_tail;
        if t < tail_start
            tail = 1.0;
        elseif t < tail_end
            tail = 0.5*(1.0 + cos(pi*(t - tail_start)/t_tail));   % 1 -> 0
        else
            tail = 0.0;
        end
        F_boost = tail * p.boost.F_thrust_N;
        m_prop_remaining = max(p.boost.m_prop_kg - p.boost.mdot_kgps*min(t, p.boost.t_burn_s), 0.0);
        m_inst = m_inst + tail*p.boost.m_inert_kg + m_prop_remaining;
    else
        F_boost = 0.0;
    end

    % --- Atmosphere & flow ---
    h     = -x(6);
    [rho, a, p_amb] = atmosphere(h, p);
    V     = max(sqrt(u*u + w*w), 1.0);
    M     = max(mach(V, a), 0.05);
    alpha = alpha_from_uw(u, w);
    q_bar = 0.5 * rho * V * V;

    % --- Propulsion chain (single source of truth for mass flow) ---
    [A_cap, mdot_c] = capture_model(M, xi, rho, V, p);                  %#ok<ASGLU>
    [A_thr, mdot_e] = throat_model(M, xi, mdot_c, p);                   %#ok<ASGLU>
    f_spill         = spillage_frac(mdot_c, mdot_e);
    D_spill         = spillage_drag(f_spill, mdot_c, V, p);
    % Fuel-empty gate: once tank is dry, force throttle to 0 so the
    % combustor sees no fuel.  m_inst is total vehicle mass (dry + fuel),
    % so fuel_remaining = m_inst - m_dry. Smooth gate to keep ode23tb happy.
    if isfield(p,'fuel')
        fuel_remaining = max(m_inst - p.fuel.m_dry_kg, 0.0);
        % smooth-step on last 50 g so derivative is continuous
        gate = min(max(fuel_remaining/0.05, 0.0), 1.0);
    else
        gate = 1.0;
    end
    throttle_eff = max(min(throttle, 1.0), 0.0) * gate;
    % Throttle gates the fuel valve: scale fuel flow by throttle, then the
    % combustor sees a smaller f. We pass mdot_e in unchanged so the
    % captured air still rams through; only the heat release is throttled.
    p_throttled         = p;
    p_throttled.f       = p.f * throttle_eff;
    [T, ~, mdot_f]  = thrust_model(M, xi, V, rho, p_amb, mdot_e, p_throttled);

    % --- Aero forces ---
    [D_aero, L, ~]  = aero_model(M, alpha, q_bar, f_spill, p);
    D               = D_aero + D_spill;

    % --- Pitch moment (uses time-varying x_cg) ---
    p_inst        = p;
    p_inst.x_cg   = x_cg_inst;
    p_inst.m      = m_inst;
    M_pitch       = moment_model(M, alpha, qpit, delta_e, V, q_bar, p_inst);

    % --- Body-axis EOMs (T_total = ramjet thrust + booster axial thrust) ---
    T_total = T + F_boost;
    sa = sin(alpha); ca = cos(alpha);
    st = sin(theta); ct = cos(theta);
    udot     = ( T_total*ca - D - m_inst*p.g*st )/m_inst + qpit*w;
    wdot     = (-L     + T_total*sa + m_inst*p.g*ct )/m_inst - qpit*u;
    qdot_pit = M_pitch / p.Iyy;        % Iyy treated constant for now
    thetadot = qpit;
    xdot_pos =  u*ct + w*st;
    zdot_pos = -u*st + w*ct;

    xdot = [udot; wdot; qdot_pit; thetadot; xdot_pos; zdot_pos];

    % --- Output bus ---
    y.M         = M;       y.alpha    = alpha;    y.q_bar = q_bar;
    y.T         = T;       y.D        = D;        y.L     = L;
    y.M_pitch   = M_pitch;
    y.xi        = xi;      y.f_spill  = f_spill;
    y.mdot_air  = mdot_e;  y.mdot_fuel = mdot_f;
    y.delta_e   = delta_e;
    y.throttle  = throttle;
    y.m_inst    = m_inst;  y.x_cg_inst = x_cg_inst;
    y.h         = h;       y.V        = V;
    y.t         = t;
end
