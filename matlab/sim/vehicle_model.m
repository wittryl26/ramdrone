function [xdot, y] = vehicle_model(t, x, u_in, p)
%VEHICLE_MODEL  Reduced 6-DOF longitudinal-dominant ramjet plant.
%   State  x = [u; w; q; theta; xpos; zpos]
%   Input  u_in = [theta_cmd]    (autopilot reference; closed loop inside)
%   Output y   = struct of useful signals for Simulink scopes/buses.
%
%   Designed for use as a MATLAB Function block in Simulink, with `p`
%   passed in as a parameter (Simulink Bus or struct from base workspace).
%
%   Equations (body-axis FRD, x-forward, y-right, z-down):
%     positive w  -> velocity tilted downward in body frame -> +alpha
%     aero_model returns L positive in the -z ("up") direction; hence
%     the -L term in wdot below.
%     theta is body pitch (nose-up positive); zpos = -altitude.
%     m*udot  =  T*cos(a) - D - m*g*sin(theta) + m*q*w
%     m*wdot  = -L         + T*sin(a) + m*g*cos(theta) - m*q*u
%     Iyy*qdot = M_pitch
%     thetadot = q
%     xdot_pos = u*cos(theta) + w*sin(theta)
%     zdot_pos = -u*sin(theta) + w*cos(theta)

    u     = x(1);  w     = x(2);
    qpit  = x(3);  theta = x(4);
    % --- Atmosphere & flow ---
    h     = -x(6);                        % altitude from -z
    [rho, a, p_amb] = atmosphere(h, p);
    V     = max(sqrt(u*u + w*w), 1.0);                  % floor for robustness
    M     = max(mach(V, a), 0.05);                      % floor for robustness
    alpha = alpha_from_uw(u, w);
    q_bar = 0.5 * rho * V * V;

    % --- Cowl scheduling & propulsion chain ---
    xi              = xi_schedule(M, p);
    [A_cap, mdot_c] = capture_model(M, xi, rho, V, p);                  %#ok<ASGLU>
    [A_thr, mdot_e] = throat_model(M, xi, mdot_c, p);                   %#ok<ASGLU>
    f_spill         = spillage_frac(mdot_c, mdot_e);
    D_spill         = spillage_drag(f_spill, mdot_c, V, p);
    % Pass mdot_e to thrust_model so spillage and thrust share one mass-flow
    [T, ~, mdot_f]  = thrust_model(M, xi, V, rho, p_amb, mdot_e, p);

    % --- Aero forces & autopilot ---
    [D_aero, L, ~]  = aero_model(M, alpha, q_bar, f_spill, p);
    D               = D_aero + D_spill;
    theta_cmd       = u_in(1);
    delta_e         = control_law(theta_cmd, theta, qpit, p);

    % --- Pitch moment ---
    M_pitch         = moment_model(M, alpha, qpit, delta_e, V, q_bar, p);

    % --- Body-axis EOMs (longitudinal + planar trajectory) ---
    sa = sin(alpha); ca = cos(alpha);
    st = sin(theta); ct = cos(theta);
    udot     = ( T*ca - D - p.m*p.g*st )/p.m + qpit*w;
    wdot     = (-L     + T*sa + p.m*p.g*ct )/p.m - qpit*u;
    qdot_pit = M_pitch / p.Iyy;
    thetadot = qpit;
    xdot_pos =  u*ct + w*st;
    zdot_pos = -u*st + w*ct;

    xdot = [udot; wdot; qdot_pit; thetadot; xdot_pos; zdot_pos];

    % --- Output bus ---
    y.M        = M;     y.alpha = alpha;  y.q_bar = q_bar;
    y.T        = T;     y.D     = D;      y.L     = L;
    y.M_pitch  = M_pitch;
    y.xi       = xi;    y.f_spill = f_spill;
    y.mdot_air = mdot_e;  y.mdot_fuel = mdot_f;
    y.delta_e  = delta_e;
    y.h        = h;     y.V    = V;
end
